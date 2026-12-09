#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

// Points sorted into the square cells of a grid over their bounding box: the
// points of cell k are at positions start[k] to start[k + 1] - 1, so the points
// of a row of cells are contiguous, too.
struct CellList {
  double x0, y0, h;
  long long nx, ny;
  std::vector<int> start, cls;
  std::vector<double> x, y;

  CellList(const std::vector<double> &px, const std::vector<double> &py,
           const std::vector<int> &pcls, double cell_size) {
    const int n = px.size();
    x0 = *std::min_element(px.begin(), px.end());
    y0 = *std::min_element(py.begin(), py.end());
    const double x1 = *std::max_element(px.begin(), px.end());
    const double y1 = *std::max_element(py.begin(), py.end());
    // coarser cells where the points are too sparse for a grid of cell_size
    for (h = cell_size;; h *= 2) {
      nx = col(x1) + 1;
      ny = row(y1) + 1;
      if (nx * ny <= 4LL * n + 1024) break;
    }
    std::vector<long long> cell(n);
    start.assign(nx * ny + 1, 0);
    for (int i = 0; i < n; ++i) {
      cell[i] = row(py[i]) * nx + col(px[i]);
      ++start[cell[i] + 1];
    }
    for (long long k = 0; k < nx * ny; ++k) start[k + 1] += start[k];
    std::vector<int> next(start.begin(), start.end() - 1);
    x.resize(n);
    y.resize(n);
    cls.resize(n);
    for (int i = 0; i < n; ++i) {
      const int k = next[cell[i]]++;
      x[k] = px[i];
      y[k] = py[i];
      cls[k] = pcls[i];
    }
  }

  long long col(double v) const { return std::floor((v - x0) / h); }
  long long row(double v) const { return std::floor((v - y0) / h); }
};

//' Count neighbors by land use class and distance interval
//'
//' For each origin and relation, counts the points of the relation's class
//' `id_lulc` at a euclidean distance `d` with `distance_min < d <=
//' distance_max`. Since `distance_min >= 0`, no point counts as its own
//' neighbor, nor do distinct points with the same coordinates. The points are
//' sorted into a grid of cells a quarter of the largest `distance_max` wide, so
//' the cost grows with the number of points within reach of the origins, and
//' the points need not lie on a regular grid.
//'
//' @param points Data frame with `lon`, `lat` and `id_lulc` (`NA` for no class)
//'   of every point that may be counted
//' @param origins Data frame with `lon` and `lat` of the points to count around
//' @param relations Data frame with `id_lulc`, `distance_min` and
//'   `distance_max` (in the unit of the coordinates, `0 <= distance_min <
//'   distance_max`)
//' @return List of integer vectors, one per relation, with the count around
//'   each origin
//' @keywords internal
// [[Rcpp::export]]
List neighbor_counts_cpp(DataFrame points, DataFrame origins,
                         DataFrame relations) {
  const NumericVector lon = points["lon"], lat = points["lat"];
  const IntegerVector id_lulc = points["id_lulc"];
  const NumericVector ox = origins["lon"], oy = origins["lat"];
  const IntegerVector rel_lulc = relations["id_lulc"];
  const NumericVector rel_min = relations["distance_min"];
  const NumericVector rel_max = relations["distance_max"];
  const int n_orig = ox.size(), n_rel = rel_lulc.size();
  if (n_rel == 0) return List();

  // the counted classes; points of any other class are left out
  std::vector<int> classes(rel_lulc.begin(), rel_lulc.end());
  std::sort(classes.begin(), classes.end());
  classes.erase(std::unique(classes.begin(), classes.end()), classes.end());
  const int n_cls = classes.size();
  auto class_index = [&](int id) -> int {
    return std::lower_bound(classes.begin(), classes.end(), id) -
           classes.begin();
  };
  std::vector<double> px, py;
  std::vector<int> pcls;
  for (int i = 0; i < lon.size(); ++i) {
    const int k = class_index(id_lulc[i]);
    if (k == n_cls || classes[k] != id_lulc[i]) continue;
    px.push_back(lon[i]);
    py.push_back(lat[i]);
    pcls.push_back(k);
  }

  // the bounds b_0 < ... < b_{B-1} of all intervals; a distance falls into band
  // c, the number of bounds below it, so the interval (b_i, b_j] is the bands i
  // + 1 to j
  std::vector<double> brk(rel_min.begin(), rel_min.end());
  brk.insert(brk.end(), rel_max.begin(), rel_max.end());
  std::sort(brk.begin(), brk.end());
  brk.erase(std::unique(brk.begin(), brk.end()), brk.end());
  auto bound_index = [&](double b) -> int {
    return std::lower_bound(brk.begin(), brk.end(), b) - brk.begin();
  };
  // squared distances are compared with squared bounds: exact for integer
  // coordinates
  std::vector<double> brk_sq;
  for (double b : brk) brk_sq.push_back(b * b);
  const double radius = brk.back(), radius_sq = brk_sq.back();

  std::vector<int> rel_cls(n_rel), rel_from(n_rel), rel_to(n_rel);
  std::vector<int *> rel_out(n_rel);
  List out(n_rel);
  for (int r = 0; r < n_rel; ++r) {
    rel_cls[r] = class_index(rel_lulc[r]);
    rel_from[r] = bound_index(rel_min[r]) + 1;
    rel_to[r] = bound_index(rel_max[r]);
    out[r] = IntegerVector(n_orig);
    rel_out[r] = INTEGER(out[r]);
  }
  if (n_orig == 0 || px.empty()) return out;

  const CellList cells(px, py, pcls, radius / 4);
  // origins in the order of their cells, so that consecutive origins scan the
  // same points while these are still in the CPU cache
  std::vector<long long> key(n_orig);
  std::vector<int> visit(n_orig);
  for (int o = 0; o < n_orig; ++o) {
    key[o] = cells.row(oy[o]) * cells.nx + cells.col(ox[o]);
    visit[o] = o;
  }
  std::sort(visit.begin(), visit.end(),
            [&](int a, int b) { return key[a] < key[b]; });

  std::vector<int> acc((brk.size() + 1) * n_cls);
  for (int t = 0; t < n_orig; ++t) {
    if (t % 1000 == 0) checkUserInterrupt();
    const int o = visit[t];
    std::fill(acc.begin(), acc.end(), 0);
    // the cells within the radius, and one more on each side against rounding
    const long long gy0 = std::max(0LL, cells.row(oy[o] - radius) - 1);
    const long long gy1 = std::min(cells.ny - 1, cells.row(oy[o] + radius) + 1);
    for (long long gy = gy0; gy <= gy1; ++gy) {
      const double y_lo = cells.y0 + gy * cells.h;
      const double dy = std::max({y_lo - oy[o], 0.0, oy[o] - y_lo - cells.h});
      const double half = std::sqrt(std::max(radius_sq - dy * dy, 0.0));
      const long long gx0 = std::max(0LL, cells.col(ox[o] - half) - 1);
      const long long gx1 = std::min(cells.nx - 1, cells.col(ox[o] + half) + 1);
      if (gx0 > gx1) continue;
      const int end = cells.start[gy * cells.nx + gx1 + 1];
      for (int p = cells.start[gy * cells.nx + gx0]; p < end; ++p) {
        const double dx = ox[o] - cells.x[p], dyp = oy[o] - cells.y[p];
        const double d2 = dx * dx + dyp * dyp;
        int band = 0;
        for (double b2 : brk_sq) band += d2 > b2;
        ++acc[band * n_cls + cells.cls[p]];
      }
    }
    for (int r = 0; r < n_rel; ++r) {
      int count = 0;
      for (int c = rel_from[r]; c <= rel_to[r]; ++c)
        count += acc[c * n_cls + rel_cls[r]];
      rel_out[r][o] = count;
    }
  }
  return out;
}
