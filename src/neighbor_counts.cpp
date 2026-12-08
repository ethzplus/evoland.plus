// Neighbor counts by land use class and distance interval, computed without materializing
// the neighbor pairs.
//
// The points of the map are sorted into a cell list: a dense grid of square cells over their
// bounding box, in which the points of each cell, and so of each row of cells, are contiguous.
// For an origin, the cells of one grid row that can hold a point within the search radius are
// then one contiguous run of points, which is scanned without data-dependent branches. The
// cost is proportional to the number of points within reach of the origins, whether or not the
// points lie on a regular grid. Cells of a quarter of the search radius keep the runs short of
// points beyond the radius; the cell size grows only where a sparse, wide set of points would
// otherwise need far more cells than points.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <thread>
#include <vector>

using namespace Rcpp;

namespace {

// The distinct bounds of the intervals b_0 < ... < b_{B-1} split distances into 2B - 1 bands:
// band 2m holds d == b_m, band 2m + 1 holds b_m < d < b_{m+1}. Every interval [lo, hi) or
// [lo, hi] is a run of consecutive bands. Band 2B - 1 takes the distances outside the bounds.
// Bands are decided on squared distances; within rounding of a squared bound, on the distance.
class Bands {
public:
  std::vector<double> brk, brk_sq;
  int n_brk, dump;
  // by the number c of squared bounds <= d2: the band if d2 is not near a bound, and the
  // squared distances below / above which d2 is near the bounds b_{c-1} / b_c
  std::vector<int> fast;
  std::vector<double> near_lower, near_upper;

  explicit Bands(std::vector<double> b) : brk(std::move(b)) {
    n_brk = static_cast<int>(brk.size());
    dump = 2 * n_brk - 1;
    const double inf = std::numeric_limits<double>::infinity();
    near_lower.assign(n_brk + 1, -inf);
    near_upper.assign(n_brk + 1, inf);
    fast.assign(n_brk + 1, dump);
    for (int m = 0; m < n_brk; ++m) {
      const double sq = brk[m] * brk[m];
      const double eps = 1e-9 * std::max(1.0, sq);
      brk_sq.push_back(sq);
      near_lower[m + 1] = sq + eps;
      near_upper[m] = sq - eps;
    }
    for (int c = 1; c < n_brk; ++c) fast[c] = 2 * c - 1;
  }

  int of_distance(double d) const {
    const int c = static_cast<int>(std::upper_bound(brk.begin(), brk.end(), d) -
                                   brk.begin());
    if (c == 0) return dump;
    if (d == brk[c - 1]) return 2 * (c - 1);
    return c == n_brk ? dump : 2 * c - 1;
  }

  int of_sq(double d2) const {
    int c = 0;
    for (int m = 0; m < n_brk; ++m) c += d2 >= brk_sq[m];
    if (d2 <= near_lower[c] || d2 >= near_upper[c])
      return of_distance(std::sqrt(d2));
    return fast[c];
  }
};

// Points sorted by cell of a dense grid over their bounding box: the points of cell k are at
// positions start[k] to start[k + 1] - 1 of xs, ys and cls
class CellList {
public:
  double x0, y0, h;
  long long nx, ny;
  std::vector<int> start, cls;
  std::vector<double> xs, ys;

  CellList(const double *x, const double *y, const std::vector<int> &point_cls,
           int n, double cell_size) {
    x0 = *std::min_element(x, x + n);
    y0 = *std::min_element(y, y + n);
    const double x1 = *std::max_element(x, x + n);
    const double y1 = *std::max_element(y, y + n);
    // coarser cells where the points are too sparse for a dense grid of the requested size
    h = cell_size;
    while (true) {
      nx = static_cast<long long>(std::floor((x1 - x0) / h)) + 1;
      ny = static_cast<long long>(std::floor((y1 - y0) / h)) + 1;
      if (nx * ny <= 4LL * n + 1024) break;
      h *= 2;
    }
    std::vector<long long> cell(n);
    start.assign(nx * ny + 1, 0);
    for (int i = 0; i < n; ++i) {
      cell[i] = cell_of(x[i], y[i]);
      start[cell[i] + 1]++;
    }
    for (long long k = 0; k < nx * ny; ++k) start[k + 1] += start[k];
    std::vector<int> fill(start.begin(), start.end() - 1);
    xs.resize(n);
    ys.resize(n);
    cls.resize(n);
    for (int i = 0; i < n; ++i) {
      const int k = fill[cell[i]]++;
      xs[k] = x[i];
      ys[k] = y[i];
      cls[k] = point_cls[i];
    }
  }

  long long cell_of(double x, double y) const {
    const long long cx = static_cast<long long>(std::floor((x - x0) / h));
    const long long cy = static_cast<long long>(std::floor((y - y0) / h));
    return std::min(cy, ny - 1) * nx + std::min(cx, nx - 1);
  }
};

} // namespace

/**
 * Count the neighbors of each origin by land use class and distance interval, into columns of
 * a result table.
 *
 * A point j is a neighbor of origin i if j is a different point of the map (coincident points
 * do count each other). It counts towards relation r if its class is r's id_lulc and its
 * euclidean distance d satisfies distance_min <= d < distance_max, or d <= distance_max if
 * is_max_included. The R wrapper guarantees 0 <= distance_min < distance_max, a map without
 * duplicate id_coord, and rows within the length of the vectors in out.
 *
 * @param map DataFrame with id_coord, lon, lat (in the unit of the distances) and id_lulc, NA
 *   for points of no class
 * @param origin_id_coord id_coord of the origins, each a point of the map
 * @param rows 1-based row of the output columns to write each origin's counts to
 * @param relations DataFrame with id_lulc, distance_min, distance_max and is_max_included, one
 *   row per output column
 * @param out List of integer vectors, one per row of relations, written in place at rows
 * @param n_threads Number of threads; they share all inputs and write disjoint rows of out
 */
// [[Rcpp::export]]
void neighbor_counts_cpp(DataFrame map, IntegerVector origin_id_coord,
                         IntegerVector rows, DataFrame relations, List out,
                         int n_threads = 1) {
  const IntegerVector id_coord = map["id_coord"];
  const NumericVector lon = map["lon"];
  const NumericVector lat = map["lat"];
  const IntegerVector id_lulc = map["id_lulc"];
  const IntegerVector rel_lulc = relations["id_lulc"];
  const NumericVector rel_min = relations["distance_min"];
  const NumericVector rel_max = relations["distance_max"];
  const LogicalVector rel_included = relations["is_max_included"];
  const int n = id_coord.size();
  const int n_orig = origin_id_coord.size();
  const int n_rel = rel_lulc.size();
  if (n_orig == 0 || n_rel == 0) return;

  // the counted classes, and each point's class among them; n_classes for any other
  std::vector<int> classes(rel_lulc.begin(), rel_lulc.end());
  std::sort(classes.begin(), classes.end());
  classes.erase(std::unique(classes.begin(), classes.end()), classes.end());
  const int n_classes = static_cast<int>(classes.size());
  const int w = n_classes + 1;
  std::vector<int> point_cls(n);
  for (int i = 0; i < n; ++i) {
    auto it = std::lower_bound(classes.begin(), classes.end(), id_lulc[i]);
    point_cls[i] = (it != classes.end() && *it == id_lulc[i])
                       ? static_cast<int>(it - classes.begin())
                       : n_classes;
  }

  // each relation counts the bands from[r] to to[r] - 1 of its class
  std::vector<double> brk(rel_min.begin(), rel_min.end());
  brk.insert(brk.end(), rel_max.begin(), rel_max.end());
  std::sort(brk.begin(), brk.end());
  brk.erase(std::unique(brk.begin(), brk.end()), brk.end());
  const Bands bands(brk);
  std::vector<int> from(n_rel), to(n_rel), rel_cls(n_rel);
  std::vector<int *> out_col(n_rel);
  for (int r = 0; r < n_rel; ++r) {
    auto index = [&](double b) {
      return static_cast<int>(std::lower_bound(brk.begin(), brk.end(), b) -
                              brk.begin());
    };
    from[r] = 2 * index(rel_min[r]);
    to[r] = 2 * index(rel_max[r]) + (rel_included[r] ? 1 : 0);
    rel_cls[r] = static_cast<int>(
        std::lower_bound(classes.begin(), classes.end(), rel_lulc[r]) -
        classes.begin());
    out_col[r] = INTEGER(out[r]);
  }
  const int n_band = bands.dump + 1;
  const int self_band = bands.of_sq(0.0);

  // the origins' positions among the points, by id_coord
  std::vector<int> by_id(n);
  for (int i = 0; i < n; ++i) by_id[i] = i;
  std::sort(by_id.begin(), by_id.end(),
            [&](int a, int b) { return id_coord[a] < id_coord[b]; });
  std::vector<int> origin(n_orig), origin_cls(n_orig);
  for (int o = 0; o < n_orig; ++o) {
    auto it = std::lower_bound(by_id.begin(), by_id.end(), origin_id_coord[o],
                               [&](int a, int id) { return id_coord[a] < id; });
    if (it == by_id.end() || id_coord[*it] != origin_id_coord[o]) {
      stop("origin id_coord %d is not on the map", origin_id_coord[o]);
    }
    origin[o] = *it;
    origin_cls[o] = point_cls[*it];
  }
  std::vector<int>().swap(by_id);

  const double radius = brk.back();
  const CellList cells(REAL(lon), REAL(lat), point_cls, n, radius / 4);
  std::vector<int>().swap(point_cls);
  // reach one row and column beyond the radius, so that rounding cannot lose a cell
  const long long reach =
      static_cast<long long>(std::ceil(radius / cells.h)) + 1;
  const double radius_sq = radius * radius;

  // origins in the order of their cells, so that consecutive origins scan overlapping runs
  // that are still in cache
  std::vector<int> visit(n_orig);
  {
    std::vector<long long> key(n_orig);
    for (int o = 0; o < n_orig; ++o) {
      key[o] = cells.cell_of(lon[origin[o]], lat[origin[o]]);
      visit[o] = o;
    }
    std::stable_sort(visit.begin(), visit.end(),
                     [&](int a, int b) { return key[a] < key[b]; });
  }

  // counts the origins visit[a] to visit[b - 1]; reads only shared inputs and writes only the
  // rows of these origins, through plain pointers: the threads must not touch R objects
  const double *x = REAL(lon), *y = REAL(lat);
  const int *row_1based = INTEGER(rows);
  auto work = [&](long long a, long long b) {
    const int nb = bands.n_brk;
    const double *__restrict px = cells.xs.data();
    const double *__restrict py = cells.ys.data();
    const int *__restrict pc = cells.cls.data();
    const double *__restrict bsq = bands.brk_sq.data();
    const double *__restrict lower = bands.near_lower.data();
    const double *__restrict upper = bands.near_upper.data();
    const int *__restrict fast = bands.fast.data();
    std::vector<int> acc(static_cast<size_t>(n_band) * w);
    int *__restrict pa = acc.data();
    for (long long t = a; t < b; ++t) {
      const int o = visit[t];
      const int i = origin[o];
      const double xi = x[i], yi = y[i];
      std::fill(acc.begin(), acc.end(), 0);
      const long long cx =
          static_cast<long long>(std::floor((xi - cells.x0) / cells.h));
      const long long cy =
          static_cast<long long>(std::floor((yi - cells.y0) / cells.h));
      const long long gy0 = std::max(0LL, cy - reach);
      const long long gy1 = std::min(cells.ny - 1, cy + reach);
      for (long long gy = gy0; gy <= gy1; ++gy) {
        const double ry0 = cells.y0 + gy * cells.h;
        const double dy = std::max({ry0 - yi, 0.0, yi - (ry0 + cells.h)});
        const double rem = radius_sq - dy * dy;
        if (rem < -1e-9 * radius_sq) continue;
        const double half =
            std::sqrt(std::max(rem, 0.0)) * (1 + 1e-12) + 1e-9 * cells.h;
        const long long gx0 =
            std::max(0LL, static_cast<long long>(
                              std::floor((xi - half - cells.x0) / cells.h)) -
                              1);
        const long long gx1 =
            std::min(cells.nx - 1, static_cast<long long>(std::floor(
                                       (xi + half - cells.x0) / cells.h)) +
                                       1);
        if (gx0 > gx1) continue;
        const int s = cells.start[gy * cells.nx + gx0];
        const int e = cells.start[gy * cells.nx + gx1 + 1];
        for (int p = s; p < e; ++p) {
          const double dxp = xi - px[p], dyp = yi - py[p];
          const double d2 = dxp * dxp + dyp * dyp;
          int c = 0;
          for (int m = 0; m < nb; ++m) c += d2 >= bsq[m];
          int k = fast[c];
          if (d2 <= lower[c] || d2 >= upper[c])
            k = bands.of_distance(std::sqrt(d2));
          pa[k * w + pc[p]]++;
        }
      }
      // the origin was counted as its own neighbor, at distance 0
      pa[self_band * w + origin_cls[o]]--;
      const int row = row_1based[o] - 1;
      for (int r = 0; r < n_rel; ++r) {
        int count = 0;
        for (int k = from[r]; k < to[r]; ++k) count += pa[k * w + rel_cls[r]];
        out_col[r][row] = count;
      }
    }
  };

  // blocks of origins, one per thread at a time, with a check for interrupts in between: the
  // threads must not call into R
  const long long block = 1 << 14;
  for (long long a = 0; a < n_orig; a += block * n_threads) {
    checkUserInterrupt();
    if (n_threads <= 1) {
      work(a, std::min<long long>(n_orig, a + block));
      continue;
    }
    std::vector<std::thread> pool;
    try {
      for (long long lo = a;
           lo < std::min<long long>(n_orig, a + block * n_threads);
           lo += block) {
        pool.emplace_back(work, lo, std::min<long long>(n_orig, lo + block));
      }
    } catch (...) {
      // a thread that cannot be started must not leave the others running unjoined
      for (std::thread &th : pool) th.join();
      throw;
    }
    for (std::thread &th : pool) th.join();
  }
}
