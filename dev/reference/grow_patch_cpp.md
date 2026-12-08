# Grow a single land-use patch from a pivot cell (C++)

The patch grower of
[`allocate_clumpy_cpp()`](https://ethzplus.github.io/evoland.plus/dev/reference/allocate_clumpy_cpp.md).
On success the allocated cells are written back into `landscape` (set to
`to_class`); on failure nothing is committed.

## Usage

``` r
grow_patch_cpp(
  landscape,
  ant_landscape,
  nrow,
  ncol,
  cell,
  value,
  pivot,
  area,
  from_class,
  to_class,
  elongation,
  avoid_aggregation
)
```

## Arguments

- landscape:

  IntegerVector of current LULC values (row-major, NA for no-data);
  modified in place.

- ant_landscape:

  IntegerVector of anterior LULC values.

- nrow, ncol:

  Raster dimensions.

- cell, value:

  The potentials of the transition: 1-based cells, ascending, and their
  values, finite and above 0.

- pivot:

  1-based pivot cell.

- area:

  Patch area (cells).

- from_class, to_class:

  Source/target LULC classes.

- elongation:

  Target elongation in \[0, 1\] (0 = isometric).

- avoid_aggregation:

  If TRUE, the patch is all-or-nothing: it fails if it would touch
  another patch of the transition (a `from_class` cell of
  `ant_landscape` that is `to_class` in `landscape`) or cannot reach
  `area`. If FALSE, it may touch other patches and stops where it runs
  out of `from_class` cells.

## Value

1-based integer vector of allocated cells (incl. pivot), or empty if the
patch failed or the pivot is not an available `from_class` cell.
