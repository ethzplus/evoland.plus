# Calculate class statistics (patch metrics) for a raster matrix.

This function identifies connected components (patches) and calculates:

- Mean patch area

- Standard deviation of patch area

- Mean patch elongation (based on moments of inertia) NA values in the
  input matrix are treated as background and ignored.

## Usage

``` r
calculate_class_stats_cpp(mat, cellsize, directions = 8L)
```

## Arguments

- mat:

  IntegerMatrix representing the landscape/raster.

- cellsize:

  The side length of a cell (resolution).

- directions:

  8 (default): cells touching by an edge or a corner belong to one patch
  (queen); 4: by an edge only (rook), the adjacency the CLUMPY patch
  grower uses (Mazy 2022, App. 3.I.2).

## Value

DataFrame containing class-level statistics.
