# Neighbours within a distance, handed out in chunks of complete neighbourhoods

Points are indexed in a spatial hash map with cells of size
max_distance, so the candidates of a point are in its own and the eight
adjacent cells. Instead of returning the whole edge list, it calls
`callback` with a chunk (a data.table compatible List) as soon as at
least `chunk_rows` pairs have accumulated, and only after an origin's
neighbourhood is complete. To get the whole table in memory, pass an
accumulating callback. Every chunk therefore holds all neighbours of its
origins, in both directions, and chunks are disjoint in id_coord_origin.
Memory is bounded by the chunk, not by the table.

## Usage

``` r
distance_neighbors_chunked_cpp(
  coords_t,
  max_distance,
  breaks,
  chunk_rows,
  callback,
  quiet = FALSE
)
```

## Arguments

- coords_t:

  DataFrame with id_coord, lon, lat

- max_distance:

  Maximum distance (coordinate units)

- breaks:

  Distance class breaks; with at least two, chunks get an integer
  distance_class column (codes of cut(right = FALSE, include.lowest =
  TRUE)).

- chunk_rows:

  Pairs per chunk (at least; a chunk ends with a complete neighbourhood)

- callback:

  R function called with each chunk

- quiet:

  Suppress progress output

## Value

Total number of pairs, as a double: the count can exceed R's 32-bit
integers
