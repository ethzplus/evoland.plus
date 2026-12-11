# Ingest a raster predictor

*Note: this how-to guide assumes that you know the basic `evoland.plus`
workflow from the
[tutorial](https://ethzplus.github.io/evoland.plus/dev/articles/evoland.plus.md).*

Predictors usually come as files, such as GeoTIFFs from a data provider.
This guide reads one GeoTIFF onto the coordinate points of an
`evoland_db` and records where it came from. So that this guide runs
without network access, a hidden setup chunk has written a synthetic
GeoTIFF, `accessibility.tif`, to a temporary directory, on the same 100
m grid as the coordinate points of `db`.

## 1 Download and verify the file

[`download_and_verify()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_download.md)
takes a table of URLs and their MD5 checksums, downloads each file into
a cache directory, and warns if a file does not match its checksum. The
table format is handy if a single predictor is a composite of multiple
remote files. Our single file is local, so its URL uses the `file://`
scheme; the commented lines show how remote files are listed. Because
the file is locally available, we can already compute its checksum;
normally, you would download it a first time and pin its checksum
afterwards. A later checksum mismatch would most likely indicate that a
new version of the source data has (silently) been released at the same
URL.

``` r

sources <- data.table(
  url = paste0("file://", geotiff),
  # url = "https://example.org/archive/accessibility.tif",
  # url = "ftp://ftp.example.org/drivers/accessibility.tif",
  md5sum = unname(tools::md5sum(geotiff))
)

fetched <- download_and_verify(
  sources,
  target_dir = file.path(tempdir(), "evoland-cache")
)
```

    Downloading: file:///tmp/RtmpffhDfM/predictor-sources/accessibility.tif

``` r

fetched[, .(local_filename, checksum_matches = md5sum == md5sum_actual)]
```

          local_filename checksum_matches
                  <char>           <lgcl>
    1: accessibility.tif             TRUE

The checksum matches, and `fetched$local_path` holds the path of the
cached copy. Files already in the cache are not downloaded again.

## 2 Read the raster and extract its values

We read the cached file with `terra` and extract one value per
coordinate point with terra’s
[`extract()`](https://rspatial.github.io/terra/reference/extract.html),
which takes our `coords_t` as the locations.

``` r

accessibility_at_coords <-
  terra::rast(fetched$local_path) |>
  terra::extract(db$coords_t)
accessibility_at_coords
```

          id_coord         layer     value
             <int>        <fctr>     <num>
       1:        1 accessibility 0.6047481
       2:        2 accessibility 0.5847029
       3:        3 accessibility 0.5989803
       4:        4 accessibility 0.6066279
       5:        5 accessibility 0.5984811
      ---
    1596:     1596 accessibility 0.3215054
    1597:     1597 accessibility 0.2813741
    1598:     1598 accessibility 0.2677073
    1599:     1599 accessibility 0.2341821
    1600:     1600 accessibility 0.2412763

Each of the 1600 coordinate points received a value.
[`extract()`](https://rspatial.github.io/terra/reference/extract.html)
reads the raster cell that contains each point, without resampling; a
raster on another grid should first be brought onto the grid of the
coordinates, e.g. with
[`terra::project()`](https://rspatial.github.io/terra/reference/project.html)
or
[`terra::resample()`](https://rspatial.github.io/terra/reference/resample.html).
It also accepts a `SpatVector`, see
[`?terra_methods`](https://ethzplus.github.io/evoland.plus/dev/reference/terra_methods.md).

## 3 Add the predictor

[`add_predictor()`](https://ethzplus.github.io/evoland.plus/dev/reference/pred_data_t.md)
stores the values together with their metadata. Accessibility does not
change over time, so we store it under the static period `0`. The
`sources` table goes into the predictor metadata, so that the file can
be fetched and verified again later.

``` r

add_predictor(
  db,
  pred_data_raw = accessibility_at_coords[, .(id_coord, id_period = 0L, value)],
  name = "accessibility",
  fill_value = NA,
  pretty_name = "Accessibility",
  description = "Driver of the synthetic landscape, see ?synthetic_landscape",
  orig_format = "GeoTIFF, EPSG:3857, 100 m",
  sources = sources
)
db$pred_sources_v
```

                                                              url
                                                           <char>
    1: file:///tmp/RtmpffhDfM/predictor-sources/accessibility.tif
                                 md5sum
                                 <char>
    1: d7a4d6358dc7aa3e1c26ecaa6ef8fe86

`db$pred_sources_v` lists the URL and checksum of every predictor’s
sources: the table to pass to
[`download_and_verify()`](https://ethzplus.github.io/evoland.plus/dev/reference/util_download.md)
to rebuild the cache on another machine.
