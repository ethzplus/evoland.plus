# Utilities to download and manage files

In order to maintain a clean set of raw data files, these functions help
with retrieving the raw data from an online source and caching it.

## Usage

``` r
download_and_verify(
  df_in,
  target_dir = getOption("evoland.plus.cachedir"),
  overwrite = FALSE
)
```

## Arguments

- df_in:

  Data frame with 'url' and 'md5sum' columns. This can be retrieved from
  the `sources` column of
  [pred_meta_t](https://ethzplus.github.io/evoland.plus/dev/reference/pred_meta_t.md).

- target_dir:

  Target directory for downloads, defaults to option
  `evoland.plus.cachedir`

- overwrite:

  Whether to overwrite existing files (default: FALSE)

## Value

`df_in` as a data.table, with the added columns:

- `md5sum_actual`: MD5 checksum of the downloaded file; for a file
  already in `target_dir`, which is not checked again, the given
  `md5sum`

- `local_filename`: name of the file

- `local_path`: path to the file, including `target_dir`

## Functions

- `download_and_verify()`: Download a set of files and check their
  integrity against their md5 checksum
