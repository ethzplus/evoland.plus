/*
The land use transitions of one run as a subquery: per coordinate point and period, its class
in the previous period and in the period itself, with every period read through the lineage of
the run.

Interpolated by `ducklake_db$interpolate_sql()`, requiring
Filters:
- {id_run}: the run whose lineage is read
*/
(
  with
    lulc as (
      select
        id_period,
        id_coord,
        id_lulc
      from
        dl_db.lulc_data_resolved_v
      where
        id_run_origin = {id_run}
    )
  select
    curr.id_period,
    prev.id_lulc as id_lulc_anterior,
    curr.id_lulc as id_lulc_posterior,
    curr.id_coord
  from
    lulc curr
    inner join lulc prev on curr.id_coord = prev.id_coord
    and curr.id_period = prev.id_period + 1
)
