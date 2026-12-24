/*
Cross-tabulation of the land use of two periods: per pair of classes, the number of cells in
the first class in id_period_anterior and in the second in id_period_post. Each period is read
through the lineage of its own run. Cells missing from either period are ignored.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_period_anterior}, {id_run_anterior}: the anterior period and the run it is read from
- {id_period_post}, {id_run_post}: the posterior period and the run it is read from
*/
with
  anterior as (
    select
      id_coord,
      id_lulc
    from
      dl_db.lulc_data_resolved_v
    where
      id_run_origin = {id_run_anterior}
      and id_period = {id_period_anterior}
  ),
  post as (
    select
      id_coord,
      id_lulc
    from
      dl_db.lulc_data_resolved_v
    where
      id_run_origin = {id_run_post}
      and id_period = {id_period_post}
  )
select
  a.id_lulc as id_lulc_anterior,
  p.id_lulc as id_lulc_posterior,
  count(*)::integer as n_cells
from
  anterior a
  inner join post p using (id_coord)
group by
  a.id_lulc,
  p.id_lulc
order by
  a.id_lulc,
  p.id_lulc
