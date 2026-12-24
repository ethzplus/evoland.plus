/*
The number of cells and the share of each land use class, per run and period. Each run reads
lulc_data_t through its lineage: per period, the rows of the nearest run that holds it.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {all_runs}: true to read every run, else the runs {id_run*}
*/
with
  -- per requested run and period, the nearest run of its lineage that holds land use for it
  nearest_lulc as (
    select
      id_run_origin,
      id_period,
      id_run
    from
      dl_db.lulc_data_nearest_v
    where
      {all_runs}
      or id_run_origin in ({id_run*})
  ),
  -- counted once per stored period, however many runs inherit it
  stored_counts as (
    select
      t.id_run,
      t.id_period,
      t.id_lulc,
      count(*)::integer as n_cells
    from
      dl_db.lulc_data_t t
      semi join nearest_lulc using (id_run, id_period)
    group by
      t.id_run,
      t.id_period,
      t.id_lulc
  )
select
  n.id_run_origin as id_run,
  c.id_period,
  c.id_lulc,
  c.n_cells,
  c.n_cells / sum(c.n_cells) over (partition by n.id_run_origin, c.id_period) as share
from
  nearest_lulc n
  inner join stored_counts c using (id_run, id_period)
order by
  n.id_run_origin,
  c.id_period,
  c.id_lulc
