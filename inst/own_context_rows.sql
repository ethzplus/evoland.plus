/*
Which runs hold rows of their own in the tables that the allocation context of one period is
read from: one row per run and table. allocation_schedule.sql checks the same tables before a
run shares its parent's context, and also those behind the potentials, which are left out here
because the caller chooses whose potentials to use.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_run*}: the runs to check
- {id_period_post}: the posterior period
Data sources, each read as stored, i.e. every run's own rows:
- {lulc_read_expr}: lulc_data_t
- {demand_read_expr}: trans_demand_t
- {params_read_expr}: alloc_params_t
- {viability_read_expr}: trans_viability_t
*/
select distinct
  id_run,
  'lulc_data_t' as table_name
from
  {lulc_read_expr}
where
  id_run in ({id_run*})
  and id_period = {id_period_post} - 1
union all
select distinct
  id_run,
  'trans_demand_t' as table_name
from
  {demand_read_expr}
where
  id_run in ({id_run*})
  and id_period = {id_period_post}
union all
select distinct
  id_run,
  'alloc_params_t' as table_name
from
  {params_read_expr}
where
  id_run in ({id_run*})
union all
select distinct
  id_run,
  'trans_viability_t' as table_name
from
  {viability_read_expr}
where
  id_run in ({id_run*})
order by
  table_name,
  id_run
