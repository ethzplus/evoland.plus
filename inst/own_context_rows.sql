/*
Which runs hold rows of their own in the tables that the allocation context of one period is
read from: one row per run and table. allocation_schedule.sql checks the same tables before a
run shares its parent's context, and also those behind the potentials, which are left out here
because the caller chooses whose potentials to use.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_run*}: the runs to check
- {id_period_post}: the posterior period
*/
select distinct
  id_run,
  'lulc_data_t' as table_name
from
  dl_db.lulc_data_slices_t
where
  id_run in ({id_run*})
  and id_period = {id_period_post} - 1
union all
select distinct
  id_run,
  'trans_demand_t' as table_name
from
  dl_db.trans_demand_t
where
  id_run in ({id_run*})
  and id_period = {id_period_post}
union all
select distinct
  id_run,
  'alloc_params_t' as table_name
from
  dl_db.alloc_params_t
where
  id_run in ({id_run*})
union all
select distinct
  id_run,
  'trans_viability_t' as table_name
from
  dl_db.trans_viability_t
where
  id_run in ({id_run*})
order by
  table_name,
  id_run
