/*
The stored transition models, each with the runs that use it: those whose read of
trans_models_t through their lineage returns it, as the model's run is the closest in their
lineage with models of its transition.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {all_runs}: true to read the models of every run, else those of {id_run*}
- {all_trans}: true to read the models of every transition, else those of {id_trans*}
*/
with
  users as (
    select
      id_run,
      id_trans,
      list(id_run_origin order by id_run_origin) as id_run_users
    from
      dl_db.trans_models_nearest_v
    group by all
  )
select
  m.*,
  u.id_run_users
from
  dl_db.trans_models_t m
  left join users u using (id_run, id_trans)
where
  ({all_runs} or m.id_run in ({id_run*}))
  and ({all_trans} or m.id_trans in ({id_trans*}))
order by
  m.id_run,
  m.id_trans,
  m.learner_id
