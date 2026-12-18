/*
The stored transition models, each with the runs that use it: those whose read of
trans_models_t through their lineage returns it, as the model's run is the closest in their
lineage with models of its transition.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {all_runs}: true to read the models of every run, else those of {id_run*}
- {all_trans}: true to read the models of every transition, else those of {id_trans*}
Data sources:
- {trans_models_read_expr}: trans_models_t as stored
- {runs_read_expr}: runs_t
*/
with recursive
  -- each run as id_run_origin, with itself and its ancestors as id_run
  lineage as (
    select
      id_run as id_run_origin,
      id_run,
      parent_id_run,
      0 as inheritance_distance
    from
      {runs_read_expr}
    union all
    select
      l.id_run_origin,
      r.id_run,
      r.parent_id_run,
      l.inheritance_distance + 1 as inheritance_distance
    from
      {runs_read_expr} r
      inner join lineage l on r.id_run = l.parent_id_run
  ),
  present as (
    select distinct
      id_run,
      id_trans
    from
      {trans_models_read_expr}
  ),
  nearest as (
    select
      l.id_run_origin,
      p.id_trans,
      arg_min(p.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join present p using (id_run)
    group by all
  ),
  users as (
    select
      id_run,
      id_trans,
      list(id_run_origin order by id_run_origin) as id_run_users
    from
      nearest
    group by all
  )
select
  m.*,
  u.id_run_users
from
  {trans_models_read_expr} m
  left join users u using (id_run, id_trans)
where
  ({all_runs} or m.id_run in ({id_run*}))
  and ({all_trans} or m.id_trans in ({id_trans*}))
order by
  m.id_run,
  m.id_trans,
  m.learner_id
