/*
The viable transitions of one run without a usable model: none of the models the run reads
for the transition has both a full learner and the selection score. Transition viability and
trans_models_t are each read through the lineage of the run: per transition, the rows of the
nearest run of the lineage that holds any.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_run}: the run whose lineage is read
- {select_score}: the name of the cross-validation score that selects the model
Data sources:
- {runs_read_expr}
- {trans_meta_read_expr}
- {trans_viability_read_expr}, {trans_models_read_expr}: every run's own rows, as stored
*/
with recursive
  -- each requested run as id_run_origin, with itself and its ancestors as id_run
  lineage as (
    select
      id_run as id_run_origin,
      id_run,
      parent_id_run,
      0 as inheritance_distance
    from
      {runs_read_expr}
    where
      id_run in ({id_run})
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
  -- per transition, the nearest run of the lineage that sets its viability
  nearest_viability as (
    select
      s.id_trans,
      arg_min(s.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join (
        select distinct
          id_run,
          id_trans
        from
          {trans_viability_read_expr}
      ) s using (id_run)
    group by
      s.id_trans
  ),
  -- the transitions the run models; a transition without a viability row is viable
  viable_trans as (
    select
      m.id_trans
    from
      {trans_meta_read_expr} m
      left join (
        select
          v.id_trans,
          v.is_viable
        from
          {trans_viability_read_expr} v
          semi join nearest_viability using (id_run, id_trans)
      ) v using (id_trans)
    where
      coalesce(v.is_viable, true)
  ),
  -- per transition, the nearest run of the lineage that holds models for it
  nearest_trans_models as (
    select
      s.id_trans,
      arg_min(s.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join (
        select distinct
          id_run,
          id_trans
        from
          {trans_models_read_expr}
      ) s using (id_run)
    group by
      s.id_trans
  ),
  usable_models as (
    select
      t.id_trans
    from
      {trans_models_read_expr} t
      semi join nearest_trans_models using (id_run, id_trans)
    where
      t.learner_full is not null
      and t.crossval_score[{select_score}] is not null
  )
select
  id_trans
from
  viable_trans
  anti join usable_models using (id_trans)
order by
  id_trans
