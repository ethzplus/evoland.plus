/*
The transition-predictor pairs of the viable transitions of one run as a subquery, with
trans_preds_t and transition viability each read through the lineage of the run: per pair,
the row of the nearest run of the lineage that holds it, so that a run's deselection wins over
an inherited selection.

Interpolated by `ducklake_db$interpolate_sql()`, requiring
Filters:
- {id_run}: the run whose lineage is read
- {all_trans}: true to read every viable transition, false to read those of {id_trans*}
- {id_trans*}
Data sources:
- {runs_read_expr}
- {trans_meta_read_expr}
- {trans_viability_read_expr}, {trans_preds_read_expr}: every run's own rows, as stored
Output: the columns of trans_preds_t
*/
(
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
        and (
          {all_trans}
          or m.id_trans in ({id_trans*})
        )
    ),
    -- per transition and predictor, the nearest run of the lineage that holds the pair
    nearest_trans_preds as (
      select
        s.id_pred,
        s.id_trans,
        arg_min(s.id_run, l.inheritance_distance) as id_run
      from
        lineage l
        inner join (
          select distinct
            id_run,
            id_pred,
            id_trans
          from
            {trans_preds_read_expr}
        ) s using (id_run)
      group by
        s.id_pred,
        s.id_trans
    )
  select
    t.*
  from
    {trans_preds_read_expr} t
    semi join nearest_trans_preds using (id_run, id_pred, id_trans)
    semi join viable_trans using (id_trans)
)
