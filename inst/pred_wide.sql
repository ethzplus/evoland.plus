/*
Predictors in wide format: one row per coordinate point and anterior period at which the point
holds the anterior class of one of the transitions, with its class in the following period.
Land use and predictors are read through the lineage of one run: per slice (a period of land
use, a predictor in a period), the rows of the nearest run of the lineage that holds it.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_run}: the run whose lineage is read
- {all_trans}: true to read every viable transition, false to read those of {id_trans*}
- {id_trans*}
- {id_period_anterior*}
- {id_period_posterior*}: id_period_anterior + 1
- {id_pred*}: the predictors stored in pred_data_t, not the neighbor predictors
Columns:
- {pred_cols}: the quoted, comma-separated pivot columns, `id_pred_<n>` for each of `id_pred`
Data sources:
- {runs_read_expr}
- {trans_meta_read_expr}
- {trans_viability_read_expr}, {lulc_data_read_expr}, {pred_data_read_expr}: every run's own
  rows, as stored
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
      m.id_trans,
      m.id_lulc_anterior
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
  -- per period, the nearest run of the lineage that holds land use for it
  nearest_lulc as (
    select
      s.id_period,
      arg_min(s.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join (
        select distinct
          id_run,
          id_period
        from
          {lulc_data_read_expr}
          -- keeps the scan from reading every run's files
          semi join lineage using (id_run)
        where
          id_period in ({id_period_anterior*}, {id_period_posterior*})
      ) s using (id_run)
    group by
      s.id_period
  ),
  lulc as (
    select
      t.*
    from
      {lulc_data_read_expr} t
      semi join nearest_lulc using (id_run, id_period)
    where
      -- restated, so that the scan reads these periods only
      t.id_period in ({id_period_anterior*}, {id_period_posterior*})
  ),
  -- per predictor and period, the nearest run of the lineage that holds it
  nearest_pred as (
    select
      s.id_pred,
      s.id_period,
      arg_min(s.id_run, l.inheritance_distance) as id_run
    from
      lineage l
      inner join (
        select distinct
          id_run,
          id_pred,
          id_period
        from
          {pred_data_read_expr}
          -- keeps the scan from reading every run's files
          semi join lineage using (id_run)
        where
          id_period in (0, {id_period_anterior*})
          and id_pred in ({id_pred*})
      ) s using (id_run)
    group by
      s.id_pred,
      s.id_period
  ),
  anterior_coords as (
    select
      id_coord,
      id_period as id_period_anterior,
      id_lulc as id_lulc_anterior
    from
      lulc
    where
      id_period in ({id_period_anterior*})
      and id_lulc in (
        select
          id_lulc_anterior
        from
          viable_trans
      )
  ),
  posterior_coords as (
    select
      id_coord,
      id_period - 1 as id_period_anterior,
      id_lulc as id_lulc_posterior
    from
      lulc
    where
      id_period in ({id_period_posterior*})
  ),
  -- per predictor and anterior period, the slice to read: the period's own data if there is
  -- any, else the static data (id_period = 0). Decided per slice, not per point, so that a
  -- slice covering none of the points still wins.
  pred_slice as (
    select
      n.id_pred,
      p.id_period_anterior,
      max(n.id_period) as id_period,
      arg_max(n.id_run, n.id_period) as id_run
    from
      nearest_pred n
      inner join unnest([{id_period_anterior*}]) as p (id_period_anterior)
        on n.id_period in (0, p.id_period_anterior)
    group by
      n.id_pred,
      p.id_period_anterior
  ),
  pred_data_long as (
    select
      ac.id_coord,
      ac.id_period_anterior,
      pd.id_pred,
      pd.value
    from
      {pred_data_read_expr} pd
      -- the points first, then the slices as an inner join (a slice is unique per predictor
      -- and period): otherwise DuckDB builds its hash table on every point and predictor, at
      -- up to twice the memory. The or is faster than `in (0, id_period_anterior)`.
      inner join anterior_coords ac on ac.id_coord = pd.id_coord
      and (
        pd.id_period = 0
        or pd.id_period = ac.id_period_anterior
      )
      inner join pred_slice ps on ps.id_pred = pd.id_pred
      and ps.id_period = pd.id_period
      and ps.id_run = pd.id_run
      and ps.id_period_anterior = ac.id_period_anterior
    where
      -- restated so that the scan prunes to these partitions
      pd.id_period in (0, {id_period_anterior*})
      and pd.id_pred in ({id_pred*})
  ),
  -- the explicit column list yields a column also for a predictor without values. The
  -- parentheses matter: without them, the in list binds to id_pred alone, and DuckDB cannot
  -- infer the pivot values of a CTE.
  pred_wide as (
    pivot pred_data_long on ('id_pred_' || id_pred) in ({pred_cols}) using first(value)
    group by
      id_coord,
      id_period_anterior
  )
-- left joins keep points without land use in the following period or without predictor values
select
  ac.id_coord,
  ac.id_period_anterior,
  ac.id_lulc_anterior,
  pc.id_lulc_posterior,
  pdata.* exclude (id_coord, id_period_anterior)
from
  anterior_coords ac
  left join posterior_coords pc using (id_coord, id_period_anterior)
  left join pred_wide pdata using (id_coord, id_period_anterior)
-- a fixed order, so that subsampling and order-sensitive learners (ranger) replay
order by
  ac.id_coord,
  ac.id_period_anterior;
