/*
Predictors in wide format: one row per coordinate point and anterior period at which the point
holds the anterior class of one of the transitions, with its class in the following period.
Assumes that the read expressions return a single run.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_period_anterior*}
- {id_period_posterior*}: id_period_anterior + 1
- {id_pred*}: the predictors stored in pred_data_t, not the neighbor predictors
Columns:
- {pred_cols}: the quoted, comma-separated pivot columns, `id_pred_<n>` for each of `id_pred`
Data sources:
- {trans_read_expr}: the rows of trans_meta_t of the transitions
- {lulc_data_read_expr}
- {pred_data_read_expr}
*/
with
  anterior_coords as (
    select
      id_coord,
      id_period as id_period_anterior,
      id_lulc as id_lulc_anterior
    from
      {lulc_data_read_expr}
    where
      id_period in ({id_period_anterior*})
      and id_lulc in (
        select
          id_lulc_anterior
        from
          {trans_read_expr}
      )
  ),
  posterior_coords as (
    select
      id_coord,
      id_period - 1 as id_period_anterior,
      id_lulc as id_lulc_posterior
    from
      {lulc_data_read_expr}
    where
      id_period in ({id_period_posterior*})
  ),
  -- per predictor and anterior period, the slice to read: the period's own data if there is
  -- any, else the static data (id_period = 0). Decided per slice, not per point, and against
  -- all of pred_data_t, so that a slice covering none of the points still wins.
  pred_slice as (
    select
      s.id_pred,
      p.id_period_anterior,
      max(s.id_period) as id_period
    from
      (
        select distinct
          id_pred,
          id_period
        from
          {pred_data_read_expr}
        where
          id_period in (0, {id_period_anterior*})
          and id_pred in ({id_pred*})
      ) as s
      inner join unnest([{id_period_anterior*}]) as p (id_period_anterior)
        on s.id_period in (0, p.id_period_anterior)
    group by
      s.id_pred,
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
