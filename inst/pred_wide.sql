/*
Predictor data in wide format, one row per coordinate point and anterior period at which the
point holds the anterior class of one of the transitions, with its class in the following
period. Reads one resolved slice per predictor and period, preferring period-specific data
over the id_period = 0 static fallback.
Assumes that the read expressions return a single run.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_period_anterior*}
- {id_period_posterior*}: id_period_anterior + 1
- {id_pred*}: the predictors stored in pred_data_t, not the neighbor predictors
Columns:
- {pred_cols*}: the pivoted column names, `id_pred_<n>` for each of `id_pred`
Data sources:
- {trans_read_expr}: the rows of trans_meta_t of the transitions
- {lulc_data_read_expr}
- {pred_data_read_expr}
*/
with
  anterior_coords as (
    -- the points that can undergo one of the transitions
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
  -- a predictor may carry both a period-specific value and an id_period = 0
  -- fallback (e.g. a climate baseline overridden by a scenario projection).
  -- id_period = 0 is a *fallback*, so the period-specific slice must win; without
  -- this, first() below would pick either row nondeterministically.
  --
  -- Precedence is decided per *slice*, not per coordinate: if a predictor has any
  -- data at an anterior period, that whole slice is used and its id_period = 0 rows
  -- are ignored for that period. This mirrors the data_present / best_run logic in
  -- get_evoland_db_read_expr() and is the same tradeoff -- falling through per
  -- id_coord would be harder to reason about and much more expensive.
  --
  -- Resolved against pred_data_t as a whole, deliberately before anterior_coords is
  -- joined in: within one transition's coordinates, a predictor whose slice exists
  -- but covers none of them is indistinguishable from one that has no slice at all,
  -- and would silently fall back to id_period = 0.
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
      -- join the points first and the slices as an inner join: otherwise DuckDB builds its
      -- hash table on every point and predictor, at up to twice the memory. A slice is
      -- unique per predictor and anterior period, so the inner join adds no rows. DuckDB
      -- evaluates the or faster than `in (0, id_period_anterior)`.
      inner join anterior_coords ac on ac.id_coord = pd.id_coord
      and (
        pd.id_period = 0
        or pd.id_period = ac.id_period_anterior
      )
      inner join pred_slice ps on ps.id_pred = pd.id_pred
      and ps.id_period = pd.id_period
      and ps.id_period_anterior = ac.id_period_anterior
      -- pred_slice picks the winning slices, but restate the candidates so that the scan
      -- still prunes to their partitions rather than reading every period
    where
      pd.id_period in (0, {id_period_anterior*})
      and pd.id_pred in ({id_pred*})
  ),
  -- a resolved slice need not cover any of the coordinates selected above, and a
  -- predictor may have no slice at all. The explicit column list still yields a column
  -- for each absent slice, filled with NULL; the caller substitutes a fill value.
  -- The parentheses matter: without them, the IN list binds to id_pred alone, and DuckDB
  -- (>= 2.0) cannot infer the pivot values of a CTE.
  pred_wide as (
    pivot pred_data_long on ('id_pred_' || id_pred) in ({pred_cols*}) using first(value)
    group by
      id_coord,
      id_period_anterior
  )
-- left joins, so that a point without land use in the following period, or without any
-- resolved predictor value, is still returned.
-- id_coord and id_period_anterior identify each row. The fitting workers drop them before
-- training, but they are kept for spatial or temporal resampling (ethzplus/evoland.plus#90).
-- id_period_anterior could also become a predictor itself: as such, it would make the
-- transition model time-inhomogeneous (its probabilities change with the period); a
-- predictor counting the periods since a cell last changed would make it semi-Markov
-- (dependent on how long a cell has been in its class), which the current first-order
-- model, conditioned on the anterior class only, is not.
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
-- DuckDB returns rows in no fixed order; subsampling and order-sensitive learners (ranger)
-- replay only on a fixed one
order by
  ac.id_coord,
  ac.id_period_anterior;
