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
*/
with
  -- the transitions the run models; a transition without a viability row is viable
  viable_trans as (
    select
      m.id_trans,
      m.id_lulc_anterior
    from
      dl_db.trans_meta_t m
      left join (
        select
          id_trans,
          is_viable
        from
          dl_db.trans_viability_resolved_v
        where
          id_run_origin = {id_run}
      ) v using (id_trans)
    where
      coalesce(v.is_viable, true)
      and (
        {all_trans}
        or m.id_trans in ({id_trans*})
      )
  ),
  lulc as (
    select
      t.*
    from
      dl_db.lulc_data_resolved_v t
    where
      t.id_run_origin = {id_run}
      and t.id_period in ({id_period_anterior*}, {id_period_posterior*})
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
      dl_db.pred_data_nearest_v n
      inner join unnest([{id_period_anterior*}]) as p (id_period_anterior)
        on n.id_period in (0, p.id_period_anterior)
    where
      n.id_run_origin = {id_run}
      and n.id_pred in ({id_pred*})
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
      dl_db.pred_data_t pd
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
