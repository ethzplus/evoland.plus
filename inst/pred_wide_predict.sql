/*
Provides inference time design matrix for transitions for a chosen transition and period.
Reads one resolved slice per predictor, preferring period-specific data over the
id_period = 0 static fallback.
Assumes that the read expressions return a single run.
Neighbor predictors are not read from pred_data_t but counted on the anterior map.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {trans_condition}
- {id_period_anterior}
- {id_pred*}: the selected stored predictors of the transition(s)
Columns, each a list with a leading comma that may be empty, see pred_wide_cols():
- {stored_cols}: one `id_pred_<n>` per stored predictor, aggregating its rows in pred_data_t
- {neighbor_cols}: one `id_pred_<n>` per neighbor predictor, counting neighbors n by
  their class on the anterior map m
Data sources:
- {trans_meta_read_expr}
- {lulc_data_read_expr}
- {pred_data_read_expr}
- {neighbors_read_expr}
*/
with
  trans_select as (
    -- find anterior land cover for the given transition
    select
      id_lulc_anterior
    from
      {trans_meta_read_expr}
    where
      {trans_condition}
  ),
  anterior_map as (
    select
      id_coord,
      id_lulc
    from
      {lulc_data_read_expr}
    where
      id_period = {id_period_anterior}
  ),
  anterior_coords as (
    -- we only infer the transition potential where id_coord had the anterior land cover
    -- in the previous period
    select
      id_coord,
      id_lulc
    from
      anterior_map
    where
      id_lulc in (
        select
          id_lulc_anterior
        from
          trans_select
      )
  ),
  -- a predictor may carry both a period-specific value and an id_period = 0
  -- fallback (e.g. a climate baseline overridden by a scenario projection).
  -- id_period = 0 is a *fallback*, so the period-specific slice must win; without
  -- this, first() below would pick either row nondeterministically.
  --
  -- Precedence is decided per *slice*, not per coordinate: if a predictor has any
  -- data at the target period, that whole slice is used and its id_period = 0 rows
  -- are ignored. This mirrors the data_present / best_run logic in
  -- get_evoland_db_read_expr() and is the same tradeoff -- falling through per
  -- id_coord would be harder to reason about and much more expensive. Only two
  -- periods are in scope here, so max(id_period) is the more specific of them.
  --
  -- Resolved against pred_data_t as a whole, deliberately before anterior_coords is
  -- joined in: within one transition's coordinates, a predictor whose slice exists
  -- but covers none of them is indistinguishable from one that has no slice at all,
  -- and would silently fall back to id_period = 0.
  pred_slice as (
    select
      id_pred,
      max(id_period) as id_period
    from
      {pred_data_read_expr}
    where
      id_period in (0, {id_period_anterior})
      and id_pred in ({id_pred*})
    group by
      id_pred
  ),
  pred_data_long as (
    select
      ac.id_coord,
      pd.id_pred,
      pd.value
    from
      {pred_data_read_expr} pd
      -- pred_slice picks the winning one of the two, but restate the candidates so that
      -- the scan still prunes to their partitions rather than reading every period
      semi join pred_slice ps on ps.id_pred = pd.id_pred
      and ps.id_period = pd.id_period
      inner join anterior_coords ac on ac.id_coord = pd.id_coord
    where
      pd.id_period in (0, {id_period_anterior})
      and pd.id_pred in ({id_pred*})
  ),
  -- a resolved slice need not cover any of the coordinates selected above, and a
  -- predictor may have no slice at all; its column is then NULL, and the application
  -- side substitutes a fill value
  stored_wide as (
    select
      id_coord {stored_cols}
    from
      pred_data_long
    group by
      id_coord
  ),
  -- one pass over the neighborhoods for all neighbor predictors, rather than one per
  -- predictor
  neighbor_wide as (
    select
      n.id_coord_origin as id_coord {neighbor_cols}
    from
      {neighbors_read_expr} n
      semi join anterior_coords ac on ac.id_coord = n.id_coord_origin
      inner join anterior_map m on m.id_coord = n.id_coord_neighbor
    group by
      n.id_coord_origin
  )
  -- left joins, so that a coordinate that neither the resolved slices nor any neighbor
  -- covers is still returned, with NULL predictors, rather than going missing from the
  -- design matrix
select
  ac.id_coord,
  ac.id_lulc,
  sw.* exclude (id_coord),
  nw.* exclude (id_coord)
from
  anterior_coords ac
  left join stored_wide sw on sw.id_coord = ac.id_coord
  left join neighbor_wide nw on nw.id_coord = ac.id_coord
