/*
Allocation-ready transition potentials of one posterior period: the raw potentials scaled per
transition to the rate of the transition, then closed per coordinate point so that its values
sum to at most 1. Potentials and rates are each read through the lineage of their own run.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_period_post}
- {id_run_trans_pot}: the run whose raw potentials are read
- {id_run}: the run whose rates the potentials are scaled to
*/
with
  raw as (
    select
      t.id_trans,
      t.id_coord,
      t.id_period_post,
      t.value,
      r.rate,
      avg(t.value) over (
        partition by
          t.id_trans
      ) as mean_value
    from
      dl_db.trans_pot_resolved_v t
      inner join dl_db.trans_demand_resolved_v r on r.id_trans = t.id_trans
      and r.id_period = t.id_period_post
    where
      t.id_run_origin = {id_run_trans_pot}
      and r.id_run_origin = {id_run}
      and t.id_period_post = {id_period_post}
  ),
  scaled as (
    select
      id_trans,
      id_coord,
      id_period_post,
      case
        when mean_value > 0 then value * rate / mean_value
        else 0.0
      end as scaled_value
    from
      raw
  ),
  closed as (
    select
      id_trans,
      id_coord,
      id_period_post,
      case
        when sum(scaled_value) over (
          partition by
            id_coord
        ) > 1.0 then scaled_value / sum(scaled_value) over (
          partition by
            id_coord
        )
        else scaled_value
      end as value
    from
      scaled
  )
select
  id_trans,
  id_coord,
  id_period_post,
  value
from
  closed
