/*
Change frequency of ensembles of simulated land use: per ensemble, posterior period and cell, the
share of the member runs that put the cell in a class other than its anterior class in the
reference run, or, given id_lulc_posterior, in that class. A cell that no member holds has no row.

The reference run reads its anterior land use through its lineage. Members are read from their own
rows of lulc_data_t, not through their lineage, as in brier_score.sql; n_members counts the
members that hold the cell.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_run_reference}: the run holding the anterior land use
- {id_period_anterior}
- {id_period_post*}
- {id_lulc_posterior}: the class to count, or NULL to count every class but the anterior one
Ensembles, one element per member run:
- {ensemble*}: name of the ensemble
- {id_run*}: the member run
*/
with
  -- the anterior land use of the reference run
  anterior as (
    select
      t.id_coord,
      t.id_lulc
    from
      dl_db.lulc_data_resolved_v t
    where
      t.id_run_origin = {id_run_reference}
      and t.id_period = {id_period_anterior}
  ),
  members as (
    select
      unnest([{ensemble*}]) as ensemble,
      unnest([{id_run*}]::integer[]) as id_run
  ),
  counts as (
    select
      m.ensemble,
      s.id_period as id_period_post,
      s.id_coord,
      count(*) as n_members,
      count(*) filter (
        where
          coalesce(s.id_lulc = {id_lulc_posterior}::integer, s.id_lulc != a.id_lulc)
      ) as n_counted
    from
      members m
      inner join dl_db.lulc_data_t s on s.id_run = m.id_run
      and s.id_period in ({id_period_post*})
      inner join anterior a using (id_coord)
    group by
      m.ensemble,
      s.id_period,
      s.id_coord
  )
select
  ensemble,
  id_period_post,
  id_coord,
  n_members::integer as n_members,
  n_counted / n_members as share
from
  counts
