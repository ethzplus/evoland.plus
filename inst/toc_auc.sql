/*
AUC of the Total Operating Characteristic of ensembles of simulated land use, scored as
forecasts of where the observed land use changed, per ensemble and, optionally, per anterior
class; and the coverage of the scored cells by each member run, which the scores rely on.

Per cell, an ensemble of m runs forecasts change with the share of its runs that put the cell
in a class other than its anterior class. The AUC is the Mann-Whitney statistic of that
forecast against the observed change: the share of pairs of a changed and an unchanged cell in
which the changed cell has the higher forecast, ties counted half. From the sum of the ranks of
the changed cells, with tied forecasts sharing the mean of their ranks, it is
(rank_sum - n_changed (n_changed + 1) / 2) / (n_changed n_unchanged). It is undefined where
no cell or every cell changed.

The reference run reads its maps and transition viability through its lineage. Members are
read from their own rows of lulc_data_t, not through their lineage, as in brier_score.sql. The
scores are only valid if every member covers every scored cell, which "coverage" reports.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {id_run_reference}: the run holding the anterior and observed map
- {id_period_anterior}
- {id_period_post}
- {changeable_only}: if true, only cells whose anterior class has a viable transition
- {exclude_id_lulc*}: classes whose cells, as anterior or observed class, are left out
Ensembles, one element per member run:
- {ensemble*}: name of the ensemble
- {ensemble_position*}: position of the ensemble in the order given, for the output
- {id_run*}: the member run
Data sources:
- {runs_read_expr}
- {trans_meta_read_expr}
- {trans_viability_read_expr}, {lulc_data_read_expr}: every run's own rows, as stored
Output:
- {`result`}: "coverage", "overall" or "per_anterior"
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
      id_run in ({id_run_reference})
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
        where
          id_period in ({id_period_anterior}, {id_period_post})
      ) s using (id_run)
    group by
      s.id_period
  ),
  -- the anterior and observed map of the reference run
  reference_maps as (
    select
      t.*
    from
      {lulc_data_read_expr} t
      semi join nearest_lulc using (id_run, id_period)
    where
      -- restated, so that the scan reads these periods only
      t.id_period in ({id_period_anterior}, {id_period_post})
  ),
  members as (
    select
      unnest([{ensemble*}]) as ensemble,
      unnest([{ensemble_position*}]::integer[]) as ensemble_position,
      unnest([{id_run*}]::integer[]) as id_run
  ),
  ensembles as (
    select
      ensemble,
      any_value(ensemble_position) as ensemble_position,
      count(*) as m
    from
      members
    group by
      ensemble
  ),
  cells as (
    select
      a.id_coord,
      a.id_lulc as anterior,
      o.id_lulc as observed
    from
      reference_maps a
      inner join reference_maps o using (id_coord)
    where
      a.id_period = {id_period_anterior}
      and o.id_period = {id_period_post}
      and (
        not {changeable_only}
        or a.id_lulc in (
          select
            id_lulc_anterior
          from
            viable_trans
        )
      )
      -- an empty exclusion arrives as [NULL], which contains no class
      and not list_contains([{exclude_id_lulc*}]::integer[], a.id_lulc)
      and not list_contains([{exclude_id_lulc*}]::integer[], o.id_lulc)
  ),
  simulated as (
    -- each member's own map at id_period_post
    select
      m.ensemble,
      s.id_coord,
      s.id_lulc
    from
      members m
      inner join {lulc_data_read_expr} s on s.id_run = m.id_run
      and s.id_period = {id_period_post}
  ),
  coverage as (
    -- n_rows = 0: no map of its own; n_cells_covered < n_cells: a map with gaps
    select
      r.id_run,
      count(s.id_coord) as n_rows,
      count(c.id_coord) as n_cells_covered,
      (
        select
          count(*)
        from
          cells
      ) as n_cells
    from
      (
        select distinct
          id_run
        from
          members
      ) r
      left join {lulc_data_read_expr} s on s.id_run = r.id_run
      and s.id_period = {id_period_post}
      left join cells c on c.id_coord = s.id_coord
    group by
      r.id_run
    order by
      r.id_run
  ),
  forecast as (
    -- the share of an ensemble's runs that changed each scored cell, and whether it changed in
    -- the reference run
    select
      s.ensemble,
      c.id_coord,
      c.anterior,
      c.observed != c.anterior as is_changed,
      count(*) filter (
        where
          s.id_lulc != c.anterior
      ) / any_value(e.m) as p_change
    from
      simulated s
      inner join cells c using (id_coord)
      inner join ensembles e using (ensemble)
    group by
      s.ensemble,
      c.id_coord,
      c.anterior,
      c.observed
  ),
  ranks as (
    -- the rank of each cell's forecast among all scored cells and among those of its anterior
    -- class; tied forecasts share the mean of their ranks
    select
      ensemble,
      anterior,
      is_changed,
      rank() over (
        partition by
          ensemble
        order by
          p_change
      ) + (
        count(*) over (
          partition by
            ensemble,
            p_change
        ) - 1
      ) / 2 as rank_overall,
      rank() over (
        partition by
          ensemble,
          anterior
        order by
          p_change
      ) + (
        count(*) over (
          partition by
            ensemble,
            anterior,
            p_change
        ) - 1
      ) / 2 as rank_anterior
    from
      forecast
  ),
  rank_sums as (
    -- per ensemble, and per ensemble and anterior class, each with the ranks of its own cells
    select
      ensemble,
      anterior as id_lulc_anterior,
      grouping(anterior) = 1 as is_overall,
      count(*) as n_cells,
      count(*) filter (
        where
          is_changed
      ) as n_changed,
      case
        when grouping(anterior) = 1 then sum(rank_overall) filter (
          where
            is_changed
        )
        else sum(rank_anterior) filter (
          where
            is_changed
        )
      end as rank_sum
    from
      ranks
    group by
      grouping sets ((ensemble), (ensemble, anterior))
  ),
  scores as (
    -- undefined where no cell or every cell changed
    select
      r.ensemble,
      e.ensemble_position,
      e.m::integer as n_members,
      r.id_lulc_anterior,
      r.is_overall,
      r.n_cells::integer as n_cells,
      r.n_changed::integer as n_changed,
      (r.rank_sum - r.n_changed * (r.n_changed + 1) / 2) / nullif(
        r.n_changed * (r.n_cells - r.n_changed),
        0
      ) as auc
    from
      rank_sums r
      inner join ensembles e using (ensemble)
  ),
  overall as (
    select
      ensemble,
      n_members,
      n_cells,
      n_changed,
      auc
    from
      scores
    where
      is_overall
    order by
      ensemble_position
  ),
  per_anterior as (
    select
      ensemble,
      n_members,
      id_lulc_anterior,
      n_cells,
      n_changed,
      auc
    from
      scores
    where
      not is_overall
    order by
      ensemble_position,
      id_lulc_anterior
  )
select
  *
from
  {`result`}
