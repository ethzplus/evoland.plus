/*
The lineage of every run: each run as id_run_origin, paired with itself and its ancestors as
id_run, at their inheritance_distance. Created as the view runs_lineage_v when a database is
opened.
*/
with recursive
  lineage as (
    select
      id_run as id_run_origin,
      id_run,
      parent_id_run,
      0 as inheritance_distance
    from
      dl_db.runs_t
    union all
    select
      l.id_run_origin,
      r.id_run,
      r.parent_id_run,
      l.inheritance_distance + 1 as inheritance_distance
    from
      dl_db.runs_t r
      inner join lineage l on r.id_run = l.parent_id_run
  )
select
  id_run_origin,
  id_run,
  inheritance_distance
from
  lineage
