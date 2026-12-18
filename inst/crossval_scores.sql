/*
The cross-validation scores of the stored transition models, one row per model and measure.
A failed fit has an empty map, which the left join keeps as a row without a measure.

Interpolated by `ducklake_db$get_query()`, requiring
Filters:
- {all_runs}: true to read the models of every run, else those of {id_run*}
- {all_trans}: true to read the models of every transition, else those of {id_trans*}
Data sources:
- {trans_models_read_expr}: trans_models_t as stored
- {trans_meta_read_expr}: trans_meta_t
*/
select
  m.id_run,
  m.id_trans,
  t.id_lulc_anterior,
  t.id_lulc_posterior,
  m.learner_id,
  s.entry.key as measure,
  s.entry.value::double as score
from
  {trans_models_read_expr} m
  join {trans_meta_read_expr} t using (id_trans)
  left join lateral unnest(map_entries(m.crossval_score)) as s (entry) on true
where
  ({all_runs} or m.id_run in ({id_run*}))
  and ({all_trans} or m.id_trans in ({id_trans*}))
order by
  m.id_run,
  m.id_trans,
  m.learner_id,
  measure
