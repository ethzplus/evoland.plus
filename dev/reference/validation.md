# Validation of simulated land use change

Compare simulated land use against the observed one, both starting from
the same land use:

- [`lulc_crosstab_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_crosstab_v.md):
  cross-tabulation of land use between two periods, of one run or of
  two;

- [`figure_of_merit_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/figure_of_merit_v.md):
  Pontius' figure of merit and its components, cell by cell, with the
  value expected from random allocation for comparison;

- [`lulc_agreement_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/lulc_agreement_v.md):
  quantity and allocation disagreement, and Kappa Simulation;

- [`brier_score_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/brier_score_v.md):
  ensembles of simulated land use scored as probabilistic forecasts of
  the observed land use, with the Brier score, its fair variant for
  finite ensembles, and the skill against random allocation of the
  observed quantities;

- [`toc_auc_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/toc_auc_v.md):
  how well the same ensembles rank the cells by where change was
  observed;

- [`change_frequency_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/change_frequency_v.md):
  per cell, the share of an ensemble's runs that changed its land use;

- [`trans_similarity_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/trans_similarity_v.md):
  fuzzy similarity of differences per transition, which tolerates change
  placed near, rather than exactly on, the observed change.
