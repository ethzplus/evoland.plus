# Agreement of simulated and observed land use

Compares the simulated with the observed land use at `id_period_post`,
using the disagreement components of Pontius & Millones (2011) and Kappa
Simulation (van Vliet et al. 2011). The runs are read as in
[`figure_of_merit_v()`](https://ethzplus.github.io/evoland.plus/dev/reference/figure_of_merit_v.md),
so a simulated run that inherits the observed land use for
`id_period_post` scores as perfect.

The two **disagreements** split the share of cells whose simulated class
differs from the observed one. Quantity disagreement is the part caused
by simulating too much or too little of a class. Allocation disagreement
is the rest: cells of the right classes in the wrong places.

**Kappa Simulation** is Cohen's kappa adapted to land use change. Most
cells keep their class, so plain kappa is high for any simulation; Kappa
Simulation corrects for this by taking the initial land use into
account. It is 1 for a perfect simulation and around 0 for one that
places its transitions at random. It is the product of two components:
`ktransition` scores the simulated quantity of each transition, and
`ktransloc` scores their locations.

## Usage

``` r
lulc_agreement_v(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  id_run_simulated,
  exclude_id_lulc = integer(0)
)
```

## Arguments

- db:

  An
  [evoland_db](https://ethzplus.github.io/evoland.plus/dev/reference/evoland_db.md)
  instance

- id_period_anterior:

  Integer, period of the initial LULC data

- id_period_post:

  Integer, period of the observed and simulated LULC data

- id_run_reference:

  Integer, run holding the initial and observed LULC data

- id_run_simulated:

  Integer vector, runs holding the simulated LULC data

- exclude_id_lulc:

  Integer vector of classes; cells whose class in the reference run, at
  `id_period_anterior` or `id_period_post`, is one of them are ignored.
  Default none.

## Value

A
[`data.table::data.table()`](https://rdrr.io/pkg/data.table/man/data.table.html)
with one row per simulated run:

- `id_run`

- `quantity_disagreement`, `allocation_disagreement`: shares of the
  cells, between 0 and 1.

- `ksim`: Kappa Simulation, `ktransition * ktransloc`.

- `ktransition`: 1 if every transition is simulated in its observed
  quantity.

- `ktransloc`: 1 if the simulated transitions are placed as well as
  their quantities allow.

If neither the observed nor the simulated land use changed, all three
kappa values are `NA`. If only one of them changed, `ktransloc` is `NA`
and the other two are 0. Cells without land use in any of the three LULC
datasets are ignored.

## References

Pontius, R. G., & Millones, M. (2011). Death to Kappa: birth of quantity
disagreement and allocation disagreement for accuracy assessment.
International Journal of Remote Sensing, 32(15), 4407-4429.
https://doi.org/10.1080/01431161.2011.552923

van Vliet, J., Bregt, A. K., & Hagen-Zanker, A. (2011). Revisiting Kappa
to account for change in the accuracy assessment of land-use change
models. Ecological Modelling, 222(8), 1367-1375.
https://doi.org/10.1016/j.ecolmodel.2011.01.017
