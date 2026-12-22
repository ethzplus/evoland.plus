#' Validation of simulated land use change
#'
#' @description
#' Compare simulated land use against the observed one, both starting from the same land use:
#'
#' - [lulc_crosstab_v()]: cross-tabulation of land use between two periods, of one run or of
#'   two;
#' - [figure_of_merit_v()]: Pontius' figure of merit and its components, cell by cell, with the
#'   value expected from random allocation for comparison;
#' - [lulc_agreement_v()]: quantity and allocation disagreement, and Kappa Simulation;
#' - [brier_score_v()]: ensembles of simulated land use scored as probabilistic forecasts of
#'   the observed land use, with the Brier score, its fair variant for finite ensembles, and
#'   the skill against random allocation of the observed quantities;
#' - [toc_auc_v()]: how well the same ensembles rank the cells by where change was observed;
#' - [change_frequency_v()]: per cell, the share of an ensemble's runs that changed its land
#'   use;
#' - [trans_similarity_v()]: fuzzy similarity of differences per transition, which tolerates
#'   change placed near, rather than exactly on, the observed change.
#'
#' @name validation
NULL

#' Where land use changed between two rasters
#'
#' @param initial,final SpatRasters of land use on the same grid
#' @param from_class,to_class Integer, optional: only count this transition. Give both or
#'   neither.
#'
#' @return Logical SpatRaster: `TRUE` where the land use changed (from `from_class` to
#'   `to_class`, if given), `FALSE` where it did not, `NA` where either raster is `NA`.
#' @keywords internal
changed_cells <- function(initial, final, from_class = NULL, to_class = NULL) {
  stopifnot(
    "Both from_class and to_class must be specified, or both must be NULL" = {
      is.null(from_class) == is.null(to_class)
    }
  )
  if (is.null(from_class)) {
    return(initial != final)
  }
  initial == from_class & final == to_class
}

#' Cross-tabulation of land use between two periods
#'
#' @description
#' Counts the cells by their land use class in one period and in another: the transition
#' matrix, in long form. Each period is read from its own run, through that run's lineage, so
#' the same call gives observed change (both periods from one run), simulated change (a
#' simulated run from its initial period), or agreement between observed and simulated land
#' use of the same period (two runs, one period).
#'
#' @param db An [evoland_db] instance
#' @param id_period_anterior,id_period_post Integer, the two periods to compare
#' @param id_run_anterior Integer, run to read `id_period_anterior` from; defaults to the root
#'   run, 0
#' @param id_run_post Integer, run to read `id_period_post` from; defaults to `id_run_anterior`
#'
#' @return A [data.table::data.table()] with `id_lulc_anterior`, `id_lulc_posterior` and
#'   `n_cells`, one row per pair of classes that occurs. Cells missing from either period are
#'   ignored. Use [data.table::dcast()] for the matrix form.
#'
#' @export
lulc_crosstab_v <- function(
  db,
  id_period_anterior,
  id_period_post,
  id_run_anterior = 0L,
  id_run_post = id_run_anterior
) {
  stopifnot(
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_period_post must be a single integer" = is_scalar_integerish(id_period_post),
    "id_run_anterior must be a single integer" = is_scalar_integerish(
      id_run_anterior
    ),
    "id_run_post must be a single integer" = is_scalar_integerish(id_run_post)
  )

  assert_lulc_exists(db, id_run_anterior, id_period_anterior)
  assert_lulc_exists(db, id_run_post, id_period_post)
  db$get_query(
    read_sql("lulc_crosstab.sql"),
    runs_read_expr = db$get_read_expr("runs_t"),
    lulc_data_read_expr = db$get_read_expr("lulc_data_t")
  )
}

#' Figure of merit of simulated land use change
#'
#' @description
#' Compares simulated against observed change with Pontius' figure of merit (Pontius et al.
#' 2008). The initial and observed land use is read from a reference run, the simulated land
#' use from one or more other runs, each through its own run lineage. A simulated run without
#' LULC data of its own for `id_period_post` inherits its parent's. If that is the observed land
#' use, the run scores as perfect. A run whose lineage has no LULC data for a period is an error.
#'
#' Every cell that changed in either the observed or a simulated run is one of:
#'
#' - **hit**: observed change, simulated as change to the observed class;
#' - **wrong hit**: observed change, simulated as change to another class;
#' - **miss**: observed change, simulated as persistence;
#' - **false alarm**: observed persistence, simulated as change.
#'
#' The figure of merit is `hits / (misses + hits + wrong hits + false alarms)`, the share of the
#' union of observed and simulated change that the simulation got right. Cells that persisted in
#' both do not enter it, so, unlike overall agreement, it is not inflated by a mostly
#' unchanging landscape. Its value scales with how much change there is to get right, so compare
#' it against `figure_of_merit_null`, the value expected when the simulated quantity of each
#' transition is placed at random among the cells of its initial class.
#'
#' Cells whose change is not the model's to get right, such as a class whose transitions are
#' imposed deterministically, can be left out with `exclude_id_lulc`. Which cells are left out
#' is decided on the reference run alone: a cell is ignored, in every simulated run, if its class
#' in the reference run's initial or observed land use is one of them. Its simulated class does not
#' matter.
#'
#' For an ensemble of runs, the expected counts are the means of the per-run counts; recompute
#' the ratios from those means rather than averaging the per-run ratios.
#'
#' @param db An [evoland_db] instance
#' @param id_period_anterior Integer, period of the initial LULC data
#' @param id_period_post Integer, period of the observed and simulated LULC data
#' @param id_run_reference Integer, run holding the initial and observed LULC data
#' @param id_run_simulated Integer vector, runs holding the simulated LULC data
#' @param by_transition Logical; if `TRUE`, report per transition instead of overall.
#' @param exclude_id_lulc Integer vector of classes; cells whose class in the reference run, at
#'   `id_period_anterior` or `id_period_post`, is one of them are ignored. Default none.
#'
#' @return A [data.table::data.table()] with one row per simulated `id_run` (and transition).
#'   Overall (`by_transition = FALSE`): `hits`, `wrong_hits`, `misses`, `false_alarms`,
#'   `figure_of_merit`, `producers_accuracy` (`hits` over observed change), `users_accuracy`
#'   (`hits` over simulated change) and `figure_of_merit_null`. Per transition:
#'   `id_lulc_anterior`, `id_lulc_posterior`, the `observed` and `simulated` cell counts,
#'   `hits`, `figure_of_merit` (`hits` over the union of observed and simulated change) and
#'   `figure_of_merit_null`. Cells missing from any of the three are ignored. The ratios are
#'   `NA` where they are undefined, for example where no change was observed or simulated.
#'
#' @references
#' Pontius, R. G., Boersma, W., Castella, J.-C., et al. (2008). Comparing the input, output, and
#' validation maps for several models of land change. The Annals of Regional Science, 42(1),
#' 11-37. https://doi.org/10.1007/s00168-007-0138-2
#'
#' @export
figure_of_merit_v <- function(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  id_run_simulated,
  by_transition = FALSE,
  exclude_id_lulc = integer(0)
) {
  stopifnot(
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_period_post must be a single integer" = is_scalar_integerish(id_period_post),
    "id_run_reference must be a single integer" = is_scalar_integerish(id_run_reference),
    "id_run_simulated must be a non-empty vector of integers" = {
      length(id_run_simulated) >= 1L && is_integerish(id_run_simulated)
    },
    "by_transition must be TRUE or FALSE" = is_scalar_logical(by_transition),
    "exclude_id_lulc must be a vector of integers" = is_integerish(exclude_id_lulc)
  )

  id_run_simulated <- unique(as.integer(id_run_simulated))
  assert_lulc_exists(db, id_run_reference, c(id_period_anterior, id_period_post))
  assert_lulc_exists(db, id_run_simulated, id_period_post)
  db$get_query(
    read_sql("figure_of_merit.sql"),
    runs_read_expr = db$get_read_expr("runs_t"),
    lulc_data_read_expr = db$get_read_expr("lulc_data_t"),
    result = if (by_transition) "per_transition" else "overall"
  )
}

#' Agreement of simulated and observed land use
#'
#' @description
#' Compares the simulated with the observed land use at `id_period_post`, using the
#' disagreement components of Pontius & Millones (2011) and Kappa Simulation (van Vliet et al.
#' 2011).
#' The runs are read as in [figure_of_merit_v()], so a simulated run that inherits the observed
#' land use for `id_period_post` scores as perfect.
#'
#' The two **disagreements** split the share of cells whose simulated class differs from the
#' observed one.
#' Quantity disagreement is the part caused by simulating too much or too little of a class.
#' Allocation disagreement is the rest: cells of the right classes in the wrong places.
#'
#' **Kappa Simulation** is Cohen's kappa adapted to land use change.
#' Most cells keep their class, so plain kappa is high for any simulation; Kappa Simulation
#' corrects for this by taking the initial land use into account.
#' It is 1 for a perfect simulation and around 0 for one that places its transitions at random.
#' It is the product of two components: `ktransition` scores the simulated quantity of each
#' transition, and `ktransloc` scores their locations.
#'
#' @inheritParams figure_of_merit_v
#'
#' @return A [data.table::data.table()] with one row per simulated run:
#' - `id_run`
#' - `quantity_disagreement`, `allocation_disagreement`: shares of the cells, between 0 and 1.
#' - `ksim`: Kappa Simulation, `ktransition * ktransloc`.
#' - `ktransition`: 1 if every transition is simulated in its observed quantity.
#' - `ktransloc`: 1 if the simulated transitions are placed as well as their quantities allow.
#'
#' If neither the observed nor the simulated land use changed, all three kappa values are `NA`.
#' If only one of them changed, `ktransloc` is `NA` and the other two are 0.
#' Cells without land use in any of the three LULC datasets are ignored.
#'
#' @references
#' Pontius, R. G., & Millones, M. (2011). Death to Kappa: birth of quantity disagreement and
#' allocation disagreement for accuracy assessment. International Journal of Remote Sensing,
#' 32(15), 4407-4429. https://doi.org/10.1080/01431161.2011.552923
#'
#' van Vliet, J., Bregt, A. K., & Hagen-Zanker, A. (2011). Revisiting Kappa to account for change
#' in the accuracy assessment of land-use change models. Ecological Modelling, 222(8),
#' 1367-1375. https://doi.org/10.1016/j.ecolmodel.2011.01.017
#'
#' @export
lulc_agreement_v <- function(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  id_run_simulated,
  exclude_id_lulc = integer(0)
) {
  stopifnot(
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_period_post must be a single integer" = is_scalar_integerish(id_period_post),
    "id_run_reference must be a single integer" = is_scalar_integerish(id_run_reference),
    "id_run_simulated must be a non-empty vector of integers" = {
      length(id_run_simulated) >= 1L && is_integerish(id_run_simulated)
    },
    "exclude_id_lulc must be a vector of integers" = is_integerish(exclude_id_lulc)
  )

  id_run_simulated <- unique(as.integer(id_run_simulated))
  assert_lulc_exists(db, id_run_reference, c(id_period_anterior, id_period_post))
  assert_lulc_exists(db, id_run_simulated, id_period_post)
  db$get_query(
    read_sql("lulc_agreement.sql"),
    runs_read_expr = db$get_read_expr("runs_t"),
    lulc_data_read_expr = db$get_read_expr("lulc_data_t")
  )
}

#' Brier score of ensembles of simulated land use
#'
#' @description
#' Scores ensembles of simulated land use as probabilistic forecasts of the observed land use.
#' The figure of merit ([figure_of_merit_v()]) scores one run at a time and rewards allocators
#' that concentrate change on the most probable cells; an ensemble of realizations of a stochastic
#' allocator is better judged by how well the share of its realizations that put a cell in a
#' class forecasts where change happens.
#'
#' For each ensemble of `m` runs and each scored cell, the forecast probability of class `k` is
#' the share of the runs that put the cell in `k`. The multi-category **Brier score** (Brier
#' 1950) is the squared distance between that forecast and the observed class as a one-hot
#' vector, summed over the classes and averaged over the cells. It ranges from 0 to 2; a single
#' run scores 0 on a correct cell and 2 on any miss, false alarm or wrong hit.
#'
#' With few members, the forecast probabilities are coarse, which costs an ensemble for its
#' size rather than its skill. The **fair Brier score** (Ferro 2014) subtracts that expected
#' penalty, `sum_k p_k (1 - p_k) / (m - 1)` per cell, and estimates the score of the ensemble
#' with infinitely many members. It equals the Brier score for `m = 1`, and assumes
#' exchangeable members: realizations of one allocator from one set of potentials, not a mix of
#' learners or parameters.
#'
#' The **skill scores** compare against a reference forecast, `1 - brier / brier_reference`:
#' 0 for no better than the reference, 1 for perfect, negative for worse. The reference is the
#' uniform forecast (Murphy 1988): each cell of an anterior class forecasts the observed shares
#' of that class's transitions, the cell-wise expectation of placing the observed quantity of
#' each transition at random within its class.
#'
#' Every run of an ensemble must hold LULC data of its own for `id_period_post`, covering every
#' scored cell; a run that does not is an error. The members are read from their own rows of
#' [lulc_data_t] and not through their lineage, through which a run that was never allocated
#' would read the observed land use and score as perfect. The reference run's land use is read
#' through its lineage.
#'
#' @param db An [evoland_db] instance
#' @param id_period_anterior Integer, period of the initial LULC data
#' @param id_period_post Integer, period of the observed and simulated LULC data
#' @param id_run_reference Integer, run holding the initial and observed LULC data
#' @param ensembles Named list of integer vectors, the runs of each ensemble, each listed once;
#'   or an integer vector for a single ensemble. Unnamed ensembles are named by their position.
#' @param by_anterior Logical; if `TRUE`, report per anterior class instead of overall.
#' @param changeable_only Logical; if `TRUE` (default), score only the cells whose anterior
#'   class has a transition that is viable in the reference run, see [trans_viability_t]. The
#'   cells of other classes cannot change, and every forecast, the reference included, gets
#'   them right. The reference run's viability applies to every ensemble, so that all of them
#'   are scored on the same cells, even where members allow or disallow other transitions.
#' @param exclude_id_lulc Integer vector of classes; cells whose class in the reference run,
#'   at `id_period_anterior` or `id_period_post`, is one of them are ignored. Default none.
#'
#' @return A [data.table::data.table()] with one row per ensemble (and anterior class):
#'   `ensemble`, `n_members`, (`id_lulc_anterior`), `n_cells`, `brier`, `brier_fair`,
#'   `brier_reference`, `skill` and `skill_fair`. The skill scores are `NA` where
#'   `brier_reference` is 0: in an anterior class that did not change at all, the reference
#'   forecast is perfect and no forecast can improve on it.
#'
#' @references
#' Brier, G. W. (1950). Verification of forecasts expressed in terms of probability. Monthly
#' Weather Review, 78(1), 1-3. https://doi.org/10.1175/1520-0493(1950)078<0001:VOFEIT>2.0.CO;2
#'
#' Ferro, C. A. T. (2014). Fair scores for ensemble forecasts. Quarterly Journal of the Royal
#' Meteorological Society, 140(683), 1917-1923. https://doi.org/10.1002/qj.2270
#'
#' Murphy, A. H. (1988). Skill scores based on the mean square error and their relationships to
#' the correlation coefficient. Monthly Weather Review, 116(12), 2417-2424.
#' https://doi.org/10.1175/1520-0493(1988)116<2417:SSBOTM>2.0.CO;2
#'
#' @export
brier_score_v <- function(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  ensembles,
  by_anterior = FALSE,
  changeable_only = TRUE,
  exclude_id_lulc = integer(0)
) {
  stopifnot(
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_period_post must be a single integer" = is_scalar_integerish(id_period_post),
    "id_run_reference must be a single integer" = is_scalar_integerish(id_run_reference),
    "by_anterior must be TRUE or FALSE" = is_scalar_logical(by_anterior),
    "changeable_only must be TRUE or FALSE" = is_scalar_logical(changeable_only),
    "exclude_id_lulc must be a vector of integers" = is_integerish(exclude_id_lulc)
  )
  members <- ensemble_members(ensembles)
  assert_runs_exist(db, members[["id_run"]])
  assert_lulc_exists(db, id_run_reference, c(id_period_anterior, id_period_post))

  query <- function(result) {
    db$get_query(
      read_sql("brier_score.sql"),
      ensemble = members[["ensemble"]],
      ensemble_position = members[["ensemble_position"]],
      id_run = members[["id_run"]],
      runs_read_expr = db$get_read_expr("runs_t"),
      trans_meta_read_expr = db$get_read_expr("trans_meta_t"),
      trans_viability_read_expr = trans_viability_read_expr(db),
      lulc_data_read_expr = db$get_read_expr("lulc_data_t"),
      result = result
    )
  }

  assert_members_cover(query("coverage"), id_period_post)
  query(if (by_anterior) "per_anterior" else "overall")
}

#' AUC of the Total Operating Characteristic of ensembles of simulated land use
#'
#' @description
#' Scores how well an ensemble of simulated land use ranks the cells by where change was
#' observed.
#' A cell's forecast of change is the share of the ensemble's runs that changed it, as
#' reported by [change_frequency_v()].
#'
#' The AUC is the probability that a cell that changed has a higher forecast than one that did
#' not.
#' It is 1 if every changed cell ranks above every unchanged one, and 0.5 for a random
#' ranking.
#' It is the area under the Total Operating Characteristic (Pontius and Si 2014), normalized
#' to the range 0 to 1, and equals the area under the ROC curve (Hanley and McNeil 1982).
#'
#' The AUC only looks at the order of the forecasts, and hence at where an ensemble places
#' change, not at how much it places.
#' An ensemble that simulates too much or too little change is not penalized for it;
#' [brier_score_v()] scores both location and quantity.
#'
#' The cells scored and the requirements on the ensemble's runs are those of
#' [brier_score_v()].
#'
#' @inheritParams brier_score_v
#'
#' @return A [data.table::data.table()] with one row per ensemble, or per ensemble and anterior
#'   class if `by_anterior` is `TRUE`:
#' - `ensemble`, `n_members`
#' - `id_lulc_anterior`: only if `by_anterior` is `TRUE`.
#' - `n_cells`: number of cells scored.
#' - `n_changed`: number of scored cells that changed in the reference run.
#' - `auc`: `NA` if none or all of the scored cells changed.
#'
#' @references
#' Hanley, J. A., & McNeil, B. J. (1982). The meaning and use of the area under a receiver
#' operating characteristic (ROC) curve. Radiology, 143(1), 29-36.
#' https://doi.org/10.1148/radiology.143.1.7063747
#'
#' Pontius, R. G., & Si, K. (2014). The total operating characteristic to measure diagnostic
#' ability for multiple thresholds. International Journal of Geographical Information Science,
#' 28(3), 570-583. https://doi.org/10.1080/13658816.2013.862623
#'
#' @export
toc_auc_v <- function(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  ensembles,
  by_anterior = FALSE,
  changeable_only = TRUE,
  exclude_id_lulc = integer(0)
) {
  stopifnot(
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_period_post must be a single integer" = is_scalar_integerish(id_period_post),
    "id_run_reference must be a single integer" = is_scalar_integerish(id_run_reference),
    "by_anterior must be TRUE or FALSE" = is_scalar_logical(by_anterior),
    "changeable_only must be TRUE or FALSE" = is_scalar_logical(changeable_only),
    "exclude_id_lulc must be a vector of integers" = is_integerish(exclude_id_lulc)
  )
  members <- ensemble_members(ensembles)
  assert_runs_exist(db, members[["id_run"]])
  assert_lulc_exists(db, id_run_reference, c(id_period_anterior, id_period_post))

  query <- function(result) {
    db$get_query(
      read_sql("toc_auc.sql"),
      ensemble = members[["ensemble"]],
      ensemble_position = members[["ensemble_position"]],
      id_run = members[["id_run"]],
      runs_read_expr = db$get_read_expr("runs_t"),
      trans_meta_read_expr = db$get_read_expr("trans_meta_t"),
      trans_viability_read_expr = trans_viability_read_expr(db),
      lulc_data_read_expr = db$get_read_expr("lulc_data_t"),
      result = result
    )
  }

  assert_members_cover(query("coverage"), id_period_post)
  query(if (by_anterior) "per_anterior" else "overall")
}

#' Change frequency of ensembles of simulated land use
#'
#' @description
#' Summarizes where an ensemble of simulated land use changes. Either shows the
#' share of its runs that put each cell in a class other than its anterior class
#' in the reference run. If `id_lulc_posterior` is not `NULL`, returns the share
#' of runs that put the cell in that class. The reference run's land use is read
#' through its lineage, the members' only from their own rows of [lulc_data_t],
#' as in [brier_score_v()].
#'
#' @inheritParams brier_score_v
#' @param id_period_post Integer vector, periods of the simulated LULC data
#' @param id_lulc_posterior Integer, optional: count the runs that put a cell in this class,
#'   instead of those that changed it.
#'
#' @return A [ducklake_db_t] table, so that [terra::rast()][terra_methods] can lay it out, with
#'   one row per `ensemble`, `id_period_post`, `id_coord`. `n_members` holds the runs of the
#'   ensemble that hold LULC data of their own for the cell. `share` holds the share of
#'   those runs that changed the cell, or put it in `id_lulc_posterior`; a share
#'   of 0 means that no run did. A cell has no row where the share cannot be
#'   computed: it is missing from the reference run's anterior land use, or no
#'   member holds it.
#'
#' @export
change_frequency_v <- function(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  ensembles,
  id_lulc_posterior = NULL
) {
  stopifnot(
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_period_post must be a non-empty vector of integers" = {
      length(id_period_post) >= 1L && is_integerish(id_period_post)
    },
    "id_run_reference must be a single integer" = is_scalar_integerish(id_run_reference),
    "id_lulc_posterior must be a single integer or NULL" = {
      is.null(id_lulc_posterior) || is_scalar_integerish(id_lulc_posterior)
    }
  )
  members <- ensemble_members(ensembles)
  assert_runs_exist(db, c(id_run_reference, members[["id_run"]]))

  db$get_query(
    read_sql("change_frequency.sql"),
    # glue_sql() drops a statement with a NULL value, but writes NA as NULL
    id_lulc_posterior = id_lulc_posterior %||% NA_integer_,
    ensemble = members[["ensemble"]],
    id_run = members[["id_run"]],
    runs_read_expr = db$get_read_expr("runs_t"),
    lulc_data_read_expr = db$get_read_expr("lulc_data_t")
  ) |>
    as_ducklake_db_t(key_cols = c("ensemble", "id_period_post", "id_coord"))
}

#' Members of ensembles of runs
#'
#' @param ensembles Named list of integer vectors, or an integer vector for a single ensemble,
#'   see [brier_score_v()]
#'
#' @return A data.table with one row per member run: `ensemble` (the name, or the position of
#'   an unnamed ensemble), `ensemble_position` and `id_run`
#' @keywords internal
ensemble_members <- function(ensembles) {
  if (!is.list(ensembles)) {
    ensembles <- list(ensembles)
  }
  if (is.null(names(ensembles))) {
    names(ensembles) <- character(length(ensembles))
  }
  unnamed <- which(names(ensembles) == "")
  names(ensembles)[unnamed] <- unnamed
  stopifnot(
    "ensembles must be non-empty vectors of integers" = {
      length(ensembles) >= 1L &&
        all(vapply(ensembles, function(x) length(x) >= 1L && is_integerish(x), logical(1)))
    },
    "ensembles must have unique names" = !anyDuplicated(names(ensembles)),
    "an ensemble must not list a run twice" = !any(vapply(ensembles, anyDuplicated, integer(1)))
  )
  data.table::data.table(
    ensemble = rep(names(ensembles), lengths(ensembles)),
    ensemble_position = rep(seq_along(ensembles), lengths(ensembles)),
    id_run = unlist(ensembles, use.names = FALSE)
  )
}

#' Check that runs have land use for the given periods
#'
#' Errors if a run is not in [runs_t], or if its lineage holds no LULC data for a period, which a
#' query would silently leave out.
#'
#' @param db An [evoland_db] instance
#' @param id_run Integer vector of runs, each read through its lineage
#' @param id_period Integer vector, the periods that every run needs
#'
#' @return `NULL`, invisibly
#' @keywords internal
assert_lulc_exists <- function(db, id_run, id_period) {
  runs <- assert_runs_exist(db, id_run)
  lineages <- lapply(id_run, get_lineage, runs_t = runs)
  lulc_periods <- db$get_query(
    "select distinct id_run, id_period
    from {db$get_read_expr('lulc_data_t')}
    where id_run in ({unique(unlist(lineages))*}) and id_period in ({id_period*})"
  )
  for (period in id_period) {
    holders <- lulc_periods[["id_run"]][lulc_periods[["id_period"]] == period]
    without_lulc <- id_run[!vapply(lineages, \(lineage) any(lineage %in% holders), logical(1))]
    if (length(without_lulc) > 0L) {
      stop(
        glue::glue("runs {toString(without_lulc)} have no LULC data for period {period}"),
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

#' Check that every member run covers every scored cell
#'
#' Errors if a run has no LULC data of its own for `id_period_post`, or misses scored cells.
#'
#' @param coverage The "coverage" result of `brier_score.sql` or `toc_auc.sql`
#' @param id_period_post Integer, the period of the simulated LULC data
#'
#' @return `coverage`, invisibly
#' @keywords internal
assert_members_cover <- function(coverage, id_period_post) {
  without_lulc <- coverage[n_rows == 0L, id_run]
  if (length(without_lulc) > 0L) {
    stop(
      glue::glue(
        "runs {toString(without_lulc)} have no LULC data of their own for period ",
        "{id_period_post}"
      ),
      call. = FALSE
    )
  }
  with_gaps <- coverage[n_cells_covered < n_cells, id_run]
  if (length(with_gaps) > 0L) {
    stop(
      glue::glue(
        "the LULC data of runs {toString(with_gaps)} for period {id_period_post} does not ",
        "cover all {coverage[['n_cells']][1L]} scored cells"
      ),
      call. = FALSE
    )
  }
  invisible(coverage)
}

#' Fuzzy similarity of simulated and observed transitions
#'
#' @description
#' Implements the "similarity of differences" approach from Dinamica EGO (Soares-Filho et al.
#' 2009), after the fuzzy set comparison of Hagen (2003): for each transition, how closely the
#' cells a simulated run changed match the cells observed to change, tolerating change placed
#' near, rather than exactly on, the observed change.
#'
#' @details
#' The land use of every run is read through its lineage. A simulated run without LULC data of
#' its own for `id_period_post` inherits its parent's. If that is the observed land use, the run
#' scores as perfect.
#'
#' Land use is laid out on the grid of [coords_t], and each period reduced to the cells where
#' the transition happened. For each cell that changed in one period, its membership in the
#' other's change is the distance decay to the nearest cell that changed there, within the
#' window: 1 for a change in the same cell, `exp(-d / decay_divisor)` for one `d` cells away (or
#' 1 anywhere in the window without decay), 0 if there is none. The directional similarity is
#' the mean of these memberships over the changed cells of the first only; cells that changed
#' in neither do not enter it. The overall similarity is the minimum of the two directions, so
#' a simulation cannot score well by placing much more (or much less) change than was
#' observed.
#'
#' @param db An [evoland_db] instance
#' @param id_period_anterior Integer, the period the change starts from
#' @param id_period_post Integer, the period of the observed and simulated land use
#' @param id_run_reference Integer, run holding the observed land use of both periods; its
#'   viable transitions are compared
#' @param id_run_simulated Integer vector, runs holding the simulated land use of
#'   `id_period_post`
#' @param window_size Integer, size of the moving window in cells (must be odd). Default 11.
#'   It must not exceed twice the number of rows or columns of the grid.
#' @param use_exp_decay Logical, use exponential decay? Default TRUE.
#' @param decay_divisor Numeric, attenuation factor. Default 2.
#'
#' @return A [data.table::data.table()] with one row per simulated `id_run` and viable
#'   transition: `id_trans`, `id_lulc_anterior`, `id_lulc_posterior`, `n_observed` and
#'   `n_simulated` (the cells that changed), `similarity` (the minimum of the two directions;
#'   `NA` if the transition happened in neither), `similarity_observed_to_simulated` and
#'   `similarity_simulated_to_observed` (the mean membership of the changed cells of one in the
#'   change of the other).
#'
#' @references
#' Hagen, A. (2003). Fuzzy set approach to assessing similarity of categorical maps.
#' International Journal of Geographical Information Science, 17(3), 235-249.
#' https://doi.org/10.1080/13658810210157822
#'
#' Soares-Filho, B. S., Rodrigues, H. O., & Costa, W. L. (2009). Modeling Environmental
#' Dynamics with Dinamica EGO. Centro de Sensoriamento Remoto, UFMG.
#'
#' @export
trans_similarity_v <- function(
  db,
  id_period_anterior,
  id_period_post,
  id_run_reference,
  id_run_simulated,
  window_size = 11L,
  use_exp_decay = TRUE,
  decay_divisor = 2.0
) {
  stopifnot(
    "id_period_anterior must be a single integer" = is_scalar_integerish(id_period_anterior),
    "id_period_post must be a single integer" = is_scalar_integerish(id_period_post),
    "id_run_reference must be a single integer" = is_scalar_integerish(id_run_reference),
    "id_run_simulated must be a non-empty vector of integers" = {
      length(id_run_simulated) >= 1L && is_integerish(id_run_simulated)
    },
    "window_size must be a single integer" = is_scalar_integerish(window_size),
    "use_exp_decay must be TRUE or FALSE" = is_scalar_logical(use_exp_decay),
    "decay_divisor must be a single number" = is_scalar_numeric(decay_divisor)
  )

  id_run_simulated <- unique(as.integer(id_run_simulated))
  assert_lulc_exists(db, id_run_reference, c(id_period_anterior, id_period_post))
  assert_lulc_exists(db, id_run_simulated, id_period_post)
  coords <- db$coords_minimal
  lulc_rast <- function(id_run, id_period) {
    db$fetch(
      "lulc_data_t",
      where = db$interpolate_sql("id_period = {id_period}"),
      id_run = id_run
    ) |>
      as_lulc_data_t() |>
      terra::rast(coords = coords)
  }
  initial <- lulc_rast(id_run_reference, id_period_anterior)
  observed <- lulc_rast(id_run_reference, id_period_post)
  trans <- trans_meta_v(db, id_run = id_run_reference)[
    is_viable == TRUE,
    .(id_trans, id_lulc_anterior, id_lulc_posterior)
  ]

  lapply(id_run_simulated, function(run) {
    simulated <- lulc_rast(run, id_period_post)
    lapply(seq_len(nrow(trans)), function(i) {
      data.table::data.table(
        id_run = run,
        trans[i],
        trans_similarity(
          initial,
          observed,
          simulated,
          trans[["id_lulc_anterior"]][i],
          trans[["id_lulc_posterior"]][i],
          window_size,
          use_exp_decay,
          decay_divisor
        ) |>
          data.table::as.data.table()
      )
    }) |>
      data.table::rbindlist()
  }) |>
    data.table::rbindlist()
}

#' Fuzzy similarity of one transition, on rasters
#'
#' @param initial,observed,simulated SpatRasters of land use on the same grid: the initial,
#'   observed and simulated states
#' @param from_class,to_class Integer, the classes before and after the transition
#' @inheritParams trans_similarity_v
#'
#' @return A list with `n_observed`, `n_simulated`, `similarity`,
#'   `similarity_observed_to_simulated` and `similarity_simulated_to_observed`, see
#'   [trans_similarity_v()].
#' @keywords internal
trans_similarity <- function(
  initial,
  observed,
  simulated,
  from_class,
  to_class,
  window_size = 11L,
  use_exp_decay = TRUE,
  decay_divisor = 2.0
) {
  stopifnot(
    "window_size must be odd" = (window_size %% 2L) == 1L,
    "window_size must be positive" = window_size > 0L,
    "decay_divisor must be positive" = decay_divisor > 0
  )

  obs_change <- changed_cells(initial, observed, from_class, to_class)
  sim_change <- changed_cells(initial, simulated, from_class, to_class)

  n_obs <- terra::global(obs_change, "sum", na.rm = TRUE)[1, 1]
  n_sim <- terra::global(sim_change, "sum", na.rm = TRUE)[1, 1]

  if (n_obs == 0 && n_sim == 0) {
    return(list(
      n_observed = 0,
      n_simulated = 0,
      similarity = NA_real_,
      similarity_observed_to_simulated = NA_real_,
      similarity_simulated_to_observed = NA_real_
    ))
  }

  weights <- .build_weight_matrix(window_size, use_exp_decay, decay_divisor)
  obs_membership <- .change_membership(obs_change, weights)
  sim_membership <- .change_membership(sim_change, weights)

  # the membership of each changed cell in the other's change
  mean_over_changes <- function(membership, change, n_changed) {
    if (n_changed == 0) {
      return(NA_real_)
    }
    terra::mask(membership, change, maskvalues = c(NA, FALSE)) |>
      terra::global("mean", na.rm = TRUE) |>
      _[1, 1]
  }
  similarity_observed_to_simulated <- mean_over_changes(sim_membership, obs_change, n_obs)
  similarity_simulated_to_observed <- mean_over_changes(obs_membership, sim_change, n_sim)

  list(
    n_observed = n_obs,
    n_simulated = n_sim,
    similarity = min(
      similarity_observed_to_simulated,
      similarity_simulated_to_observed,
      na.rm = TRUE
    ),
    similarity_observed_to_simulated = similarity_observed_to_simulated,
    similarity_simulated_to_observed = similarity_simulated_to_observed
  )
}

#' Distance-decayed membership in a change
#'
#' @param change Logical SpatRaster, `TRUE` where the change happened, see [changed_cells()]
#' @param weight_matrix Matrix of distance weights, see [.build_weight_matrix()]
#'
#' @return SpatRaster with, for every cell, the weight of the nearest change within the window
#'   (0 if there is none)
#' @keywords internal
.change_membership <- function(change, weight_matrix) {
  changed <- terra::ifel(change, 1, 0)
  changed <- terra::classify(changed, cbind(NA, 0))
  terra::focal(changed, w = weight_matrix, fun = "max", na.rm = TRUE, fillvalue = 0)
}

#' Build distance weight matrix for the fuzzy similarity window
#'
#' @param window_size Integer, size of window (must be odd)
#' @param use_exp_decay Logical, use exponential decay?
#' @param decay_divisor Numeric, attenuation factor
#'
#' @return Matrix of weights: `exp(-d / decay_divisor)` for Euclidean distance `d` from the
#'   center cell, or 1 throughout without decay
#' @keywords internal
.build_weight_matrix <- function(window_size, use_exp_decay, decay_divisor) {
  offsets <- seq_len(window_size) - (window_size + 1) / 2
  distance <- sqrt(outer(offsets^2, offsets^2, "+"))
  if (use_exp_decay) exp(-distance / decay_divisor) else distance * 0 + 1
}
