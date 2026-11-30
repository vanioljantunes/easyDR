#' Dose-response meta-analysis in one call
#'
#' @description
#' Pools a dose-response relationship across studies. Give it one long table,
#' one row per exposure category per study, say which summary measure the
#' studies report, and name the shape you want fitted. It returns the pooled
#' dose-response, its heterogeneity, the prediction interval, the predicted
#' effects, a viability check on the studies, and a name for the curve.
#'
#' The arguments are the ones a `meta` user already knows: `sm`, `studlab`,
#' `event.e`, `n.e`, `TE`, `lower`, `upper`, `method.tau`, `level`,
#' `common` and `random`. You write `sm = "RR"` where another package would
#' ask for `logrr ~ dose`, and easyDR derives the contrasts, the standard
#' errors and the within-study covariances from your table.
#'
#' @section Which measure, and so which columns:
#' `sm` decides what kind of outcome this is and therefore which columns are
#' read.
#'
#' | `sm` | Outcome | Columns read |
#' |:---|:---|:---|
#' | `"RR"` | risk ratio | `event.e`, `n.e`, or `TE` with `lower`/`upper` |
#' | `"OR"` | odds ratio | the same, from a case-control design |
#' | `"IRR"` | incidence rate ratio | `event.e` with person-time in `n.e` |
#' | `"MD"` | mean difference | `mean.e`, `sd.e`, `n.e` |
#' | `"SMD"` | standardised mean difference | `mean.e`, `sd.e`, `n.e` |
#'
#' Column names are guessed from the table when you leave them `NULL`, and the
#' guesses are printed. Naming them is always allowed and never penalised.
#'
#' @section Why the categories inside one study are correlated:
#' A study does not report independent effects. Every category is compared
#' with the same reference category, so the reference group's random error is
#' shared by all of that study's estimates. Treat them as independent and the
#' slope looks more certain than it is. Published reviews get this wrong
#' often.
#'
#' Published tables almost never include those covariances, so they are
#' reconstructed. With counts, the Greenland and Longnecker method recovers a
#' set of counts consistent with the reported effects and derives the
#' covariance from them; `covariance = "h"` uses Hamling's method instead. Both
#' need denominators, so a table carrying only an effect with its limits
#' supports neither: the contrasts are then treated as independent and the
#' output says so.
#'
#' @section Why you must name the shape:
#' `shape` has no default and `easydr()` will not choose one. The shape is a
#' claim about the biology, and it belongs in your protocol with a reason
#' beside it: what the dose range is, what comparable reviews fitted, whether a
#' threshold or a flattening is plausible for this exposure. Letting software
#' pick it turns a reviewable decision into an invisible one.
#'
#' The six you can name:
#'
#' | `shape` | Fits | Terms |
#' |:---|:---|:---|
#' | `"linear"` | a straight line through the dose | 1 |
#' | `"log"` | a straight line through log dose | 1 |
#' | `"quadratic"` | dose and dose squared | 2 |
#' | `"cubic"` | dose, dose squared and dose cubed | 3 |
#' | `"rcs"` | a restricted cubic spline, `knots` to place them | 2 or more |
#' | `"fp"` | a fractional polynomial, `powers` to choose them | 1 or 2 |
#'
#' A shape with more than one term prints a departure-from-linearity test and
#' no single slope, because no single number describes a curve. A one-term
#' shape that is not the straight line, `"log"` or a one-power `"fp"`, reports
#' its coefficient per unit of its own term rather than per unit of dose, and
#' says which.
#'
#' @section Reading the slope and its reference dose:
#' A linear fit reports one slope per unit of dose, measured against a
#' reference dose. A rate ratio of 1.07 per 10 g/day does not mean the exposed
#' run 1.07 times the rate. Each 10 g/day step multiplies the rate by about
#' 1.07, relative to the reference, and moving that reference moves every
#' predicted effect. easyDR prints the reference for that reason. A curve has
#' no single slope, so it prints none, and the predicted effects carry the
#' interpretation.
#'
#' @param data A data frame in long form, one row per dose category per study.
#'   It is never required to be reshaped, sorted or aggregated.
#' @param sm Summary measure, and so the scale every reported number is on.
#'   One of `"RR"`, `"OR"`, `"IRR"`, `"MD"`, `"SMD"`. It must suit the design:
#'   an odds ratio belongs to a case-control study, a rate ratio needs a
#'   person-time denominator.
#' @param shape The dose-response form, required: `"linear"`, `"log"`,
#'   `"quadratic"`, `"cubic"`, `"rcs"` for a restricted cubic spline, or
#'   `"fp"` for a fractional polynomial. There is no default. A shape the data
#'   cannot support stops the fit rather than falling back to a simpler one.
#'   Note that `"cubic"` is the third-degree polynomial in dose, which is a
#'   different model from the restricted cubic spline under `"rcs"`.
#' @param dose Name of the column holding the numeric dose you assigned to each
#'   category. Defaults to the column named `dose`. A dose is never inferred
#'   from a category range: that judgement is yours.
#' @param studlab Name of the study label column. Rows sharing a label are one
#'   study. Defaults to `studlab`.
#' @param event.e,n.e Names of the count columns: events, and the denominator.
#'   For incidence-rate data the denominator is person-time, and for `"MD"` or
#'   `"SMD"` it is the group size.
#' @param TE,lower,upper Names of the reported-effect columns: the effect on the
#'   reported scale with its confidence limits. When present this is the
#'   estimate that is pooled, because it is the adjusted estimate the authors
#'   intended. Supply counts alongside it whenever the table has them.
#' @param mean.e,sd.e Names of the mean and standard deviation columns, for
#'   `sm = "MD"` or `sm = "SMD"`.
#' @param ref Name of a logical column marking each study's reference category.
#'   When absent it is inferred, preferring a row whose effect is exactly 1,
#'   and the studies it was guessed for are printed.
#' @param design Name of a column naming each study's design: case-control,
#'   incidence rate, or cumulative incidence. When absent, a table of counts is
#'   treated as cumulative incidence and the assumption is printed.
#' @param method.tau Heterogeneity estimator. `"REML"` by default; `"ML"`,
#'   `"mm"` and `"fixed"` are also available.
#' @param proc `"2stage"` (default) fits a dose-response within each study and
#'   pools the study-specific slopes, which is what most published reviews
#'   report. `"1stage"` fits every study in a single model, which behaves
#'   better with few categories or sparse cells.
#' @param covariance Override the covariance approximation with `"gl"`, `"h"`
#'   or `"indep"`. `NULL`, the default, chooses from what the table supplies.
#' @param method.smd For `sm = "SMD"`: `"cohens"`, `"hedges"` or `"glass"`.
#' @param knots For `shape = "rcs"`: percentiles, knot positions, or a single
#'   number giving how many to place. Values all between 0 and 1, such as
#'   `knots = c(0.25, 0.50, 0.75)`, are read as percentiles of the doses and
#'   easyDR computes the positions; anything else is taken as the positions
#'   themselves. A count places Harrell's default positions for that count:
#'   3 knots at the 10th, 50th and 90th percentiles, 4 at the 5th, 35th, 65th
#'   and 95th, 5 at the 5th, 27.5th, 50th, 72.5th and 95th. Every percentile
#'   is of all the doses in the table, the reference categories included, as
#'   Crippa and Orsini place them. The default is 3 knots, and whatever is
#'   used is printed.
#' @param powers For `shape = "fp"`: one power for a first-order fractional
#'   polynomial, such as `powers = -0.5`, or a pair for a second-order one.
#'   Left `NULL`, the pair is chosen from -2, -1, -0.5, 0, 0.5, 1, 2 and 3,
#'   as Royston and Altman suggest, by the one-stage maximum likelihood of
#'   each candidate; the chosen pair is then fitted with the `proc` and
#'   `method.tau` you asked for. A two-stage or REML likelihood changes with
#'   the basis and would not compare candidates. The same rule chooses
#'   `ed50` and `steepness` for the Emax family. A power of 0 is read as the
#'   logarithm, following Royston and Altman.
#' @param ed50,steepness For `shape = "emax"` or `"hyperbolic_emax"`: the
#'   dose giving half of the curve's ceiling, and the Hill steepness (fixed
#'   at 1 for the hyperbolic form). Left `NULL`, each is chosen from the data
#'   by the one-stage maximum likelihood of a grid of candidates, the same
#'   rule that chooses `powers`, and the information criteria charge for it.
#'   A value you supply is held fixed, in the fit and in every bootstrap draw.
#' @param at Doses to report predicted effects at. `NULL` uses the doses on
#'   the 25th, 50th and 75th percentiles of the doses above the reference.
#' @param overall.per.unit `FALSE` (the default) reports one dose against
#'   another, the two given in `result.at`. `TRUE` reports every effect per
#'   increment of dose, the increment given in `result.at`: the slope times
#'   the increment for a straight line, the reference plus the increment
#'   against the reference for any other shape.
#' @param result.at with `overall.per.unit = FALSE`, two doses,
#'   `c(numerator, denominator)`, such as `c(3, 0)`; `NULL` (the default)
#'   compares the dose on the 50th percentile of the doses above the
#'   reference with the reference. With `overall.per.unit = TRUE`, the
#'   increment, one number, 1 when `NULL` (`result.at = 100` gives "per 100
#'   g/day"). [easydr_curve()], [easydr_forest()], [easydr_loo()],
#'   [easydr_compare_shapes()], [easydr_knot_sensitivity()] and
#'   [easydr_funnel()] follow it.
#' @param reference the dose every predicted effect is measured against.
#'   `NULL` (the default) uses the lowest reference dose the studies report.
#' @param grid Doses for the curve table on the result, which [easydr_curve()]
#'   draws. `NULL` uses 20 points across the observed range.
#' @param dose.unit A label such as `"g/day"`, printed beside the slope and the
#'   doses. It is a label only and changes no number.
#' @param level Confidence and prediction level. `0.95` by default.
#' @param random,common Which model to fit. The default fits random effects.
#'   Either `common = TRUE` or `random = FALSE` fits the common-effect model
#'   instead, as does `method.tau = "fixed"`. One model is fitted rather than
#'   two displayed, and the printed output names the one it fitted. A
#'   common-effect fit reports no prediction interval, because it assumes there
#'   is no between-study variation for one to describe.
#' @param subgroup The name of one column holding the subgroup each study
#'   belongs to, as a string, for example `subgroup = "design"`. The whole
#'   model is then fitted again inside each level, inheriting the shape, the
#'   pooling stage, the covariance approximation and the columns, so a level
#'   differs from the overall fit only in which studies it contains. Each level
#'   keeps its own between-study variance. A subgroup is a characteristic of a
#'   study, so the column must take one value per study. Nothing is tested
#'   between levels: [easydr_forest()] and [easydr_curve()] report them side by
#'   side and leave the comparison to you.
#' @param min.levels Exposure levels per study the viability check expects.
#'   Three is the conventional floor for a two-stage fit and the default.
#'
#' @return An object of class `easydr_result`. Print it for the whole answer;
#'   [summary()][summary.easydr_result()] adds the per-study contributions.
#'   Pass it to [easydr_curve()], [easydr_forest()], [easydr_loo()] or
#'   [easydr_funnel()].
#'
#' @references
#' Greenland S, Longnecker MP (1992). Methods for trend estimation from
#' summarized dose-response data, with applications to meta-analysis. American
#' Journal of Epidemiology 135, 1301-1309.
#'
#' Orsini N, Li R, Wolk A, Khudyakov P, Spiegelman D (2012). Meta-analysis for
#' linear and nonlinear dose-response relations. American Journal of
#' Epidemiology 175, 66-73.
#'
#' Crippa A, Orsini N (2016). Multivariate dose-response meta-analysis: the
#' dosresmeta R package. Journal of Statistical Software 72, 1-15.
#'
#' @examples
#' # Eight cohort studies of alcohol intake and colorectal cancer, one row per
#' # intake category: the published rate ratio with its limits, the cases, and
#' # the person-years.
#' head(alcohol_cancer)
#'
#' easydr.object <- easydr(alcohol_cancer, sm = "RR", shape = "linear",
#'                         dose.unit = "g/day", at = c(10, 25, 50))
#' easydr.object
#'
#' # A spline on the same table. The shape is named, never chosen for you.
#' easydr(alcohol_cancer, sm = "RR", shape = "rcs", dose.unit = "g/day")
#'
#' # Continuous outcomes: means with standard deviations.
#' easydr(aripiprazole, sm = "SMD", shape = "linear", dose.unit = "mg/day")
#'
#' @export
easydr <- function(data,
                   sm = "RR",
                   shape,
                   dose = NULL,
                   studlab = NULL,
                   event.e = NULL,
                   n.e = NULL,
                   TE = NULL,
                   lower = NULL,
                   upper = NULL,
                   mean.e = NULL,
                   sd.e = NULL,
                   ref = NULL,
                   design = NULL,
                   method.tau = "REML",
                   proc = "2stage",
                   covariance = NULL,
                   method.smd = "cohens",
                   knots = NULL,
                   powers = NULL,
                   ed50 = NULL,
                   steepness = NULL,
                   at = NULL,
                   overall.per.unit = FALSE,
                   result.at = NULL,
                   reference = NULL,
                   grid = NULL,
                   dose.unit = NULL,
                   level = 0.95,
                   random = TRUE,
                   common = FALSE,
                   subgroup = NULL,
                   min.levels = 3L) {
  call <- match.call()
  sm <- match.arg(sm, c("RR", "OR", "IRR", "MD", "SMD"))

  # No default, and no guess. See the "Why you must name the shape" section.
  if (missing(shape)) {
    stop("easydr: name the `shape` you want fitted. There is no default, ",
         "because the shape is a claim about the biology and belongs in your ",
         "protocol with a reason beside it. Name one of:
",
         "  shape = \"linear\"      a straight line through the dose
",
         "  shape = \"log\"         a straight line through log dose
",
         "  shape = \"quadratic\"   dose and dose squared
",
         "  shape = \"cubic\"       dose, dose squared and dose cubed
",
         "  shape = \"rcs\"         a restricted cubic spline, see `knots`
",
         "  shape = \"fp\"          a fractional polynomial, see `powers`
",
         "  shape = \"emax\"        an Emax curve, see `ed50`
",
         "  shape = \"hyperbolic_emax\"   Emax with the steepness fixed at 1",
         call. = FALSE)
  }

  # Several shapes in one call fit each of them on the same table and hand
  # back one object holding all of them, in the order they were named. The
  # work is delegated to this same function one shape at a time, so a multi
  # fit cannot drift from a single fit of the same shape.
  if (is.character(shape) && length(shape) > 1L) {
    if (anyDuplicated(shape)) {
      stop("easydr: `shape` names ",
           paste(unique(shape[duplicated(shape)]), collapse = ", "),
           " more than once. Each shape is fitted once.", call. = FALSE)
    }
    # The caller's frame, captured before lapply, because inside the loop
    # parent.frame() is lapply's own and the data argument would not resolve.
    env <- parent.frame()
    fits <- lapply(shape, function(s) {
      one <- call
      one$shape <- s
      eval(one, env)
    })
    names(fits) <- shape
    return(dr_multi(fits, shape, call))
  }

  # An argument that belongs to the other kind of outcome is an error, not a
  # silently ignored name. Passing sd.e with sm = "RR" means the caller has
  # misread which measure they are fitting, and the fit would otherwise look
  # like it had used the column.
  cont <- sm %in% c("MD", "SMD")
  wrong <- if (cont) {
    c(event.e = "event.e", TE = "TE", lower = "lower", upper = "upper",
      design = "design", covariance = "covariance")
  } else {
    c(mean.e = "mean.e", sd.e = "sd.e")
  }
  given <- vapply(names(wrong), function(nm) !is.null(get(nm)), logical(1))
  if (any(given)) {
    stop("easydr: sm = \"", sm, "\" is a ",
         if (cont) "continuous" else "binary",
         " outcome, so ", paste(wrong[given], collapse = ", "),
         " ", if (sum(given) == 1L) "is" else "are",
         " not read. Drop ", if (sum(given) == 1L) "it" else "them",
         " or change sm.", call. = FALSE)
  }

  out <- if (cont) {
    easydrcont(data = data, dose = dose, studlab = studlab, sm = sm,
               mean.e = mean.e, sd.e = sd.e, n.e = n.e, ref = ref,
               method.tau = method.tau, proc = proc, method.smd = method.smd,
               shape = shape, knots = knots, powers = powers,
               ed50 = ed50, steepness = steepness, grid = grid,
               at = at, dose.unit = dose.unit, level = level,
               random = random, common = common, reference = reference)
  } else {
    easydrbin(data = data, dose = dose, studlab = studlab, sm = sm,
              event.e = event.e, n.e = n.e, TE = TE, lower = lower,
              upper = upper, ref = ref, design = design,
              method.tau = method.tau, proc = proc, covariance = covariance,
              shape = shape, knots = knots, powers = powers,
              ed50 = ed50, steepness = steepness, grid = grid,
              at = at, dose.unit = dose.unit, level = level,
              random = random, common = common, reference = reference)
  }

  # The two checks that belong either side of the model, folded in so nobody
  # has to remember to run them. The viability check reads the prepared frame
  # rather than the raw table, so it reports the reference category the fit
  # actually used instead of guessing at a zero dose.
  # The count columns are only worth checking when the fit used them. A table
  # of reported effects with no denominators carries no counts by design, and
  # the printed output already says the contrasts were treated as independent.
  counts_used <- out$provenance$intake %in% c("counts", "effect_counts")
  out$viability <- dr_viability(
    out$frame, study = "studlab", dose = "dose", ref = "is_ref",
    cases = if (counts_used) "cases" else NULL,
    n = if (counts_used) "n" else NULL,
    min_levels = min.levels)
  out$curve_label <- dr_curve_label(out)
  # Left NULL, the result is the curve's own effect at the middle dose (the
  # 50th percentile of the doses above the reference) against the reference;
  # an increment asked for without a value is one unit of dose.
  # One number is an increment whether or not overall.per.unit was set, as in
  # the plots, so code written for the old per-unit default still runs.
  if (missing(overall.per.unit) && is.numeric(result.at) &&
      length(result.at) == 1L) {
    overall.per.unit <- TRUE
  }
  if (is.null(result.at)) {
    result.at <- if (isTRUE(overall.per.unit)) 1 else {
      xref <- out$reference$curve
      mid  <- dr_percentile_doses(out$frame$dose, xref, 0.5)
      if (!length(mid)) {
        stop("easydr: no dose above the reference ", xref, " to compare ",
             "with. Give result.at = c(dose, reference).", call. = FALSE)
      }
      c(mid, xref)
    }
  }
  out$result_at <- dr_check_result_at(result.at, overall.per.unit)

  # An Emax curve is fitted to answer "which dose", so its target doses are
  # part of the result rather than a second call: ED50, ED80 and the dose of
  # the largest effect, read inside the observed range. Point estimates only;
  # easydr_target_dose() bootstraps intervals around the same numbers.
  # Only the flat-curve case is caught, and its reason is kept; any other
  # error in the target-dose code propagates (audit F14).
  if (out$shape$name %in% c("emax", "hyperbolic_emax")) {
    out$target <- tryCatch(ed_gamma(out, c(0.5, 0.8)),
                           easydr_flat_curve = function(e) NULL)
    if (is.null(out$target)) {
      out$target_reason <- "the fitted curve is flat, so it has no target dose"
    }
  }

  # The subgroup levels are fitted here rather than at drawing time, so the
  # fit a reader prints and the fit a figure draws are the same objects. The
  # refits inherit through dr_refit(), and they are not themselves given a
  # subgroup, so this does not recurse.
  if (!is.null(subgroup)) out$subgroup <- dr_subgroup_fits(out, subgroup)

  out$call <- call
  out
}

#' Name the fitted curve, on the scale the model was fitted on
#'
#' `curve_shape()` describes how the effect changes from one dose to the next,
#' so a monotone curve gets the same name on the log scale and the ratio scale.
#' The log scale is passed because that is the scale the coefficients live on,
#' and because its null value is that function's documented default.
#'
#' Fewer than three grid doses cannot be described, which happens only when a
#' caller passes a shorter `grid` than the default.
#'
#' @keywords internal
#' @noRd
dr_curve_label <- function(object) {
  tab <- object$curve
  if (is.null(tab) || nrow(tab) < 3L) return(NA_character_)
  est <- if (isTRUE(object$ratio)) log(tab$est) else tab$est
  if (anyNA(est) || any(!is.finite(est))) return(NA_character_)
  curve_shape(tab$dose, est)
}
