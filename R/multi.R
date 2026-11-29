# Several shapes fitted to one table, held together.
#
# Comparing shapes is a normal part of a dose-response review: the protocol
# names a primary model and a secondary one, and the paper reports both. Doing
# that by hand means a list of fits, a loop and a layout, which is what the
# book used to show. This holds the fits instead, keeps them in the order they
# were named, and lets easydr_curve() draw them as panels.
#
# It is deliberately not an easydr_result. A forest, a funnel, a leave-one-out
# and a table each answer a question about one model, and quietly answering it
# for whichever shape happened to be named first would be worse than refusing.

#' Hold one fit per shape
#' @keywords internal
#' @noRd
dr_multi <- function(fits, shapes, call) {
  first <- fits[[1L]]
  structure(
    list(fits      = fits,
         shapes    = shapes,
         sm        = first$sm,
         sm_label  = first$sm_label,
         ratio     = first$ratio,
         dose_unit = first$dose_unit,
         reference = first$reference,
         counts    = first$counts,
         call      = call),
    class = "easydr_multi")
}

#' Refuse a multi fit, and say how to reach one of its fits
#'
#' The message names the shapes it holds and shows the expression that gets
#' one of them, because "takes a fitted result" on its own leaves the reader
#' with an object and no obvious way to open it.
#'
#' @keywords internal
#' @noRd
dr_require_single <- function(x, what) {
  if (inherits(x, "easydr_multi")) {
    stop("easydr: ", what, " reports one model, and this holds ",
         length(x$fits), " (", paste(x$shapes, collapse = ", "), "). ",
         "Pick the one you mean, such as x$fits$", x$shapes[1L],
         ". To see them side by side use ",
         "easydr_curve(x, mult.curves = TRUE).", call. = FALSE)
  }
  if (!inherits(x, "easydr_result")) {
    stop("easydr: ", what, " takes a fitted result from easydr().",
         call. = FALSE)
  }
  invisible(x)
}

#' The same fit, estimated by maximum likelihood
#'
#' Restricted maximum likelihood is the right default for estimating the
#' between-study variance, and the wrong basis for comparing models whose
#' fixed effects differ. A REML likelihood is computed on contrasts that
#' depend on the design matrix, so two shapes have REML likelihoods of
#' different quantities and the difference between them means nothing. The
#' comparison therefore refits under ML.
#'
#' It also refits in one stage. A two-stage likelihood is the likelihood of the
#' study-specific coefficients, which are different quantities for every shape
#' and change with the units of dose: on the alcohol data, dividing the dose by
#' ten moves the linear AIC from -30.8 to -3.2 while the quadratic moves from
#' -79.5 to 3.4, reversing the ranking. The one-stage likelihood is the
#' likelihood of the reported log relative risks themselves, the same data for
#' every shape, so its AIC compares shapes as Crippa and colleagues (2019) do.
#'
#' The shape is handed back already resolved, so a profiled Emax is not
#' profiled a second time and the refit is the same curve.
#'
#' @keywords internal
#' @noRd
dr_refit_ml <- function(f) {
  if (identical(f$provenance$method, "ml") &&
      identical(f$provenance$proc, "1stage")) return(f)
  dr_refit_with(f, list(method.tau = "ML", proc = "1stage", shape = f$shape))
}

#' Refit a result with some of its arguments changed, on the same table
#'
#' Everything not named in `changes` is inherited. A `NULL` in `changes`
#' clears that argument. Returns `NULL` when the refit cannot be made.
#'
#' @keywords internal
#' @noRd
dr_refit_with <- function(f, changes) {
  inh <- try(dr_inherited(f), silent = TRUE)
  if (inherits(inh, "try-error")) return(NULL)
  args <- inh$args
  args[names(changes)] <- changes
  out <- try(suppressWarnings(
    do.call(inh$entry, c(list(data = inh$data), args))), silent = TRUE)
  if (inherits(out, "try-error")) NULL else out
}

#' AIC or BIC, charged for every parameter the fit actually spent
#'
#' The engine counts the coefficients it estimated. A profiled shape also
#' spent the parameters the profile searched over, and they were estimated
#' from the same data, so leaving them uncounted hands the Emax family a
#' discount no other shape gets and makes the comparison meaningless.
#'
#' `ml` is the one-stage ML refit from `dr_refit_ml()`. When that refit
#' failed there is no comparable likelihood, and the value is `NA` rather
#' than the two-stage REML criterion of the original fit, which is on a
#' different scale from the other rows (audit F10). The BIC penalty for a
#' profiled parameter uses the engine's own sample size, the number of
#' non-reference contrasts, so the add-on is on the same footing as the
#' engine's BIC (audit F12).
#'
#' @keywords internal
#' @noRd
dr_ic <- function(f, which = c("AIC", "BIC"), ml = NULL) {
  which <- match.arg(which)
  if (is.null(ml)) return(NA_real_)
  base  <- dr_try_num(if (which == "AIC") stats::AIC(ml$fit) else
                        stats::BIC(ml$fit))
  extra <- f$shape$profiled_params
  if (is.null(extra) || !is.finite(base)) return(base)
  nobs <- dr_try_num(attr(stats::logLik(ml$fit), "nobs"))
  if (!is.finite(nobs)) nobs <- sum(!ml$frame$is_ref)
  penalty <- if (which == "AIC") 2 else log(max(nobs, 2))
  base + penalty * as.numeric(extra)
}

#' A number, or NA when the engine will not give one
#' @keywords internal
#' @noRd
dr_try_num <- function(expr) {
  v <- try(suppressWarnings(as.numeric(expr)), silent = TRUE)
  if (inherits(v, "try-error") || length(v) != 1L || !is.finite(v)) {
    return(NA_real_)
  }
  v
}

#' One row per shape: what each model costs and what it buys
#'
#' The columns are the ones a protocol compares shapes on. Studies is how
#' many studies the shape was fitted in: a two-stage shape leaves out a study
#' with fewer non-reference doses than it has terms. Departure from linearity is the Wald test on
#' the non-linear terms, which a one-term shape has nothing to report for.
#' Deviance is the fit against the saturated model. AIC and BIC are the fit
#' with the terms charged for, which is what lets shapes that are not nested
#' inside one another be compared at all.
#'
#' @keywords internal
#' @noRd
dr_multi_table <- function(x, digits = 3) {
  rows <- lapply(x$shapes, function(s) {
    f  <- x$fits[[s]]
    nl <- f$nonlinearity
    # One refit per shape, reused by both information criteria.
    ml <- dr_refit_ml(f)
    data.frame(
      Shape = s,
      Studies = f$counts$studies,
      `p nonlinearity` = if (isTRUE(nl$estimable)) dr_p(nl$p) else "-",
      Deviance = if (is.null(f$gof$deviance)) NA_real_ else
        round(f$gof$deviance, 2),
      `p deviance` = if (is.null(f$gof$p)) "-" else dr_p(f$gof$p),
      `R-squared` = if (is.null(f$gof$r2)) NA_real_ else round(f$gof$r2, 3),
      `R-squared adj` = if (is.null(f$gof$r2adj)) NA_real_ else
        round(f$gof$r2adj, 3),
      AIC = round(dr_ic(f, "AIC", ml), 1),
      BIC = round(dr_ic(f, "BIC", ml), 1),
      check.names = FALSE, stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  # The distance from the best shape, which is how AIC is read: 0 is the
  # best, up to 2 is equivalent support, 4 to 7 or more is considerably less.
  out <- cbind(out[, seq_len(which(names(out) == "AIC")), drop = FALSE],
               `Delta AIC` = round(out$AIC - min(out$AIC, na.rm = TRUE), 1),
               out[, "BIC", drop = FALSE])
  out
}

#' Print several shapes fitted to the same table
#'
#' @param x an object from [easydr()] called with more than one `shape`.
#' @param digits significant digits for reported effects.
#' @param ... ignored.
#'
#' @return `x`, invisibly. Called for the printed output.
#'
#' @examples
#' data(alcohol_cancer)
#' easydr.object <- easydr(alcohol_cancer, sm = "RR",
#'                         shape = c("linear", "quadratic", "rcs"),
#'                         dose.unit = "g/day")
#' easydr.object
#'
#' # One of them, to go on with.
#' easydr.object$fits$rcs
#'
#' @export
print.easydr_multi <- function(x, digits = 3, ...) {
  cat(length(x$fits), " shapes fitted to the same table (",
      x$sm_label, ")\n", sep = "")
  unit <- if (is.null(x$dose_unit)) "dose unit" else x$dose_unit
  cat(x$counts$studies, " studies, ", x$counts$categories,
      " dose categories, dose range ", x$counts$dose_min, " to ",
      x$counts$dose_max, " ", unit, "\n\n", sep = "")

  tab <- dr_multi_table(x, digits)
  print(tab, row.names = FALSE, right = FALSE)
  if (anyNA(tab$AIC)) {
    cat("\nAIC and BIC are NA for ", paste(tab$Shape[is.na(tab$AIC)],
        collapse = ", "), ": the one-stage maximum-likelihood refit they ",
        "are computed from did not fit.\n", sep = "")
  }

  cat("\nDeviance scores the fitted curve against a saturated model and",
      "\njudges the shape alone. AIC and BIC also pay for the",
      "\nbetween-study variance, and are computed by maximum",
      "\nlikelihood, because a REML likelihood depends on the design",
      "\nand two shapes would not be comparable. Both charge for every",
      "\nparameter the shape spent, including the ones an Emax profile",
      "\nsearched over.\n")
  cat("\nThe two can disagree: a shape can track the doses closely and",
      "\nstill leave the studies far apart. Say in the protocol which",
      "\nof them decides, before seeing either.\n")
  cat("\nOne fit: x$fits$", x$shapes[1L], "\n", sep = "")
  cat("Side by side: easydr_curve(x, mult.curves = TRUE)\n")
  invisible(x)
}

# ---------------------------------------------------------------------------
# Several curves in one figure
# ---------------------------------------------------------------------------

#' How many rows and columns for n panels
#'
#' Fixed by the author rather than derived: two and three go side by side,
#' four is a square, five is three over two, six is two rows of three. Beyond
#' six there is no layout, and there are only six shapes to fit anyway.
#'
#' @keywords internal
#' @noRd
dr_panel_grid <- function(n) {
  if (n < 1L) {
    stop("easydr: there is nothing to draw.", call. = FALSE)
  }
  if (n > 6L) {
    stop("easydr: ", n, " panels is more than this layout covers. Draw at ",
         "most six, naming them with curve.panels.", call. = FALSE)
  }
  switch(as.character(n),
         "1" = list(nrow = 1L, ncol = 1L),
         "2" = list(nrow = 1L, ncol = 2L),
         "3" = list(nrow = 1L, ncol = 3L),
         "4" = list(nrow = 2L, ncol = 2L),
         # Three on the first row and two on the second, so the last cell is
         # left empty rather than stretching one panel across it.
         "5" = list(nrow = 2L, ncol = 3L,
                    layout = rbind(c(1, 2, 3), c(4, 5, NA))),
         "6" = list(nrow = 2L, ncol = 3L))
}

#' The dose and effect range every panel should share
#'
#' Panels drawn on their own scales cannot be compared, which is the only
#' reason to put them side by side. The range is the union over the shapes
#' being drawn, padded the way a single curve pads its own.
#'
#' @keywords internal
#' @noRd
dr_panel_limits <- function(fits, ratio) {
  curves <- lapply(fits, function(f) f$curve)
  xs <- range(unlist(lapply(curves, function(d) range(d$dose))))
  ys <- range(unlist(lapply(curves, function(d)
    range(c(d$est, d$ci.lb, d$ci.ub), na.rm = TRUE))), na.rm = TRUE)
  list(xlim = xs, ylim = dr_pad_range(ys, ratio))
}

#' One column per shape, under the panels
#'
#' Every column reports the same quantity at the same dose, or the columns
#' would not be comparable. A one-term shape left to itself reports its slope
#' and a spline reports an effect at a dose, so a common dose is chosen and
#' every shape is asked for that.
#'
#' @keywords internal
#' @noRd
dr_panel_table <- function(fits, shapes, at = NULL, digits = 3) {
  first <- fits[[1L]]
  at <- dr_result_at(first, at)
  quant <- c(dr_pooled_at(first, at)$label,
             paste0(format(100 * first$provenance$level), "% CI"),
             "p value", "I2", "Q (df, p)", "Studies")
  out <- data.frame(quant, check.names = FALSE, stringsAsFactors = FALSE)
  names(out) <- " "
  for (s in shapes) out[[s]] <- dr_result_column(fits[[s]], at, digits)
  out
}

#' Draw one panel per shape, on shared axes, with one table underneath
#'
#' @keywords internal
#' @noRd
dr_curve_multi <- function(x, mult.curves = FALSE, curve.panels = NULL,
                           main = NULL, xlim = NULL, ylim = NULL,
                           result = TRUE, result.at = NULL,
                           digits = 3, filetype = c("png", "pdf", "tiff"),
                           path = NULL, file.name = NULL, width = NULL,
                           height = NULL, ...) {
  if (!inherits(x, "easydr_multi")) {
    stop("easydr: mult.curves draws one panel per shape, and this fit holds ",
         "one. Fit several, such as shape = c(\"linear\", \"rcs\"), then ",
         "draw them together.", call. = FALSE)
  }
  if (!isTRUE(mult.curves)) {
    stop("easydr: this holds ", length(x$fits), " shapes (",
         paste(x$shapes, collapse = ", "), "). Set mult.curves = TRUE to ",
         "draw them side by side, or pick one with x$fits$", x$shapes[1L],
         ".", call. = FALSE)
  }

  panels <- if (is.null(curve.panels)) x$shapes else curve.panels
  if (!is.character(panels) || !length(panels)) {
    stop("easydr: `curve.panels` names the shapes to draw, in the order to ",
         "draw them, such as curve.panels = c(\"rcs\", \"linear\").",
         call. = FALSE)
  }
  missing <- setdiff(panels, x$shapes)
  if (length(missing)) {
    stop("easydr: `curve.panels` names ", paste(missing, collapse = ", "),
         ", which ", if (length(missing) == 1L) "is" else "are",
         " not fitted here. This holds ", paste(x$shapes, collapse = ", "),
         ".", call. = FALSE)
  }
  grid_spec <- dr_panel_grid(length(panels))
  fits <- x$fits[panels]
  # Shared limits unless the caller named their own, which they may want when
  # a figure has to match one already published.
  lims <- dr_panel_limits(fits, x$ratio)
  if (!is.null(xlim)) lims$xlim <- xlim
  if (!is.null(ylim)) lims$ylim <- ylim

  # Each panel is titled with its own shape and carries no footer of its own:
  # the figure has one footer, under the whole thing.
  plots <- lapply(panels, function(s) {
    built <- dr_curve_panel(fits[[s]], main = FALSE,
                            xlim = lims$xlim, ylim = lims$ylim, ...)
    lin <- dr_linearity_note(fits[[s]], lead = "")
    lin <- sub("^Non-linearity test: ", "", lin)
    lin <- sub("^not applicable.*$", "linearity test not applicable", lin)
    if (!grepl("^linearity", lin)) lin <- paste0("Linearity: ", lin)
    built$plot +
      ggplot2::ggtitle(s, subtitle = lin) +
      ggplot2::theme(plot.title = ggplot2::element_text(
        size = 10, face = "bold", hjust = 0.5),
        plot.subtitle = ggplot2::element_text(size = 8, hjust = 0.5))
  })

  body <- if (is.null(grid_spec$layout)) {
    gridExtra::arrangeGrob(grobs = plots, nrow = grid_spec$nrow,
                           ncol = grid_spec$ncol)
  } else {
    gridExtra::arrangeGrob(grobs = plots, layout_matrix = grid_spec$layout)
  }

  if (is.null(main)) {
    main <- paste0(x$sm_label, " by shape")
  }
  if (identical(main, FALSE)) main <- NULL

  unit <- if (is.null(x$dose_unit)) "dose" else x$dose_unit
  foot <- paste0("Reference ", x$reference$curve, " ", unit,
                 ".  Bands: ", format(100 * fits[[1L]]$provenance$level),
                 "% CI.  All panels share one dose and one effect axis, so ",
                 "the shapes can be compared by eye.")

  tg <- if (isTRUE(result)) {
    dr_stats_grob(dr_panel_table(fits, panels, result.at, digits))
  } else {
    NULL
  }
  # No table means the footer is the text alone. Handing a NULL table to the
  # stacker fails inside gtable.
  fs <- if (is.null(tg)) NULL else dr_footer_stack(foot, tg)

  # Width grows with the columns and height with the rows, and the table and
  # title take their own measured space on top of that.
  spec <- dr_file_spec(file.name, filetype, path, width, height,
                       what = "easydr_curve(mult.curves = TRUE)")
  stage_g  <- dr_stage_grob(fits[[1L]])
  title_in <- (if (is.null(main)) 0 else 1.9 * 12 / 72) +
    dr_height_in(attr(stage_g, "height"))
  foot_in  <- dr_footer_in(foot, fs)
  w_in     <- max(3.6 * grid_spec$ncol, dr_grob_width_in(tg) + 0.5)
  size <- dr_fig_size(w_in, 2.9 * grid_spec$nrow + title_in + foot_in + 0.2,
                      max.w = 18, max.h = 24)
  con  <- dr_begin_file(spec, size[["width"]], size[["height"]])
  on.exit(dr_end_file(con), add = TRUE)

  if (is.null(fs)) {
    dr_draw_stack(body, NULL, title = main, footer = foot, title_hjust = 0.5,
                  subtitle = stage_g)
  } else {
    dr_draw_stack(body, NULL, title = main, footer = fs$grob,
                  footer_h = fs$height, title_hjust = 0.5,
                  subtitle = stage_g)
  }
  invisible(list(shapes = panels, table = dr_multi_table(x, digits),
                 layout = grid_spec))
}
