# The dose where the curve turns (x_max), reported only with evidence for it.
#
# Crippa and Orsini (2016) report the nadir or peak of a spline only when the
# Wald test shows departure from linearity and the extremum sits strictly
# inside the observed doses. An extremum on the edge is a monotone curve
# ending, not a turning point.

#' The turning point of a fitted curve, or the reason there is none
#'
#' @return A list: `ok`, and when `ok` the `dose` (3 significant digits) and
#'   `kind` ("nadir" or "peak"); otherwise `note`.
#' @keywords internal
#' @noRd
dr_xmax <- function(x, n = 1000L) {
  nl <- x$nonlinearity
  if (!isTRUE(nl$estimable)) {
    return(list(ok = FALSE, note = paste0(
      "Note: no non-linearity test for this fit (", nl$reason,
      "); x_max is not evaluated.")))
  }
  if (!(nl$p < 0.05)) {
    return(list(ok = FALSE, note = paste0(
      "Note: Wald test shows no evidence of non-linearity (p >= 0.05); ",
      "x_max is not evaluated.")))
  }
  xref <- x$reference$curve
  rng  <- range(x$frame$dose)
  g    <- seq(rng[1L], rng[2L], length.out = n)
  d    <- sort(unique(c(xref, g)))
  tab  <- dr_predicted(x$fit, d, xref, x$provenance$level, x$sm,
                       x$provenance$single_study, x$shape)$table
  lp   <- tab$est[match(g, d)]
  if (dr_is_ratio(x$sm)) lp <- log(lp)
  protective <- any(lp < 0) && abs(min(lp)) > max(lp)
  i <- if (protective) which.min(lp) else which.max(lp)
  if (i == 1L || i == length(g)) {
    return(list(ok = FALSE, note = paste0(
      "Note: The fitted spline is monotonic over the observed range; ",
      "no internal turning point exists.")))
  }
  list(ok = TRUE, dose = signif(g[i], 3L),
       kind = if (protective) "nadir" else "peak")
}
