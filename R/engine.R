# The only file that talks to dosresmeta. Engine argument names live here and
# nowhere else, so the exported grammar stays the one reviewers already know.

#' Choose the covariance approximation
#'
#' Counts get Greenland-Longnecker, a reported effect gets Hamling
#' reconstruction, continuous outcomes get the mean-difference or standardised
#' mean-difference approximation. The reviewer can override the binary choice.
#'
#' @keywords internal
#' @noRd
dr_covariance <- function(intake, sm, covariance) {
  if (!is.null(covariance)) {
    # The approximations a binary table can carry. The mean-difference ones
    # are chosen from `sm` for a continuous outcome and never given by name:
    # easydr() refuses `covariance` with sm = "MD" or "SMD", and a binary fit
    # asked for "md" used to reach the engine, which then failed on a
    # missing argument (audit F18).
    allowed <- if (identical(intake, "continuous")) {
      c("md", "smd")
    } else {
      c("gl", "h", "indep")
    }
    if (!covariance %in% allowed) {
      stop("easydr: covariance must be one of ",
           paste(dQuote(allowed), collapse = ", "),
           " for this outcome.", call. = FALSE)
    }
    return(covariance)
  }
  switch(intake,
         counts        = "gl",
         effect_counts = "gl",
         effect        = "indep",
         continuous    = if (identical(sm, "SMD")) "smd" else "md",
         "gl")
}

#' Human name for a covariance approximation
#' @keywords internal
#' @noRd
dr_covariance_label <- function(x, n_indep = 0L) {
  if (n_indep > 0L) {
    return(paste0(dr_covariance_label(x), ", with independent contrasts for the ",
                  n_indep, if (n_indep == 1L) " study" else " studies",
                  " without counts"))
  }
  switch(x,
         gl          = "Greenland and Longnecker",
         h           = "Hamling count reconstruction",
         md          = "mean differences",
         smd         = "standardised mean differences",
         indep       = "independent contrasts, because no denominators were supplied",
         x)
}

#' Build the coefficient label
#'
#' The engine prints the dose slope under the name "(Intercept)", because the
#' linear model is fitted without an intercept and the first column inherits
#' that name. A reviewer copying that would report a slope as an intercept, so
#' easydr always builds its own label and never reads the engine's coefficient
#' names (research decision D6).
#'
#' @keywords internal
#' @noRd
dr_label <- function(dose_unit, increment = 1) {
  unit <- if (is.null(dose_unit)) "dose unit" else dose_unit
  paste0("Per ", format(increment), " ", unit, " increase")
}

#' Scale name for a summary measure
#' @keywords internal
#' @noRd
dr_sm_label <- function(sm) {
  switch(sm,
         RR  = "risk ratio",
         OR  = "odds ratio",
         IRR = "incidence rate ratio",
         MD  = "mean difference",
         SMD = "standardised mean difference",
         sm)
}

#' Is this summary measure reported on a ratio scale
#' @keywords internal
#' @noRd
dr_is_ratio <- function(sm) sm %in% c("RR", "OR", "IRR")

#' Fit the dose-response model
#'
#' Translates the easydr grammar into one `dosresmeta` call. Every estimate in
#' the package comes from this call.
#'
#' @keywords internal
#' @noRd
dr_fit <- function(frame, sm, intake, proc, method, covariance, method.smd,
                   shape, mod = NULL, mod_data = NULL) {
  if (!proc %in% c("2stage", "1stage")) {
    stop("easydr: proc must be ", dQuote("2stage"), " or ", dQuote("1stage"),
         ".", call. = FALSE)
  }
  cov_code <- dr_covariance(intake, sm, covariance)

  # The design columns come from the shape's own basis, the straight line
  # included (its one column is named dose), so one path serves every shape.
  design <- as.data.frame(shape$basis(frame$dose))
  dat <- data.frame(y = frame$y, id = frame$id, v = frame$v, design,
                    stringsAsFactors = FALSE)
  form <- stats::reformulate(colnames(design), response = "y")

  # A moderator is a study-level covariate, so its columns ride along on the
  # analysis frame and the engine regresses the dose-response coefficients on
  # them. The formula stays the dose-response formula; `mod` is separate.
  if (!is.null(mod)) {
    dat <- cbind(dat, mod_data)
  }

  args <- list(formula = form, id = dat$id, data = dat,
               covariance = cov_code, method = method, proc = proc)
  if (!is.null(mod)) args$mod <- mod
  # The one-stage optimiser stops at 100 iterations by default, short of
  # convergence for a two-term shape on the bundled alcohol data (quadratic AIC
  # 30.47 unconverged against 30.13 converged), and the comparison reads it.
  if (identical(proc, "1stage")) args$control <- list(maxiter = 2000)
  # When the moment estimator truncates tau-squared at zero, mixmeta still
  # leaves sqrt(.Machine$double.eps) on Psi. On a slope per gram, whose
  # variance is of the same order, that floor widens the interval. A zero is a
  # zero: Crippa 2018 prints 1.01 (0.97, 1.06) for the cohort red meat studies.
  if (identical(method, "mm")) args$control <- c(args$control, list(set.negeigen = 0))

  # The studies fitted with independent contrasts, set on the count paths.
  indep_studies <- NULL
  if (identical(intake, "continuous")) {
    # The engine derives the covariance of the mean differences from the
    # standard deviations and group sizes, so no variance is supplied.
    args$sd <- frame$cases
    args$n  <- frame$n
    if (identical(cov_code, "smd")) args$method.smd <- method.smd
  } else if (cov_code %in% c("gl", "h")) {
    args$v <- dat$v
    if (all(is.na(frame$cases)) || all(is.na(frame$n))) {
      stop("easydr: covariance = ", dQuote(cov_code), " needs the event counts ",
           "and their denominators. Supply event.e and n.e, or let easydr ",
           "choose the approximation.", call. = FALSE)
    }
    # A study without counts cannot carry the approximation, so it keeps
    # independent contrasts while the others keep theirs, which is how Crippa
    # and colleagues pooled the red meat and bladder cancer studies.
    no_counts <- vapply(split(is.na(frame$cases) | is.na(frame$n),
                              factor(frame$id, unique(frame$id))),
                        any, logical(1))
    if (any(no_counts)) {
      args$Slist <- lapply(unique(frame$id), function(i) {
        k <- frame$id == i
        v <- frame$v[k]
        if (no_counts[[as.character(i)]]) {
          # The reference row carries v = NA; only the contrasts enter.
          keep <- !is.na(v) & v != 0
          diag(v[keep], nrow = sum(keep))
        } else {
          dosresmeta::covar.logrr(cases = frame$cases[k], n = frame$n[k],
                                  y = frame$y[k], v = v, type = frame$type[k],
                                  covariance = cov_code)
        }
      })
      args$covariance <- "user"
      indep_studies <- names(no_counts)[no_counts]
    } else {
      args$type  <- frame$type
      args$cases <- frame$cases
      args$n     <- frame$n
    }
  } else {
    args$v <- dat$v
  }

  fit <- try(do.call(dosresmeta::dosresmeta, args), silent = TRUE)
  if (inherits(fit, "try-error")) {
    stop("easydr: the dose-response model did not fit. The engine reported: ",
         conditionMessage(attr(fit, "condition")), call. = FALSE)
  }
  attr(fit, "easydr_covariance") <- cov_code
  if (!is.null(indep_studies)) attr(fit, "easydr_indep_studies") <- indep_studies
  fit
}

#' Wald test on the moderator columns only
#'
#' The right tool here, and not an information criterion. Adding a moderator
#' changes the fixed effects, so a restricted likelihood is not comparable
#' across the two models, and a two-stage criterion additionally moves with the
#' scale of the dose terms, which feature 002 documented at length. A Wald test
#' stays inside one fitted design and is free of both objections.
#'
#' @keywords internal
#' @noRd
dr_moderator_test <- function(fit, terms) {
  if (length(terms) == 0L) {
    return(list(estimable = FALSE,
                reason = "no moderator columns to test"))
  }
  w <- try(dosresmeta::waldtest(b = coef(fit), Sigma = vcov(fit),
                                Terms = terms), silent = TRUE)
  if (inherits(w, "try-error")) {
    return(list(estimable = FALSE,
                reason = "the engine could not test the moderator columns"))
  }
  list(estimable = TRUE,
       chi2  = as.numeric(w$chitest["chi2"]),
       df    = as.integer(w$chitest["df"]),
       p     = as.numeric(w$chitest["P"]),
       terms = terms)
}

#' The overall association, from the engine's own Wald test
#'
#' All dose terms tested jointly against zero (H0: beta = 0): is there any
#' dose-response relation at all, before its shape is asked about (Crippa and
#' Orsini, 2016). Moderator columns of a subgroup fit are not dose terms and
#' are left out.
#'
#' @keywords internal
#' @noRd
dr_overall_test <- function(x) {
  k <- x$shape$terms
  if (is.null(x$fit) || is.null(k) || k < 1L) {
    return(list(estimable = FALSE, reason = "no dose terms to test"))
  }
  # Under Emax = 0 the ED50 is not identified, so a Wald test on Emax is not
  # a valid test of no association.
  if (x$shape$name %in% c("emax", "hyperbolic_emax")) {
    return(list(estimable = FALSE,
                reason = "ED50 is not identified when there is no association"))
  }
  w <- try(dosresmeta::waldtest(b = coef(x$fit), Sigma = vcov(x$fit),
                                Terms = seq_len(k)), silent = TRUE)
  if (inherits(w, "try-error")) {
    return(list(estimable = FALSE,
                reason = "the engine could not test the dose terms"))
  }
  list(estimable = TRUE,
       chi2 = as.numeric(w$chitest["chi2"]),
       df   = as.integer(w$chitest["df"]),
       p    = as.numeric(w$chitest["P"]))
}

#' Departure from linearity, from the engine's own Wald test
#'
#' With more than one term the nonlinear terms can be tested jointly against
#' zero, which is the test a reviewer means by departure from linearity. It
#' depends on the first basis column being the dose itself, which is why the
#' spline basis is Harrell's and not a natural spline (research decision D1).
#'
#' A one-term fit admits no such test, so it reports the reason instead, exactly
#' as feature 001 does.
#'
#' @keywords internal
#' @noRd
dr_nonlinearity_test <- function(fit, shape, prov = NULL) {
  if (is.null(shape) || shape$terms < 2L) {
    # The feature 001 report, unchanged: the reason, plus how many studies
    # could have informed a test had one been admissible.
    return(list(
      estimable = FALSE,
      reason = if (is.null(shape) || identical(shape$name, "linear")) {
        "a linear fit has one term, so there is nothing to test it against"
      } else {
        paste0("the ", shape$label,
               " fit has one term, so there is nothing to test it against")
      },
      studies_with_three_levels = if (is.null(prov$n_with_three)) 0L else prov$n_with_three,
      studies = if (is.null(prov$dose_levels)) 0L else length(prov$dose_levels)))
  }
  terms_tested <- 2:shape$terms
  # Setting terms to zero leaves a straight line only when the term kept is
  # the dose itself. A fractional polynomial keeps its power-1 term and tests
  # the other; with no power of 1 there is no straight line inside it
  # (Crippa and Orsini, 2016).
  if (identical(shape$name, "fp")) {
    p <- shape$powers
    one <- which(p == 1)
    if (length(one) == 1L || (length(one) == 2L && one[1L] == 1L)) {
      terms_tested <- setdiff(seq_along(p), one[1L])
    } else {
      return(list(
        estimable = FALSE,
        reason = paste0("the fractional polynomial has powers ",
                        paste(p, collapse = ", "), ", none of them 1, so no ",
                        "straight line sits inside it to test against"),
        studies_with_three_levels = if (is.null(prov$n_with_three)) 0L else prov$n_with_three,
        studies = if (is.null(prov$dose_levels)) 0L else length(prov$dose_levels)))
    }
  }
  w <- try(dosresmeta::waldtest(b = coef(fit), Sigma = vcov(fit),
                                Terms = terms_tested), silent = TRUE)
  if (inherits(w, "try-error")) {
    return(list(estimable = FALSE,
                reason = paste0("the engine could not compute the Wald test: ",
                                conditionMessage(attr(w, "condition")))))
  }
  list(estimable = TRUE,
       statistic = as.numeric(w$chitest["chi2"]),
       df        = as.numeric(w$chitest["df"]),
       p         = as.numeric(w$chitest["P"]),
       terms     = terms_tested,
       comparison = paste0("Wald test on the ", length(terms_tested),
                           " nonlinear term",
                           if (length(terms_tested) == 1L) "" else "s",
                           " against the linear fit"))
}

#' Goodness of fit, from the engine
#' @keywords internal
#' @noRd
dr_gof <- function(fit) {
  g <- try(dosresmeta::gof(fit), silent = TRUE)
  if (inherits(g, "try-error") || is.null(g$deviance)) {
    return(list(available = FALSE,
                reason = "the engine returned no goodness-of-fit statistics for this fit"))
  }
  # gof() returns deviance as a list of D, df and p, not a named vector.
  d <- g$deviance
  list(available = TRUE,
       deviance = as.numeric(d$D),
       df       = as.numeric(d$df),
       p        = as.numeric(d$p),
       r2       = as.numeric(g$R2),
       r2adj    = as.numeric(g$R2adj),
       comparison = "deviance of the fitted model against a saturated fit")
}

#' Pull the heterogeneity summary the engine already computes
#'
#' The engine's own `summary()` reports the Cochran Q test and I-squared.
#' easydr reads them rather than computing a competing statistic
#' (research decision D2, constitution Principle V).
#'
#' @keywords internal
#' @noRd
dr_heterogeneity <- function(fit, single_study) {
  if (single_study) {
    return(list(
      estimable = FALSE,
      reason = "one study only, so between-study heterogeneity is not estimable"))
  }
  # qtest is the mixmeta generic; dosresmeta supplies the method for its own fits.
  q <- try(qtest(fit), silent = TRUE)
  if (inherits(q, "try-error") || is.null(q$Q)) {
    return(list(
      estimable = FALSE,
      reason = "the engine returned no heterogeneity test for this fit"))
  }
  Q  <- as.numeric(q$Q)[1]
  df <- as.numeric(q$df)[1]
  p  <- as.numeric(q$pvalue)[1]
  list(estimable = TRUE, Q = Q, df = df, p = p,
       i2 = 100 * max(0, (Q - df) / Q))
}

#' Axis title for a summary measure, in sentence case, then its code
#'
#' One spelling for every figure: "Risk ratio (RR)".
#' @keywords internal
#' @noRd
dr_sm_axis <- function(sm) {
  lab <- dr_sm_label(sm)
  if (identical(lab, sm)) return(sm)
  paste0(toupper(substring(lab, 1, 1)), substring(lab, 2), " (", sm, ")")
}
