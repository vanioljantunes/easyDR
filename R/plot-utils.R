# What every plot in the package needs, and the house style they share.
#
# A dose-response fit has no single effect per study the way a pairwise
# meta-analysis does. What it has, after the two-stage first stage, is one
# coefficient vector per study with its covariance. The forest, the funnel and
# the bubble are all built from those. A one-stage fit never produces them, so
# those plots say so instead of inventing something to draw.
#
# The layout follows easyDTA: ggplot panels composed side by side with
# gridExtra, zebra-striped study rows, an in-data bold header row so column
# titles line up across panels whatever the axis areas do, and a fixed height
# per row so a forest of six studies and one of thirty have the same spacing.

#' One estimate per study, on the scale the model was fitted on
#'
#' For a one-term shape the estimate is the study's own trend per unit of dose,
#' which is what the coefficient already is. For anything with more than one
#' term there is no single trend, so the estimate is the predicted effect at a
#' stated dose against the fit's reference dose, and the dose is reported
#' rather than assumed.
#'
#' The weight is the random-effects inverse-variance weight for the same
#' contrast: the within-study variance plus the between-study variance the fit
#' estimated, both projected onto the contrast. A common-effect fit has a zero
#' between-study term, which is the point of it.
#'
#' @keywords internal
#' @noRd
dr_study_effects <- function(x, at = NULL, what = "this plot",
                             increment = NULL) {
  if (!inherits(x, "easydr_result")) {
    stop("easydr: ", what, " takes a fitted result from easydr().",
         call. = FALSE)
  }
  bi <- x$fit$bi
  Si <- x$fit$Si
  if (is.null(bi) || is.null(Si) || !is.matrix(bi)) {
    stop("easydr: ", what, " needs one estimate per study, and only the ",
         "two-stage first stage produces them. This fit is one-stage, which ",
         "estimates every study inside a single model. Refit with ",
         "proc = \"2stage\" if you want it.", call. = FALSE)
  }

  frame   <- x$frame
  studies <- unique(as.character(frame$studlab))
  ids     <- vapply(studies, function(s)
    frame$id[as.character(frame$studlab) == s][1L], numeric(1))
  xref <- x$reference$curve
  unit <- if (is.null(x$dose_unit)) "dose unit" else x$dose_unit

  # The fit's result.at unless the plot names its own: an increment of dose
  # (one number) or one dose against another (two numbers).
  ct      <- dr_effect_contrast(x, dr_result_at(x, at, increment))
  cvec    <- ct$cvec
  label   <- ct$label
  at_used <- ct$at

  Psi <- x$Psi
  if (is.null(Psi)) Psi <- matrix(0, ncol(bi), ncol(bi))
  Psi  <- as.matrix(Psi)
  tau2 <- as.numeric(cvec %*% Psi %*% t(cvec))

  rows <- lapply(seq_along(studies), function(i) {
    id  <- ids[i]
    sub <- frame[as.character(frame$studlab) == studies[i], , drop = FALSE]
    base <- data.frame(
      study    = studies[i],
      levels   = length(unique(sub$dose)),
      dose_min = min(sub$dose),
      dose_max = max(sub$dose),
      dose_ref = if (any(sub$is_ref)) sub$dose[sub$is_ref][1L] else NA_real_,
      stringsAsFactors = FALSE
    )
    if (is.na(id) || id > nrow(bi)) {
      return(cbind(base, est = NA_real_, se = NA_real_, var_w = NA_real_))
    }
    b  <- as.numeric(bi[id, ])
    V  <- as.matrix(Si[[id]])
    vw <- as.numeric(cvec %*% V %*% t(cvec))
    cbind(base, est = as.numeric(cvec %*% b), se = sqrt(vw), var_w = vw)
  })
  tab <- do.call(rbind, rows)

  zcrit <- stats::qnorm(1 - (1 - x$provenance$level) / 2)
  tab$lb <- tab$est - zcrit * tab$se
  tab$ub <- tab$est + zcrit * tab$se
  w <- 1 / (tab$var_w + max(tau2, 0))
  tab$weight <- 100 * w / sum(w, na.rm = TRUE)
  rownames(tab) <- NULL

  # The pooled value for the same contrast, so the diamond and the squares are
  # answering one question.
  pooled_est <- as.numeric(cvec %*% as.numeric(coef(x$fit)))
  pooled_var <- as.numeric(cvec %*% as.matrix(vcov(x$fit)) %*% t(cvec))
  pooled <- list(est = pooled_est, se = sqrt(pooled_var),
                 lb = pooled_est - zcrit * sqrt(pooled_var),
                 ub = pooled_est + zcrit * sqrt(pooled_var))

  list(table = tab, pooled = pooled, label = label, at = at_used,
       ratio = x$ratio, sm = x$sm, unit = unit, level = x$provenance$level,
       heterogeneity = x$heterogeneity,
       one_term = is.na(at_used))
}

#' The pooled effect for one contrast, from the fitted model alone
#'
#' `dr_study_effects()` needs the per-study coefficients, which a one-stage fit
#' never produces. The curve has to be able to report its own result whatever
#' the pooling stage was, so this reads `coef()` and `vcov()` and nothing else.
#'
#' The default, `"per.unit"`, is the effect of one unit of dose, as in the
#' forest plot: the slope itself for a straight line, and one unit above the
#' reference against the reference for any other shape, because a curve has
#' no single slope. A number reports the predicted effect at that dose against
#' the reference, and the label says which dose it was.
#'
#' @keywords internal
#' @noRd
dr_pooled_at <- function(x, at = NULL, increment = NULL) {
  ct      <- dr_effect_contrast(x, dr_result_at(x, at, increment))
  cvec    <- ct$cvec
  label   <- ct$label
  at_used <- ct$at

  b  <- as.numeric(coef(x$fit))
  V  <- as.matrix(vcov(x$fit))
  est <- as.numeric(cvec %*% b)
  se  <- sqrt(as.numeric(cvec %*% V %*% t(cvec)))
  z   <- stats::qnorm(1 - (1 - x$provenance$level) / 2)
  list(est = est, se = se, lb = est - z * se, ub = est + z * se,
       p = 2 * stats::pnorm(-abs(est / se)), label = label, at = at_used)
}

#' Leave a margin round a range, multiplicatively on a ratio scale
#'
#' A log axis needs a multiplicative margin: adding a constant to a ratio makes
#' the gap at the bottom much larger than the gap at the top.
#'
#' @keywords internal
#' @noRd
dr_pad_range <- function(r, ratio, frac = 0.06) {
  if (!all(is.finite(r))) return(r)
  if (isTRUE(ratio)) {
    lr <- log(r)
    d  <- max(diff(lr), 1e-8) * frac
    return(exp(c(lr[1L] - d, lr[2L] + d)))
  }
  d <- max(diff(r), 1e-8) * frac
  c(r[1L] - d, r[2L] + d)
}

#' Spread the points of one column evenly, the same way every time
#'
#' Random jitter would move the picture between two runs of the same script,
#' which is the last thing a figure in a review should do.
#'
#' @keywords internal
#' @noRd
dr_spread <- function(group, width = 0.26) {
  out <- numeric(length(group))
  for (g in unique(group)) {
    i <- which(group == g)
    out[i] <- if (length(i) == 1L) 0 else seq(-width, width,
                                              length.out = length(i))
  }
  out
}

#' Egger's regression test for small-study effects
#'
#' Regresses each study's standard normal deviate on its precision. A non-zero
#' intercept is the asymmetry: small studies sitting away from the pooled value.
#'
#' The test is for the trend estimates, one per study, which the two-stage
#' first stage produces. It is underpowered below about ten studies, and that
#' is reported alongside rather than left to be remembered.
#'
#' @keywords internal
#' @noRd
dr_egger <- function(est, se, k_warn = 10L) {
  ok  <- is.finite(est) & is.finite(se) & se > 0
  est <- est[ok]
  se  <- se[ok]
  k   <- length(est)
  if (k < 3L) {
    return(list(estimable = FALSE, k = k,
                reason = paste0("Egger's test needs at least 3 studies with a ",
                                "standard error, and ", k, " ",
                                if (k == 1L) "is" else "are", " available")))
  }
  # Every study the same size means there is no small-study contrast, and the
  # precision column is constant: the regression is rank deficient and has no
  # intercept to read. That is a real answer about the data, not a failure.
  if (length(unique(se)) < 2L) {
    return(list(estimable = FALSE, k = k,
                reason = paste0("every study has the same standard error, so ",
                                "there is no contrast between large and small ",
                                "studies for the regression to pick up")))
  }
  m  <- stats::lm(I(est / se) ~ I(1 / se))
  cf <- summary(m)$coefficients
  if (nrow(cf) < 2L || anyNA(cf[, 1L])) {
    return(list(estimable = FALSE, k = k,
                reason = "the precisions do not vary enough to fit the line"))
  }
  list(estimable = TRUE, k = k,
       intercept = cf[1L, 1L], se = cf[1L, 2L],
       t = cf[1L, 3L], df = k - 2L, p = cf[1L, 4L],
       slope = cf[2L, 1L],
       underpowered = k < k_warn, k_warn = k_warn)
}

#' Format a p value the way a results table does
#' @keywords internal
#' @noRd
dr_p <- function(p, digits = 3) {
  if (length(p) != 1L || !is.finite(p)) return("NA")
  if (p < 0.001) return("< 0.001")
  format(round(p, digits), nsmall = digits)
}

#' A p value with its own relational operator
#'
#' `dr_p()` returns "< 0.001" for a small p, so a caller that writes "p = "
#' in front of it produces "p = < 0.001". This writes the whole label.
#'
#' @keywords internal
#' @noRd
dr_p_lab <- function(p, digits = 3) {
  v <- dr_p(p, digits)
  if (startsWith(v, "<")) paste("p", v) else paste("p =", v)
}

#' The theme every panel shares
#'
#' Panels are composed side by side, so they must reserve identical bottom
#' space for the axis ink or the study rows will not line up. A panel with no
#' axis to show draws it in `NA` colour rather than dropping it.
#'
#' @keywords internal
#' @noRd
dr_gg_theme <- function(axis = FALSE, axis_text_size = 8) {
  base <- ggplot2::theme_bw() +
    ggplot2::theme(
      axis.title.y    = ggplot2::element_blank(),
      axis.text.y     = ggplot2::element_blank(),
      axis.ticks.y    = ggplot2::element_blank(),
      panel.grid      = ggplot2::element_blank(),
      panel.border    = ggplot2::element_blank(),
      plot.margin     = ggplot2::margin(t = 5.5, r = 0, b = 2, l = 0),
      legend.position = "none"
    )
  # The axis title reserves its height on every panel, visible only on the one
  # that has an axis. Dropping it on the others makes their panel areas taller
  # and the study rows stop lining up across the figure.
  ink <- if (isTRUE(axis)) "black" else NA
  base + ggplot2::theme(
    axis.text.x  = ggplot2::element_text(colour = ink, size = axis_text_size),
    axis.ticks.x = ggplot2::element_line(colour = ink, linewidth = 0.4),
    axis.line.x  = ggplot2::element_line(colour = ink, linewidth = 0.4),
    axis.title.x = ggplot2::element_text(colour = ink, size = 9,
                                         margin = ggplot2::margin(t = 4)),
    axis.ticks.length = grid::unit(3, "pt"))
}

#' Stripe every other study row, and never a summary row
#' @keywords internal
#' @noRd
dr_zebra <- function(ypos) {
  df <- data.frame(ypos = ypos[seq_along(ypos) %% 2L == 1L])
  ggplot2::geom_rect(
    data = df, inherit.aes = FALSE,
    ggplot2::aes(xmin = -Inf, xmax = Inf,
                 ymin = .data$ypos - 0.5, ymax = .data$ypos + 0.5),
    fill = "grey92")
}

#' Width in characters of the longest line of a header or a cell
#' @keywords internal
#' @noRd
dr_text_chars <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x)]
  if (!length(x)) return(0)
  max(nchar(unlist(strsplit(x, "\n", fixed = TRUE))), 0)
}

#' Break a column label onto two lines when it is wider than its cells
#'
#' A header such as "Dose range (cups/day)" over cells such as "0 to 4.5"
#' made the column three times wider than its numbers. A header longer than
#' every cell is split at the space that leaves the shorter longest line, so
#' the column follows its cells. A header with no space, or one no longer
#' than its cells, is left alone.
#'
#' @keywords internal
#' @noRd
dr_wrap_headers <- function(cols) {
  vapply(seq_along(cols), function(i) {
    h <- names(cols)[i]
    if (grepl("\n", h, fixed = TRUE) ||
        nchar(h) <= dr_text_chars(cols[[i]])) return(h)
    sp <- gregexpr(" ", h, fixed = TRUE)[[1]]
    if (sp[1] < 0) return(h)
    longest <- vapply(sp, function(k)
      max(k - 1L, nchar(h) - k), numeric(1))
    k <- sp[which.min(longest)]
    paste0(substr(h, 1L, k - 1L), "\n", substr(h, k + 1L, nchar(h)))
  }, character(1))
}

#' A panel of text columns, headed in bold
#'
#' Column positions come from character widths, so a long study label cannot
#' push a numeric column off the panel. Numeric columns are right-aligned
#' against their own edge and text columns left-aligned against their start.
#' A header may hold two lines; its width is its longest line. `rule` draws a
#' black line across the whole panel at that height, the line under the
#' column labels.
#'
#' @keywords internal
#' @noRd
dr_text_panel <- function(cols, right, ypos, face, header_y, ylim, zebra,
                          notes = NULL, cell = 3.0, hdr = 3.2, xlab = " ",
                          center = rep(FALSE, length(cols)),
                          header_vjust = 0.5, rule = NULL) {
  w <- vapply(seq_along(cols), function(i)
    max(1.12 * dr_text_chars(names(cols)[i]), dr_text_chars(cols[[i]])) +
      if (right[i]) 1.5 else 2.5, numeric(1))
  # A note wider than the columns widens the panel (see dr_panel_width()).
  # The columns stay packed at their own widths on the left rather than
  # spreading out to fill it.
  room  <- sum(w)
  if (length(notes) > 0L) {
    room <- max(room, max(nchar(vapply(notes, function(n) n$label,
                                       character(1)))) + 2)
  }
  edge  <- cumsum(w) / room
  start <- c(0, utils::head(edge, -1))
  xs    <- ifelse(center, (start + edge) / 2, ifelse(right, edge, start))
  hj    <- ifelse(center, 0.5, ifelse(right, 1, 0))

  cells <- do.call(rbind, lapply(seq_along(cols), function(i) data.frame(
    x = xs[i], ypos = ypos, label = as.character(cols[[i]]), face = face,
    hjust = hj[i], stringsAsFactors = FALSE)))
  cells <- cells[!is.na(cells$label) & cells$label != "", , drop = FALSE]
  heads <- data.frame(x = xs, ypos = header_y, label = names(cols),
                      hjust = hj, stringsAsFactors = FALSE)

  p <- ggplot2::ggplot(cells, ggplot2::aes(y = .data$ypos)) +
    zebra +
    ggplot2::geom_text(ggplot2::aes(x = .data$x, label = .data$label,
                                    fontface = .data$face,
                                    hjust = .data$hjust), size = cell) +
    ggplot2::geom_text(data = heads,
                       ggplot2::aes(x = .data$x, label = .data$label,
                                    hjust = .data$hjust),
                       fontface = "bold", size = hdr, vjust = header_vjust,
                       lineheight = 0.95)
  if (!is.null(rule)) {
    p <- p + ggplot2::annotate("segment", x = -Inf, xend = Inf, y = rule,
                               yend = rule, colour = "black",
                               linewidth = 0.5)
  }
  for (n in notes) {
    p <- p + ggplot2::annotate("text", x = 0, y = n$y, label = n$label,
                               hjust = 0, size = cell)
  }
  p +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = ylim) +
    ggplot2::labs(x = xlab) +
    dr_gg_theme(axis = FALSE)
}

#' Width of a text panel in inches, from the characters it has to hold
#' @keywords internal
#' @noRd
dr_panel_width <- function(cols, per_char = 0.070, min_in = 1.2,
                           notes = NULL, pad = 2) {
  chars <- sum(vapply(seq_along(cols), function(i)
    max(1.12 * dr_text_chars(names(cols)[i]), dr_text_chars(cols[[i]])) + pad,
    numeric(1)))
  # A note is written across the whole panel, so a long one sets the width on
  # its own rather than running off the edge.
  if (length(notes) > 0L) {
    chars <- max(chars, max(nchar(vapply(notes, function(n) n$label,
                                         character(1)))) + 2)
  }
  max(min_in, per_char * chars)
}

#' A bordered statistics table, drawn under a plot
#'
#' easyDTA puts the numbers behind a picture in a bordered table beneath it
#' rather than in a caption, so the figure can be read on its own. This is that
#' table.
#'
#' @keywords internal
#' @noRd
#' Column labels in standard notation for figure tables
#'
#' The data frames keep plain ASCII names (the console print uses them); the
#' figures show the usual notation.
#' @noRd
dr_display_names <- function(x) {
  map <- c("R-squared adj" = "Adjusted R\u00b2", "R-squared" = "R\u00b2",
           "Delta AIC" = "\u0394AIC", "p nonlinearity" = "p non-linearity")
  hit <- x %in% names(map)
  x[hit] <- map[x[hit]]
  x
}

dr_stats_grob <- function(df, base_size = 9, key = NULL, bold_rows = integer(0)) {
  # One table style for every figure: a white ground, bold column labels over
  # a thin rule, light lines between rows, names left and numbers right. A
  # comparison of curves passes `key` (colour and line type per row), which
  # draws the line beside each name so the table is the legend.
  df[] <- lapply(df, function(v) ifelse(is.na(v), "", as.character(v)))
  nr  <- nrow(df)
  nc  <- ncol(df)
  hdr <- dr_display_names(names(df))
  txt_w <- function(x, face) {
    if (!length(x)) return(0)
    max(vapply(x, function(s) dr_measure(grid::convertWidth(
      grid::grobWidth(grid::textGrob(s, gp = grid::gpar(fontsize = base_size,
                                                        fontface = face))),
      "in", valueOnly = TRUE)), numeric(1)))
  }
  col_w <- vapply(seq_len(nc), function(j) {
    max(txt_w(hdr[j], "bold"), txt_w(df[[j]], "bold")) + 0.26
  }, numeric(1))
  key_w  <- if (is.null(key)) numeric(0) else 0.5
  widths <- c(key_w, col_w)
  row_h  <- 1.95 * base_size
  gt <- gtable::gtable(widths = grid::unit(widths, "in"),
                       heights = grid::unit(rep(row_h, nr + 1L), "points"))
  off <- length(key_w)
  ncl <- off + nc
  rule <- function(y, col, lwd) grid::segmentsGrob(
    x0 = grid::unit(0, "npc"), x1 = grid::unit(1, "npc"),
    y0 = grid::unit(y, "npc"), y1 = grid::unit(y, "npc"),
    gp = grid::gpar(col = col, lwd = lwd))
  cell <- function(label, j, face) {
    left <- j == 1L
    grid::textGrob(label,
                   x = if (left) grid::unit(5, "pt") else grid::unit(1, "npc") - grid::unit(7, "pt"),
                   hjust = if (left) 0 else 1,
                   gp = grid::gpar(fontsize = base_size, fontface = face))
  }
  for (j in seq_len(nc)) {
    gt <- gtable::gtable_add_grob(gt, cell(hdr[j], j, "bold"), t = 1, l = off + j,
                                  name = paste0("hd-", j), clip = "off")
  }
  for (i in seq_len(nr)) {
    face <- if (i %in% bold_rows) "bold" else "plain"
    for (j in seq_len(nc)) {
      gt <- gtable::gtable_add_grob(gt, cell(df[[j]][i], j, face), t = i + 1L,
                                    l = off + j, name = paste0("c-", i, "-", j),
                                    clip = "off")
    }
    if (!is.null(key)) {
      seg <- grid::segmentsGrob(
        x0 = grid::unit(0.12, "npc"), x1 = grid::unit(0.88, "npc"),
        y0 = grid::unit(0.5, "npc"), y1 = grid::unit(0.5, "npc"),
        gp = grid::gpar(col = key$colour[i], lty = key$linetype[i], lwd = 2.2,
                        lineend = "butt"))
      gt <- gtable::gtable_add_grob(gt, seg, t = i + 1L, l = 1,
                                    name = paste0("k-", i))
    }
    gt <- gtable::gtable_add_grob(gt, rule(0, "grey85", 0.6), t = i + 1L, l = 1,
                                  r = ncl, name = paste0("r-", i))
  }
  gt <- gtable::gtable_add_grob(gt, rule(0, "black", 0.9), t = 1, l = 1,
                                r = ncl, name = "hd-rule")
  gt <- gtable::gtable_add_grob(gt, rule(1, "grey70", 0.6), t = 1, l = 1,
                                r = ncl, name = "top-rule")
  gt
}

#' How tall a grob actually is, in points
#'
#' Guessing a table's height from its row count gets it wrong as soon as the
#' padding or the font changes, and the band then overlaps the plot above it.
#' The grob knows, so it is asked.
#'
#' The padding is what keeps the last row off the edge of the page. A band
#' measured at exactly the table's own height puts the bottom border on the
#' last pixel of a saved figure, where it reads as a cut-off row.
#'
#' @keywords internal
#' @noRd
dr_grob_height <- function(g, pad = 26) {
  h <- try(grid::convertHeight(sum(g$heights), "points", valueOnly = TRUE),
           silent = TRUE)
  if (inherits(h, "try-error") || !is.finite(h)) h <- 110
  grid::unit(h + pad, "points")
}

#' The pooling stage of a fit, as every figure names it first
#' @keywords internal
#' @noRd
dr_stage_label <- function(x) {
  if (identical(x$provenance$proc, "1stage")) "One-stage" else "Two-stage"
}

#' One-stage fits have no between-study Q, so no figure reports an I2 for them
#' @keywords internal
#' @noRd
dr_one_stage <- function(x) identical(x$provenance$proc, "1stage")

#' The stage line drawn under a figure's title
#' @keywords internal
#' @noRd
dr_stage_grob <- function(x) {
  dr_subtitle_grob(list(list(list(
    text = paste(dr_stage_label(x), "dose\u2013response meta-analysis")))),
    size = 9, col = "grey35")
}

#' Stack a title, a body and an optional footer, and draw them
#'
#' A forest has a fixed height per row, so its composite is centred in the
#' device at exactly the height it needs. Everything else fills the device,
#' which is `body_h = NULL`: the title and footer take their points and the
#' body takes the rest. Mixing the two would push a null unit into the
#' viewport height, and the body then collapses under the footer.
#'
#' @keywords internal
#' @noRd
dr_draw_stack <- function(body, body_h = NULL, title = NULL, footer = NULL,
                          footer_h = NULL, title_size = 12, footer_size = 9,
                          body_w = NULL, title_hjust = 0.5,
                          footer_x = grid::unit(4, "pt"), subtitle = NULL) {
  fill    <- is.null(body_h)
  grobs   <- list(body)
  heights <- list(if (fill) grid::unit(1, "null") else body_h)
  # The subtitle goes on first so the title ends up above it.
  if (!is.null(subtitle)) {
    grobs   <- c(list(subtitle), grobs)
    heights <- c(list(attr(subtitle, "height")), heights)
  }
  if (!is.null(title)) {
    tx <- if (title_hjust == 0) grid::unit(4, "pt") else
      grid::unit(title_hjust, "npc")
    grobs   <- c(list(grid::textGrob(
      title, x = tx, hjust = title_hjust,
      gp = grid::gpar(fontface = "bold", fontsize = title_size))), grobs)
    heights <- c(list(grid::unit(1.9 * title_size, "points")), heights)
  }
  if (!is.null(footer)) {
    if (is.character(footer)) {
      n <- length(strsplit(paste(footer, collapse = "\n"), "\n",
                           fixed = TRUE)[[1]])
      footer <- grid::textGrob(
        paste(footer, collapse = "\n"), x = footer_x,
        y = grid::unit(1, "npc"), hjust = 0, vjust = 1,
        gp = grid::gpar(fontsize = footer_size, lineheight = 1.25))
      if (is.null(footer_h)) {
        footer_h <- grid::unit(1.35 * footer_size * n + 8, "points")
      }
    }
    if (is.null(footer_h)) footer_h <- grid::unit(1, "null")
    grobs   <- c(grobs, list(footer))
    heights <- c(heights, list(footer_h))
  }
  hv <- do.call(grid::unit.c, heights)
  g  <- gridExtra::arrangeGrob(grobs = grobs, ncol = 1, heights = hv)
  grid::grid.newpage()
  # A composite of fixed-width panels is centred at that width rather than
  # stretched across the device, or the value column drifts away from the
  # interval it belongs to on a wide device.
  w <- if (is.null(body_w)) grid::unit(1, "npc") else body_w
  vp <- if (fill) {
    grid::viewport(width = w, height = grid::unit(1, "npc"))
  } else {
    grid::viewport(x = grid::unit(0.5, "npc"), y = grid::unit(0.5, "npc"),
                   just = "centre", width = w, height = Reduce(`+`, heights))
  }
  grid::pushViewport(vp)
  grid::grid.draw(g)
  grid::popViewport()
  invisible(g)
}

#' Axis ticks on the reported scale, for an axis drawn on the model scale
#' @keywords internal
#' @noRd
dr_plot_ticks <- function(lo, hi, ratio) {
  if (!ratio) {
    v <- pretty(c(lo, hi))
    return(list(at = v, labels = format(v)))
  }
  v <- pretty(c(exp(lo), exp(hi)))
  v <- v[v > 0]
  list(at = log(v), labels = format(v))
}

#' One column of the summary table: what a single fit reports
#'
#' The same six quantities whichever fit they come from, so a subgroup level
#' and the overall fit line up row for row in the table under a figure.
#'
#' @keywords internal
#' @noRd
dr_result_column <- function(x, at = NULL, digits = 3) {
  pooled <- dr_pooled_at(x, at)
  back   <- if (x$ratio) exp else identity
  fmt    <- function(v) format(round(back(v), digits), nsmall = digits)
  het    <- x$heterogeneity
  c(fmt(pooled$est),
    paste0(fmt(pooled$lb), " to ", fmt(pooled$ub)),
    dr_p(pooled$p),
    if (isTRUE(het$estimable)) sprintf("%.1f%%", het$i2) else "-",
    if (isTRUE(het$estimable)) {
      sprintf("%.2f (%d), %s", het$Q, het$df, dr_p(het$p))
    } else {
      "not estimable"
    },
    as.character(x$counts$studies))
}

#' Height in inches of the band under a figure
#'
#' The footer text alone when there is no table (`fs` is `NULL`), else the
#' measured height of the stacked text and table from `dr_footer_stack()`.
#'
#' @keywords internal
#' @noRd
dr_footer_in <- function(foot, fs) {
  if (is.null(fs)) (1.35 * 9 * length(foot) + 8) / 72 else dr_height_in(fs$height)
}

#' Footer text with a table under it, as one grob
#'
#' dr_draw_stack() takes a single footer, and a figure that needs both a line
#' of prose and a table needs them stacked before they get there. Two separate
#' bands would each measure themselves and the shorter one would be drawn over.
#'
#' @keywords internal
#' @noRd
dr_footer_stack <- function(text, table_grob, footer_size = 9,
                            text_x = grid::unit(4, "pt")) {
  th <- dr_grob_height(table_grob)
  if (is.null(text)) {
    return(list(grob = table_grob, height = th))
  }
  n  <- length(strsplit(paste(text, collapse = "\n"), "\n", fixed = TRUE)[[1]])
  tx <- grid::textGrob(
    paste(text, collapse = "\n"), x = text_x,
    y = grid::unit(1, "npc"), hjust = 0, vjust = 1,
    gp = grid::gpar(fontsize = footer_size, lineheight = 1.25))
  txh <- grid::unit(1.35 * footer_size * n + 8, "points")
  list(grob = gridExtra::arrangeGrob(grobs = list(tx, table_grob), ncol = 1,
                                     heights = grid::unit.c(txh, th)),
       height = grid::unit.c(txh + th))
}

# ---------------------------------------------------------------------------
# Writing a figure to a file
#
# Every exported plot draws on the current device. Saving one therefore means
# opening a device of the right size first, drawing into it, and closing it.
# The size is the part worth getting right: a device an inch too short cuts
# the last line off the footer, and one three inches too tall prints a band of
# white under the figure. Each plot knows its own pieces, so each one measures
# itself and hands the numbers here.
# ---------------------------------------------------------------------------

#' Measure a grid unit in inches, opening a scratch device if none is open
#'
#' `grid::convertHeight()` needs a device to measure against. A script run
#' with `Rscript` has none, and R would open `Rplots.pdf` in the working
#' directory as a side effect of the measurement. A null PDF device is opened
#' and closed instead, which leaves nothing behind.
#'
#' @keywords internal
#' @noRd
dr_measure <- function(expr) {
  if (is.null(grDevices::dev.list())) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  expr
}

#' Height of a grid unit in inches, or zero when it cannot be measured
#' @keywords internal
#' @noRd
dr_height_in <- function(u) {
  if (is.null(u)) return(0)
  v <- try(dr_measure(grid::convertHeight(u, "in", valueOnly = TRUE)),
           silent = TRUE)
  if (inherits(v, "try-error") || !is.finite(v)) 0 else sum(v)
}

#' Width of a grob in inches, or zero when it cannot be measured
#' @keywords internal
#' @noRd
dr_grob_width_in <- function(g) {
  if (is.null(g) || is.null(g$widths)) return(0)
  v <- try(dr_measure(grid::convertWidth(sum(g$widths), "in",
                                         valueOnly = TRUE)), silent = TRUE)
  if (inherits(v, "try-error") || !is.finite(v)) 0 else v
}

#' Hold a figure size inside the range a page can carry
#'
#' The measured size is what the figure wants. The clamp is what a reader can
#' open: a funnel of three studies would otherwise come out two inches tall,
#' and a leave-one-out of forty studies taller than any screen.
#'
#' @keywords internal
#' @noRd
dr_fig_size <- function(width, height, min.w = 5, max.w = 16,
                        min.h = 3, max.h = 24) {
  if (!is.finite(width))  width  <- 7
  if (!is.finite(height)) height <- 5
  c(width  = min(max(width,  min.w), max.w),
    height = min(max(height, min.h), max.h))
}

#' Validate the file arguments every plot function now takes
#'
#' Returns `NULL` when no file was asked for, which is the signal the plot
#' draws on the current device and nothing is written.
#'
#' @keywords internal
#' @noRd
dr_file_spec <- function(file.name, filetype = c("png", "pdf", "tiff"),
                         path = NULL, width = NULL, height = NULL,
                         res = 300, what = "this plot") {
  if (is.null(file.name) || isFALSE(file.name)) return(NULL)
  if (!is.character(file.name) || length(file.name) != 1L ||
      !nzchar(file.name)) {
    stop("easydr: `file.name` must be a single file name, such as ",
         "file.name = \"forest\". Leave it out to draw on screen.",
         call. = FALSE)
  }
  filetype <- match.arg(tolower(filetype), c("png", "pdf", "tiff"))
  if (is.null(path)) path <- getwd()
  if (!is.character(path) || length(path) != 1L) {
    stop("easydr: `path` must be a single directory.", call. = FALSE)
  }
  if (!dir.exists(path)) {
    stop("easydr: the directory `path` names does not exist: ", path,
         call. = FALSE)
  }
  dr_check_dim(width,  "width")
  dr_check_dim(height, "height")
  ext <- paste0(".", filetype)
  if (!grepl(paste0("\\", ext, "$"), file.name, ignore.case = TRUE)) {
    file.name <- paste0(file.name, ext)
  }
  list(file = file.path(path, file.name), filetype = filetype,
       width = width, height = height, res = res, what = what)
}

#' @keywords internal
#' @noRd
dr_check_dim <- function(v, nm) {
  if (is.null(v)) return(invisible(NULL))
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0) {
    stop("easydr: `", nm, "` must be a single positive number of inches, ",
         "or NULL to let easyDR work it out.", call. = FALSE)
  }
  invisible(NULL)
}

#' Open the device a figure is written to
#'
#' `width` and `height` are what the plot measured for itself. Anything the
#' caller named on the function wins over them, so a reviewer who needs a
#' figure at a journal's exact size can still have it.
#'
#' @keywords internal
#' @noRd
dr_begin_file <- function(spec, width, height) {
  if (is.null(spec)) return(NULL)
  w <- if (is.null(spec$width))  width  else spec$width
  h <- if (is.null(spec$height)) height else spec$height
  switch(spec$filetype,
         png  = grDevices::png(spec$file, width = w, height = h,
                               units = "in", res = spec$res),
         tiff = grDevices::tiff(spec$file, width = w, height = h,
                                units = "in", res = spec$res,
                                compression = "lzw"),
         pdf  = grDevices::pdf(spec$file, width = w, height = h,
                               onefile = FALSE))
  list(spec = spec, width = w, height = h)
}

#' Close the device and say where the figure went
#' @keywords internal
#' @noRd
dr_end_file <- function(con) {
  if (is.null(con)) return(invisible(NULL))
  grDevices::dev.off()
  message("easydr: wrote ", con$spec$file, "  (",
          format(round(con$width, 2)), " x ", format(round(con$height, 2)),
          " inches)")
  invisible(con$spec$file)
}

#' The summary table under a curve, laid out as asked
#'
#' `"horizontal"` puts the quantities across the top as column headers and a
#' fit on each row; `"vertical"` puts them down the first column. A single fit
#' has no level to name, so instead of a column called "Overall" the table is
#' headed by one merged cell, "Summary".
#'
#' @keywords internal
#' @noRd
dr_summary_grob <- function(tab, table = "horizontal", base_size = 9) {
  table <- match.arg(table, c("horizontal", "vertical"))
  single <- ncol(tab) == 2L
  if (identical(table, "horizontal")) {
    m <- as.data.frame(t(as.matrix(tab[, -1L, drop = FALSE])),
                       stringsAsFactors = FALSE)
    names(m) <- tab[[1L]]
    if (!single) m <- cbind(data.frame(` ` = names(tab)[-1L], check.names = FALSE,
                                       stringsAsFactors = FALSE), m)
    rownames(m) <- NULL
    g <- dr_stats_grob(m, base_size)
  } else if (single) {
    tt <- gridExtra::ttheme_minimal(
      base_size = base_size,
      core = list(fg_params = list(hjust = 0.5, x = 0.5),
                  bg_params = list(fill = c("white", "grey97"),
                                   col = "grey60", lwd = 0.6)))
    g <- gridExtra::tableGrob(tab, rows = NULL, cols = NULL, theme = tt)
  } else {
    g <- dr_stats_grob(tab, base_size)
  }
  if (single) g <- dr_table_title(g, "Summary", base_size)
  g
}

#' One header cell across the whole width of a table grob
#' @keywords internal
#' @noRd
dr_table_title <- function(g, text, base_size = 9) {
  h <- grid::unit(base_size * 2, "points")
  g <- gtable::gtable_add_rows(g, h, pos = 0)
  cell <- grid::grobTree(
    grid::rectGrob(gp = grid::gpar(fill = "grey90", col = "grey60", lwd = 0.6)),
    grid::textGrob(text, gp = grid::gpar(fontface = "bold", fontsize = base_size)))
  gtable::gtable_add_grob(g, cell, t = 1, l = 1, r = ncol(g), name = "summary-title")
}

#' The step a per-unit effect is reported for
#'
#' Papers often report per 100 g/day or per 10 units rather than per one. The
#' slope is scaled, so the study weights and the test results do not move.
#'
#' @keywords internal
#' @noRd
dr_check_increment <- function(increment) {
  if (!is.numeric(increment) || length(increment) != 1L ||
      !is.finite(increment) || increment <= 0) {
    stop("easydr: `increment` is one positive number, such as increment = 100 ",
         "for an effect per 100 units of dose.", call. = FALSE)
  }
  invisible(increment)
}

#' Read result.at into what a table reports
#'
#' `overall.per.unit = TRUE` makes `result.at` an increment of dose, one
#' number, 1 by default: the slope times that increment for a straight line,
#' and the reference plus that increment against the reference for any other
#' shape, which is how Crippa's forests report "per 100 g/day". With
#' `overall.per.unit = FALSE`, `result.at` is two doses,
#' `c(numerator, denominator)`, and the effect is the first against the
#' second. `"per.unit"` is kept as a name for an increment of 1.
#'
#' @keywords internal
#' @noRd
dr_check_result_at <- function(result.at, overall.per.unit = TRUE) {
  if (!isTRUE(overall.per.unit) && !isFALSE(overall.per.unit)) {
    stop("easydr: `overall.per.unit` is TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(overall.per.unit)) {
    if (identical(result.at, "per.unit")) result.at <- 1
    if (!is.numeric(result.at) || length(result.at) != 1L ||
        !is.finite(result.at) || result.at <= 0) {
      stop("easydr: with overall.per.unit = TRUE, `result.at` is the increment ",
           "of dose the effect is reported for, one number above zero, such as ",
           "result.at = 1 or result.at = 100.", call. = FALSE)
    }
    return(list(type = "increment", value = as.numeric(result.at)))
  }
  if (!is.numeric(result.at) || length(result.at) != 2L ||
      any(!is.finite(result.at)) || result.at[1L] == result.at[2L]) {
    stop("easydr: with overall.per.unit = FALSE, `result.at` is two different ",
         "doses, c(numerator, denominator), such as result.at = c(3, 0).",
         call. = FALSE)
  }
  list(type = "pair", value = as.numeric(result.at))
}

#' The effect a table or plot reports
#'
#' What the plot asked for, else what the fit was told in easydr(), else an
#' increment of one unit. A plot's own `at` reads like `result.at`: one number
#' is an increment, two numbers are c(numerator, denominator). `increment` is
#' the forest's own step, used with `at = "per.unit"`.
#'
#' @keywords internal
#' @noRd
dr_result_at <- function(x, at = NULL, increment = NULL) {
  if (!is.null(increment)) dr_check_increment(increment)
  if (is.list(at) && !is.null(at$type)) return(at)
  if (is.null(at)) {
    if (!is.null(increment)) return(list(type = "increment", value = increment))
    if (is.list(x) && is.list(x$result_at)) return(x$result_at)
    return(list(type = "increment", value = 1))
  }
  if (identical(at, "per.unit")) {
    return(list(type = "increment", value = if (is.null(increment)) 1 else increment))
  }
  dr_check_result_at(at, overall.per.unit = !(is.numeric(at) && length(at) == 2L))
}

#' The contrast row, label and dose for one result.at
#' @keywords internal
#' @noRd
dr_effect_contrast <- function(x, spec) {
  xref <- x$reference$curve
  unit <- if (is.null(x$dose_unit)) "dose unit" else x$dose_unit
  if (identical(spec$type, "increment")) {
    k <- spec$value
    if (identical(x$shape$name, "linear")) {
      return(list(cvec = matrix(k, nrow = 1L, ncol = 1L),
                  label = dr_label(x$dose_unit, k), at = NA_real_))
    }
    # A curve has no single slope, so its effect is the reference plus the
    # increment against the reference, and it is labelled as that contrast:
    # "per 1 unit increase" would claim a constant step the curve does not have.
    return(list(cvec = dr_contrast(x$shape, xref + k, xref),
                label = paste0("At ", format(xref + k), " ", unit, " vs ",
                               format(xref)),
                at = xref + k))
  }
  num <- spec$value[1L]
  den <- spec$value[2L]
  list(cvec = dr_contrast(x$shape, num, den),
       label = paste0(x$sm, " ", format(num), " vs ", format(den), " ", unit),
       at = num)
}

#' Wrap footer lines so none runs wider than a given width
#'
#' Each line is broken between words, measured at the footer's font size, so
#' the text stays inside the band it is meant to sit in.
#'
#' @keywords internal
#' @noRd
dr_wrap_text <- function(lines, width_cm, size = 9) {
  wide <- function(s) dr_measure(grid::convertWidth(
    grid::grobWidth(grid::textGrob(s, gp = grid::gpar(fontsize = size))),
    "cm", valueOnly = TRUE))
  unlist(lapply(lines, function(line) {
    if (!nzchar(line) || wide(line) <= width_cm) return(line)
    words <- strsplit(line, " ", fixed = TRUE)[[1]]
    out <- character(0)
    cur <- ""
    for (w in words) {
      try_line <- if (nzchar(cur)) paste(cur, w) else w
      if (nzchar(cur) && wide(trimws(try_line)) > width_cm) {
        out <- c(out, trimws(cur))
        cur <- w
      } else {
        cur <- try_line
      }
    }
    c(out, trimws(cur))
  }), use.names = FALSE)
}

#' The summary line under a curve's title, as tokens
#'
#' The effect per increment of dose comes first and in bold red, because it
#' is what the figure is for. Then the reference dose, how many studies and
#' dose comparisons it rests on, and the tests, each as its p value only.
#'
#' @keywords internal
#' @noRd
dr_subtitle_tokens <- function(x, at = NULL, digits = 3, wald = TRUE,
                               deviance = TRUE, side_info = FALSE,
                               subgroup = FALSE, r2adj = FALSE) {
  col  <- dr_result_column(x, at, digits)
  lab  <- dr_pooled_at(x, at)$label
  pv   <- dr_p_lab
  lvl  <- format(100 * x$provenance$level)
  unit <- if (is.null(x$dose_unit)) "" else paste0(" ", x$dose_unit)
  eff  <- paste0(x$sm, " ", col[1L], " (", lvl, "% CI ", col[2L], ", ",
                 if (startsWith(col[3L], "<")) paste("p", col[3L]) else
                   paste("p =", col[3L]), ")")
  het  <- x$heterogeneity
  rest <- c(if (isTRUE(het$estimable))
              sprintf("I\u00b2 = %.1f%%, Q test %s;", het$i2, pv(het$p)))
  if (isTRUE(wald)) {
    nl <- x$nonlinearity
    rest <- c(rest, if (identical(x$shape$name, "linear")) {
      "linearity test not applicable;"
    } else if (!is.null(nl) && isTRUE(nl$estimable)) {
      paste0("linearity ", pv(nl$p), ";")
    } else "linearity test not available;")
  }
  if (isTRUE(deviance)) {
    g <- x$gof
    rest <- c(rest, if (!is.null(g) && !identical(g$available, FALSE) &&
                          !is.null(g$p) && is.finite(g$p)) {
      paste0("deviance ", pv(g$p), ";")
    } else "deviance test not available;")
  }
  # Adjusted R-squared (Discacciati, 2017) reads with the deviance: how much
  # of the variation in the reported effects the curve explains, charged for
  # its number of terms so shapes of different size compare.
  if (isTRUE(r2adj)) {
    g <- x$gof
    rest <- c(rest, if (!is.null(g) && !identical(g$available, FALSE) &&
                          !is.null(g$r2adj) && is.finite(g$r2adj)) {
      paste0("adjusted R\u00b2 = ", formatC(g$r2adj, format = "f", digits = 2), ";")
    } else "adjusted R\u00b2 not available;")
  }
  # A curve drawn by subgroup carries the test for subgroup interaction
  # (Berlin, 1993), the comparison its several lines invite.
  if (isTRUE(subgroup)) {
    t <- x$subgroup$test
    rest <- c(rest, if (!is.null(t) && isTRUE(t$estimable)) {
      paste0("test for subgroup interaction ", pv(t$p), ";")
    } else "test for subgroup interaction not available;")
  }
  # The last clause ends the sentence.
  rest[length(rest)] <- sub(";$", ".", rest[length(rest)])
  # Each clause is kept whole when the line wraps, so a test never splits
  # from its p value.
  # What the curve is and what it rests on. Counts of people and of
  # person-time are different things, so a fit mixing incidence-rate studies
  # with the others reports both rather than adding them up.
  fr   <- x$frame
  # A count in the millions is written short, "4.19M", so the row fits.
  big  <- function(v) if (v >= 1e6) {
    paste0(formatC(v / 1e6, format = "fg", digits = 3), "M")
  } else {
    format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE)
  }
  is_pt <- fr$type %in% "ir"
  sizes <- c(if (any(!is_pt) && all(is.finite(fr$n[!is_pt])))
               paste(big(sum(fr$n[!is_pt])), "participants"),
             if (any(is_pt) && all(is.finite(fr$n[is_pt])))
               paste(big(sum(fr$n[is_pt])), "person-years"))
  nm <- sub(",.*$", "", x$shape$label)
  nm <- paste0(toupper(substring(nm, 1, 1)), substring(nm, 2))
  info <- c(paste0(nm, ";"),
            paste0(x$counts$studies, " studies", if (length(sizes)) ";" else "."),
            if (length(sizes)) paste0(paste(sizes, collapse = ", "), "."))
  # Three rows: the curve and its data, the effect, then the heterogeneity
  # and the tests.
  list(lapply(info, function(w) list(text = w, space = TRUE)),
       list(list(text = paste0(lab, ":"), space = FALSE),
            list(text = eff, strong = TRUE, space = TRUE),
            list(text = ".", space = FALSE)),
       lapply(rest, function(w) list(text = w, space = TRUE)))
}

#' Break subtitle tokens into lines no wider than a width
#'
#' @keywords internal
#' @noRd
dr_subtitle_wrap <- function(groups, width_cm, size = 9.5) {
  # Each group starts on a new line and wraps only if it is wider than the
  # panel. Text is measured on a raster device, the kind the figure is
  # written to: a PDF device reads the same words several percent wider and
  # broke lines that fitted.
  old <- grDevices::dev.cur()
  tf  <- tempfile(fileext = ".png")
  grDevices::png(tf, width = 7, height = 7, units = "in", res = 300)
  on.exit({
    grDevices::dev.off()
    if (old > 1L) grDevices::dev.set(old)
    unlink(tf)
  }, add = TRUE)
  do.call(c, lapply(groups, dr_subtitle_wrap1, width_cm = width_cm,
                    size = size))
}

#' @rdname dr_subtitle_wrap
#' @keywords internal
#' @noRd
dr_subtitle_wrap1 <- function(tokens, width_cm, size = 9.5) {
  wide <- function(txt, strong) dr_measure(grid::convertWidth(grid::grobWidth(
    grid::textGrob(txt, gp = grid::gpar(fontsize = size,
                                        fontface = if (strong) "bold" else "plain"))),
    "cm", valueOnly = TRUE))
  sp <- wide("a a", FALSE) - wide("aa", FALSE)
  lines <- list()
  cur <- list()
  used <- 0
  for (tk in tokens) {
    w <- wide(tk$text, isTRUE(tk$strong)) +
      (if (length(cur) && isTRUE(tk$space)) sp else 0)
    if (length(cur) && used + w > width_cm) {
      lines[[length(lines) + 1L]] <- cur
      cur <- list()
      used <- 0
      tk$space <- FALSE
      w <- wide(tk$text, isTRUE(tk$strong))
    }
    if (!length(cur)) tk$space <- FALSE
    cur[[length(cur) + 1L]] <- tk
    used <- used + w
  }
  if (length(cur)) lines[[length(lines) + 1L]] <- cur
  # Each line becomes runs of plain and strong text, spaces kept inside them.
  lapply(lines, function(ln) {
    runs <- list()
    for (tk in ln) {
      txt <- paste0(if (isTRUE(tk$space)) " " else "", tk$text)
      st  <- isTRUE(tk$strong)
      rl  <- if (is.null(tk$role)) "" else tk$role
      n   <- length(runs)
      if (n && identical(runs[[n]]$strong, st) && identical(runs[[n]]$role, rl)) {
        runs[[n]]$text <- paste0(runs[[n]]$text, txt)
      } else {
        runs[[n + 1L]] <- list(text = txt, strong = st, role = rl)
      }
    }
    runs
  })
}

#' Draw subtitle lines centred, each made of plain and emphasised pieces
#'
#' Each line is drawn twice from one plotmath expression: once in grey with the
#' emphasised piece held as an invisible phantom, once in red with only that
#' piece visible. Both copies share one layout, so the pieces meet exactly.
#'
#' @keywords internal
#' @noRd
dr_subtitle_grob <- function(lines, size = 9.5, col = "black",
                             strong_col = "black") {
  piece <- function(sg, show) {
    e <- if (isTRUE(sg$strong)) bquote(bold(.(sg$text))) else sg$text
    if (show) e else bquote(phantom(.(e)))
  }
  layer <- function(segs, strong) {
    parts <- lapply(segs, function(sg) piece(sg, isTRUE(sg$strong) == strong))
    as.call(c(as.name("paste"), parts))
  }
  lh <- 1.35 * size
  kids <- list()
  for (i in seq_along(lines)) {
    segs <- lines[[i]]
    y <- grid::unit(1, "npc") - grid::unit((i - 0.5) * lh, "points")
    kids[[length(kids) + 1L]] <- grid::textGrob(
      as.expression(layer(segs, FALSE)), x = grid::unit(0.5, "npc"), y = y,
      gp = grid::gpar(fontsize = size, col = col))
    if (any(vapply(segs, function(sg) isTRUE(sg$strong), logical(1)))) {
      kids[[length(kids) + 1L]] <- grid::textGrob(
        as.expression(layer(segs, TRUE)), x = grid::unit(0.5, "npc"), y = y,
        gp = grid::gpar(fontsize = size, col = strong_col))
    }
  }
  g <- grid::gTree(children = do.call(grid::gList, kids))
  attr(g, "height") <- grid::unit(lh * length(lines) + 4, "points")
  g
}

#' The table of effects at chosen doses, under a curve
#'
#' One row per dose, each measured against the reference: the dose, the
#' effect, its interval and its p value. With subgroups drawn, one column per
#' level and the overall fit, each cell the effect with its interval.
#'
#' @keywords internal
#' @noRd
dr_dose_table <- function(x, doses, digits = 3, use_sub = FALSE) {
  xref <- x$reference$curve
  unit <- if (is.null(x$dose_unit)) "Dose" else paste0("Dose (", x$dose_unit, ")")
  cell <- function(f, d) dr_result_column(f, list(type = "pair",
                                                  value = c(d, xref)), digits)
  if (!isTRUE(use_sub)) {
    rows <- lapply(doses, function(d) cell(x, d)[1:3])
    out <- data.frame(dr_num_lab(signif(doses, 4)),
                      vapply(rows, `[`, character(1), 1L),
                      vapply(rows, `[`, character(1), 2L),
                      vapply(rows, `[`, character(1), 3L),
                      check.names = FALSE, stringsAsFactors = FALSE)
    names(out) <- c(unit, x$sm, paste0(format(100 * x$provenance$level),
                                       "% CI"), "p value")
    return(out)
  }
  out <- data.frame(dr_num_lab(signif(doses, 4)), check.names = FALSE,
                    stringsAsFactors = FALSE)
  names(out) <- unit
  fits <- c(x$subgroup$fits, list(Overall = x))
  for (lv in names(fits)) {
    f <- fits[[lv]]
    out[[lv]] <- if (is.null(f)) "not fitted" else vapply(doses, function(d) {
      v <- cell(f, d)
      paste0(v[1L], " (", v[2L], ")")
    }, character(1))
  }
  out
}
