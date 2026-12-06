#' Funnel plot with a test for small-study effects
#'
#' @description
#' Each study's dose-response trend against its standard error, with the pooled
#' value, the pseudo confidence regions shaded the way `metafor::funnel()`
#' shades them, and Egger's regression test for asymmetry printed in a table
#' underneath.
#'
#' @section Why Egger and not Deeks:
#' Deeks' funnel plot asymmetry test belongs to diagnostic test accuracy,
#' where the effective sample size rather than the standard error is the
#' sensible horizontal axis. It does not apply here. A dose-response review
#' has one trend estimate per study with a standard error, which is the
#' setting Egger wrote his regression for: regress each study's standard
#' normal deviate on its precision and read the intercept.
#'
#' @section What asymmetry is and is not:
#' A funnel plot asks whether small studies sit away from the pooled value. It
#' cannot say why. Publication bias produces that pattern, and so do real
#' differences between small and large studies, poorer methods in the smaller
#' ones, and chance. Below about ten studies the test has little power and a
#' null result means almost nothing. The figure prints that warning.
#'
#' @section One funnel per dose:
#' A curve has no single trend, so the funnel is drawn once per dose, each
#' panel the studies' own contrasts at that dose against the reference, side
#' by side above one table. By default the doses are the ones [easydr()]
#' reports, on the 25th, 50th and 75th percentiles of the doses above the
#' reference; `at` names others.
#'
#' A study enters a dose only when that dose lies inside its own dose range.
#' Beyond its highest dose a study's curve is an extrapolation, and its
#' standard error grows without limit, which would stretch the funnel and
#' hide every other study. Egger's test needs `min.studies` studies (10 by
#' default); a dose with fewer is drawn but not tested, and the note under
#' the table says which.
#'
#' @param x a fitted result from [easydr()].
#' @param at the doses to draw a funnel for, each against the reference, such
#'   as `at = c(2, 4, 6)`. `NULL` (the default) uses the doses the fit
#'   reports.
#' @param main plot title. `NULL` writes one; `FALSE` draws none.
#' @param xlab,ylab axis labels. `NULL` writes them from the fit.
#' @param levels the significance contours to shade, as percentages,
#'   outermost first.
#' @param shade fill colours for those regions, outermost first. The default
#'   greys get lighter outwards and stay pale, so the innermost region does
#'   not swamp the points.
#' @param labels `TRUE` writes the study labels beside the points.
#' @param digits digits for the table under the plot.
#' @param min.studies the fewest studies a dose needs for Egger's test, 10 by
#'   default (Sterne, 2011).
#' @param ref.shape `TRUE`, the default, gives each study's reference dose its
#'   own point shape, as [easydr_curve()] does.
#'
#' @return Invisibly, a list with `table`, one row per dose: the dose, the
#'   number of studies inside their range, and Egger's intercept, standard
#'   error, `t` and `p` where tested; `egger`, the full test per dose;
#'   `studies`, the plotted points per dose; and the drawn `grob`.
#'
#' @references
#' Egger M, Davey Smith G, Schneider M, Minder C (1997). Bias in meta-analysis
#' detected by a simple, graphical test. BMJ 315, 629-634.
#'
#' Sterne JAC, Sutton AJ, Ioannidis JPA, et al. (2011). Recommendations for
#' examining and interpreting funnel plot asymmetry in meta-analyses of
#' randomised controlled trials. BMJ 343, d4002.
#'
#' Viechtbauer W (2010). Conducting meta-analyses in R with the metafor
#' package. Journal of Statistical Software 36(3), 1-48.
#'
#' @examples
#' easydr.object <- easydr(alcohol_cancer, sm = "RR", shape = "linear",
#'                         dose.unit = "g/day")
#' f <- easydr_funnel(easydr.object, min.studies = 5)
#' f$table
#'
#' @param filetype the format a saved figure is written in: `"png"` (the
#'   default), `"pdf"` or `"tiff"`. Only used when `file.name` is given.
#' @param path the directory to write the figure into. `NULL` is the working
#'   directory.
#' @param file.name the name of the file to write. `NULL`, the default, draws
#'   on the current device and writes nothing. The extension is added when it
#'   is missing.
#' @param width,height the size of the saved figure in inches. `NULL` lets
#'   easyDR measure the figure and choose a size that fits it.
#' @export
easydr_funnel <- function(x, at = NULL, main = NULL, xlab = NULL, ylab = NULL,
                          levels = c(99, 95, 90),
                          shade = c("grey96", "grey90", "grey83"),
                          labels = FALSE, digits = 4, min.studies = 10L,
                          ref.shape = TRUE,
                          filetype = c("png", "pdf", "tiff"),
                          path = NULL, file.name = NULL,
                          width = NULL, height = NULL) {
  dr_require_single(x, "easydr_funnel()")
  if (length(levels) != length(shade)) {
    stop("easydr: `levels` and `shade` must have the same length; got ",
         length(levels), " and ", length(shade), ".", call. = FALSE)
  }
  xref <- x$reference$curve
  unit <- if (is.null(x$dose_unit)) "dose unit" else x$dose_unit
  doses <- if (is.null(at)) {
    x$predicted$dose[!x$predicted$is_ref]
  } else {
    if (!is.numeric(at) || !length(at) || anyNA(at)) {
      stop("easydr: `at` takes the doses to draw a funnel for, such as ",
           "at = c(2, 4, 6).", call. = FALSE)
    }
    sort(unique(as.numeric(at)))
  }
  doses <- doses[doses != xref]
  if (!length(doses)) {
    stop("easydr: no dose other than the reference ", xref, " to draw a ",
         "funnel for.", call. = FALSE)
  }
  panel_lab <- function(d) paste0(dr_num_lab(d), " vs ", dr_num_lab(xref), " ", unit)

  # Each dose: every study's own contrast against the reference, kept only
  # where the dose lies inside that study's range (no extrapolation).
  per <- lapply(doses, function(d) {
    e   <- dr_study_effects(x, c(d, xref), what = "a funnel plot")
    t   <- e$table
    inr <- !is.na(t$est) & !is.na(t$se) & t$se > 0 &
      t$dose_min <= d & t$dose_max >= d
    k   <- sum(inr)
    eg  <- if (k >= min.studies) dr_egger(t$est[inr], t$se[inr]) else
      list(estimable = FALSE, k = k,
           reason = paste0("fewer than ", min.studies, " studies"))
    class(eg) <- "easydr_egger"
    list(dose = d, panel = panel_lab(d), pts = t[inr, , drop = FALSE],
         ctr = e$pooled$est, ratio = e$ratio, eg = eg)
  })
  ratio  <- per[[1L]]$ratio
  panels <- vapply(per, `[[`, character(1), "panel")

  pts <- do.call(rbind, lapply(per, function(q) {
    if (!nrow(q$pts)) return(NULL)
    data.frame(panel = q$panel, est = q$pts$est, se = q$pts$se,
               study = q$pts$study, ref = q$pts$dose_ref,
               stringsAsFactors = FALSE)
  }))
  if (is.null(pts) || !nrow(pts)) {
    stop("easydr: no study reaches any of the doses ",
         paste(dr_num_lab(doses), collapse = ", "), ", so there is nothing ",
         "to plot.", call. = FALSE)
  }
  pts$panel <- factor(pts$panel, levels = panels)

  # The shaded wedges of each panel, widest first so the narrower ones draw
  # over them: the region a study of that precision would fall in under the
  # pooled value at that dose, which is what metafor::funnel() shades.
  ord <- order(levels, decreasing = TRUE)
  wedges <- do.call(rbind, lapply(per, function(q) {
    se_max <- if (nrow(q$pts)) max(q$pts$se) * 1.12 else 1
    do.call(rbind, lapply(ord, function(i) {
      z <- stats::qnorm(1 - (1 - levels[i] / 100) / 2)
      data.frame(panel = q$panel,
                 xx = c(q$ctr, q$ctr - z * se_max, q$ctr + z * se_max),
                 yy = c(0, se_max, se_max),
                 grp = paste(q$panel, levels[i]),
                 lev = factor(levels[i], levels = levels[ord]),
                 stringsAsFactors = FALSE)
    }))
  }))
  wedges$panel <- factor(wedges$panel, levels = panels)
  # Groups draw in level order, so keep the widest-first order they were built in.
  wedges$grp <- factor(wedges$grp, levels = unique(wedges$grp))
  ctrs <- data.frame(panel = factor(panels, levels = panels),
                     ctr = vapply(per, `[[`, numeric(1), "ctr"))
  fills <- stats::setNames(shade[ord], as.character(levels[ord]))
  brk   <- as.character(sort(levels))

  # Study points shaped by reference dose, as on the curve, when they differ.
  ref_shapes <- c(21L, 22L, 24L, 23L, 25L, 8L)
  ref_lv <- sort(unique(pts$ref[!is.na(pts$ref)]))
  by_ref <- isTRUE(ref.shape) && length(ref_lv) > 1L &&
    length(ref_lv) <= length(ref_shapes)
  pts$ref_lab <- factor(dr_num_lab(pts$ref), levels = dr_num_lab(ref_lv))

  if (is.null(main)) main <- "Contour-enhanced funnel plot"
  if (identical(main, FALSE)) main <- NULL
  if (is.null(xlab)) xlab <- paste0("Effect estimate (", x$sm, ")")
  if (is.null(ylab)) ylab <- "Standard error"
  brk_fun <- function(lim) dr_plot_ticks(lim[1L], lim[2L], ratio)$at
  lab_fun <- function(b) if (ratio) format(signif(exp(b), 3)) else format(signif(b, 3))

  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(data = wedges,
                          ggplot2::aes(x = .data$xx, y = .data$yy,
                                       fill = .data$lev, group = .data$grp),
                          colour = "grey60", linewidth = 0.25) +
    ggplot2::scale_fill_manual(values = fills, breaks = brk,
                               labels = paste0(brk, "%"),
                               name = "Significance contours") +
    ggplot2::geom_vline(data = ctrs, ggplot2::aes(xintercept = .data$ctr),
                        linetype = "dashed", colour = "black", linewidth = 0.45)
  p <- if (by_ref) {
    p + ggplot2::geom_point(data = pts,
                            ggplot2::aes(x = .data$est, y = .data$se,
                                         shape = .data$ref_lab),
                            fill = "white", colour = "black", size = 2.1,
                            stroke = 0.6) +
      ggplot2::scale_shape_manual(
        values = stats::setNames(ref_shapes[seq_along(ref_lv)], dr_num_lab(ref_lv)),
        name = paste0("Study reference dose (", unit, ")"))
  } else {
    p + ggplot2::geom_point(data = pts,
                            ggplot2::aes(x = .data$est, y = .data$se),
                            shape = 24L, fill = "white", colour = "black",
                            size = 2.1, stroke = 0.6)
  }
  if (isTRUE(labels)) {
    p <- p + ggplot2::geom_text(
      data = pts, ggplot2::aes(x = .data$est, y = .data$se, label = .data$study),
      vjust = -0.9, size = 2.4, colour = "grey25")
  }
  p <- p +
    ggplot2::facet_wrap(~panel, nrow = 1L, scales = "free") +
    ggplot2::scale_x_continuous(breaks = brk_fun, labels = lab_fun) +
    ggplot2::scale_y_reverse() +
    ggplot2::labs(x = xlab, y = ylab) +
    ggplot2::guides(fill = ggplot2::guide_legend(
      order = 1, override.aes = list(colour = "grey60", linewidth = 0.25))) +
    ggplot2::theme_bw(base_family = "sans") +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(colour = "grey93",
                                                            linewidth = 0.3),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.border = ggplot2::element_rect(colour = "grey70",
                                                        fill = NA,
                                                        linewidth = 0.4),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", size = 8.5,
                                                      colour = "grey15"),
                   axis.ticks = ggplot2::element_line(colour = "grey70",
                                                      linewidth = 0.3),
                   axis.text = ggplot2::element_text(colour = "grey35",
                                                     size = 7.5),
                   axis.title = ggplot2::element_text(colour = "grey15",
                                                      size = 8.5),
                   legend.position = "top",
                   legend.direction = "horizontal",
                   legend.justification = "left",
                   legend.location = "plot",
                   legend.margin = ggplot2::margin(0, 0, 2, 10),
                   legend.box.spacing = grid::unit(4, "pt"),
                   legend.key.size = grid::unit(10, "pt"),
                   legend.text = ggplot2::element_text(
                     size = 8, margin = ggplot2::margin(l = 3, r = 8)),
                   legend.title = ggplot2::element_text(
                     size = 7.5, face = "bold", margin = ggplot2::margin(r = 10)),
                   plot.margin = ggplot2::margin(6, 10, 2, 6))

  # One row per dose, in the curve table's style; the number of studies is
  # the second column because it decides whether the test ran at all.
  fmt <- function(v, d = digits) dr_minus(format(round(v, d), nsmall = d))
  rows <- lapply(per, function(q) {
    eg <- q$eg
    if (isTRUE(eg$estimable)) {
      c(as.character(eg$k), fmt(eg$intercept),
        format(round(eg$se, digits), nsmall = digits), fmt(eg$t, 2), dr_p(eg$p))
    } else {
      c(as.character(eg$k), "", "", "", "not tested")
    }
  })
  dt <- data.frame(dr_num_lab(doses), do.call(rbind, rows),
                   check.names = FALSE, stringsAsFactors = FALSE)
  names(dt) <- c(paste0("Dose (", unit, ")"), "Studies", "Egger intercept",
                 "Standard error", "t statistic", "p value")
  tab_g <- dr_curve_table_grob(
    dt, title = "Egger's regression test by dose",
    note = paste0("Compared with ", dr_num_lab(xref), " ", unit))

  untested <- vapply(per, function(q) !isTRUE(q$eg$estimable), logical(1))
  why <- c(
    paste0("A study counts at a dose only when that dose lies inside its own ",
           "dose range; past its highest dose its curve would be extrapolated."),
    if (any(untested)) paste0(
      "Egger's test needs ", min.studies, " or more studies, so ",
      paste(paste0(dr_num_lab(doses[untested]), " ", unit, " (",
                   vapply(per[untested], function(q) q$eg$k, numeric(1)),
                   " studies)"), collapse = ", "),
      if (sum(untested) == 1L) " is" else " are", " drawn but not tested."),
    "Asymmetry may have causes other than publication bias.")

  # The figure is as wide as the table under it, and never narrower than the
  # panels need to stay readable.
  tab_w <- if (!is.null(attr(tab_g, "natural_in"))) attr(tab_g, "natural_in") else
    dr_grob_width_in(tab_g) + 0.5
  w_in  <- max(7.0, tab_w, 2.5 * length(doses) + 0.8)
  why   <- unlist(lapply(why, strwrap, width = max(40L, floor(w_in / 0.068))))
  tab_h <- dr_grob_height(tab_g, pad = 6)
  why_h <- grid::unit(1.25 * 8 * length(why) + 10, "points")
  # The table first, the note under it.
  foot  <- gridExtra::arrangeGrob(grobs = list(tab_g, grid::textGrob(
    paste(why, collapse = "\n"), x = grid::unit(0.22, "in"),
    y = grid::unit(1, "npc"), hjust = 0, vjust = 1,
    gp = grid::gpar(fontsize = 8, lineheight = 1.25, col = "grey30"))),
    ncol = 1, heights = grid::unit.c(tab_h, why_h))
  foot_h <- tab_h + why_h

  n_studies <- length(unique(as.character(x$frame$studlab)))
  hdr <- dr_funnel_header(main, paste0(dr_stage_label(x), " \u00b7 ",
                                       n_studies, " studies"), "")
  spec <- dr_file_spec(file.name, filetype, path, width, height,
                       what = "easydr_funnel()")
  size <- dr_fig_size(w_in, 3.2 + dr_height_in(attr(hdr, "height")) + 0.3 +
                        dr_height_in(foot_h) + 0.2)
  con  <- dr_begin_file(spec, size[["width"]], size[["height"]])
  on.exit(dr_end_file(con), add = TRUE)

  g <- dr_draw_stack(p, NULL, title = NULL, footer = foot, footer_h = foot_h,
                     subtitle = hdr)

  num <- function(f) vapply(per, function(q) if (isTRUE(q$eg$estimable)) q$eg[[f]] else NA_real_,
                            numeric(1))
  out_tab <- data.frame(dose = doses,
                        studies = vapply(per, function(q) q$eg$k, numeric(1)),
                        intercept = num("intercept"), se = num("se"),
                        t = num("t"), p = num("p"), tested = !untested)
  invisible(list(table = out_tab,
                 egger = stats::setNames(lapply(per, `[[`, "eg"), panels),
                 studies = stats::setNames(lapply(per, `[[`, "pts"), panels),
                 at = doses, grob = g))
}

#' Egger's test as the table under the funnel
#'
#' The shared table style (bold labels over a thin rule, light row lines) with
#' the test's name as a plain bold caption in place of a grey header cell.
#'
#' @keywords internal
#' @noRd
dr_funnel_table <- function(stats_df, table = "horizontal", base_size = 9) {
  table <- match.arg(table, c("horizontal", "vertical"))
  if (identical(table, "horizontal")) {
    m <- as.data.frame(t(stats_df$Value), stringsAsFactors = FALSE)
    names(m) <- stats_df$Statistic
  } else {
    m <- stats_df
  }
  g <- dr_stats_grob(m, base_size)
  # The rule above the column labels would double the separator drawn across
  # the whole footer, so it goes.
  keep <- g$layout$name != "top-rule"
  g$grobs  <- g$grobs[keep]
  g$layout <- g$layout[keep, , drop = FALSE]
  g <- gtable::gtable_add_rows(g, grid::unit(2.1 * base_size, "points"),
                               pos = 0)
  gtable::gtable_add_grob(
    g, grid::textGrob("Egger\u2019s regression test", x = grid::unit(5, "pt"),
                      hjust = 0,
                      gp = grid::gpar(fontsize = base_size + 1,
                                      fontface = "bold")),
    t = 1, l = 1, r = ncol(g), name = "egger-title", clip = "off")
}

#' The footer band: a light rule across the figure, the table just under it
#' @keywords internal
#' @noRd
dr_funnel_footer <- function(tab_g, gap = 4, pad = 8) {
  th <- grid::convertHeight(sum(tab_g$heights), "points", valueOnly = TRUE)
  tab_g$vp <- grid::viewport(x = grid::unit(6, "pt"),
                             y = grid::unit(1, "npc") - grid::unit(gap, "pt"),
                             just = c("left", "top"), width = sum(tab_g$widths),
                             height = grid::unit(th, "points"))
  rule <- grid::segmentsGrob(
    x0 = grid::unit(6, "pt"), x1 = grid::unit(1, "npc") - grid::unit(10, "pt"),
    y0 = grid::unit(1, "npc"), y1 = grid::unit(1, "npc"),
    gp = grid::gpar(col = "grey75", lwd = 0.6))
  g <- grid::grobTree(rule, tab_g, name = "egger-footer")
  attr(g, "height") <- grid::unit(th + gap + pad, "points")
  g
}


#' A negative number with a true minus sign
#' @keywords internal
#' @noRd
dr_minus <- function(v) sub("^-", "\u2212", v)

#' The funnel's header: title on the left, a count on the right, a grey line
#' under them
#'
#' @keywords internal
#' @noRd
dr_funnel_header <- function(title, badge, sub, margin = grid::unit(0.22, "in")) {
  kids <- list()
  ty <- grid::unit(1, "npc") - grid::unit(13, "pt")
  if (!is.null(title)) {
    kids <- c(kids, list(grid::textGrob(
      title, x = margin, y = ty, hjust = 0,
      gp = grid::gpar(fontsize = 12.5, fontface = "bold", col = "grey10"))))
  }
  if (length(badge) && nzchar(badge)) {
    tw <- grid::grobWidth(grid::textGrob(badge, gp = grid::gpar(fontsize = 7.5)))
    bw <- tw + grid::unit(16, "pt")
    bx <- grid::unit(1, "npc") - margin
    kids <- c(kids, list(
      grid::roundrectGrob(x = bx, y = ty, width = bw, height = grid::unit(15, "pt"),
                          just = c("right", "centre"), r = grid::unit(7.5, "pt"),
                          gp = grid::gpar(fill = "grey97", col = "grey80",
                                          lwd = 0.6)),
      grid::textGrob(badge, x = bx - grid::unit(8, "pt"), y = ty, hjust = 1,
                     gp = grid::gpar(fontsize = 7.5, col = "grey35"))))
  }
  kids <- c(kids, list(grid::textGrob(
    sub, x = margin, y = grid::unit(1, "npc") - grid::unit(32, "pt"),
    hjust = 0, gp = grid::gpar(fontsize = 7.5, col = "grey40"))))
  g <- grid::gTree(children = do.call(grid::gList, kids))
  attr(g, "height") <- grid::unit(42, "points")
  g
}

#' Egger's test under the funnel: a heading row, then one box of cells, each
#' a small grey label over its value in bold
#'
#' @keywords internal
#' @noRd
dr_egger_cards <- function(stats_df, margin = grid::unit(0.22, "in")) {
  n   <- nrow(stats_df)
  x0  <- margin
  w   <- grid::unit(1, "npc") - 2 * margin
  top <- 12
  hd  <- 18
  gap <- 6
  bh  <- 46
  rule <- grid::segmentsGrob(
    x0 = x0, x1 = x0 + w, y0 = grid::unit(1, "npc"), y1 = grid::unit(1, "npc"),
    gp = grid::gpar(col = "grey85", lwd = 0.6))
  hy <- grid::unit(1, "npc") - grid::unit(top + hd / 2, "pt")
  head <- grid::textGrob("Egger\u2019s regression test", x = x0, y = hy,
                         hjust = 0, gp = grid::gpar(fontsize = 8.5,
                                                    fontface = "bold",
                                                    col = "grey10"))
  side <- grid::textGrob("Test of funnel plot asymmetry", x = x0 + w, y = hy,
                         hjust = 1, gp = grid::gpar(fontsize = 7,
                                                    col = "grey45"))
  btop <- grid::unit(1, "npc") - grid::unit(top + hd + gap, "pt")
  box <- grid::roundrectGrob(x = x0, y = btop, width = w,
                             height = grid::unit(bh, "pt"),
                             just = c("left", "top"), r = grid::unit(5, "pt"),
                             gp = grid::gpar(fill = "white", col = "grey82",
                                             lwd = 0.7))
  kids <- list(rule, head, side, box)
  for (i in seq_len(n)) {
    cx <- x0 + w * ((i - 0.5) / n)
    kids <- c(kids, list(
      grid::textGrob(stats_df$Statistic[i], x = cx,
                     y = btop - grid::unit(14, "pt"),
                     gp = grid::gpar(fontsize = 6.5, col = "grey40")),
      grid::textGrob(stats_df$Value[i], x = cx,
                     y = btop - grid::unit(32, "pt"),
                     gp = grid::gpar(fontsize = 10.5, fontface = "bold",
                                     col = "grey10"))))
    if (i < n) {
      sx <- x0 + w * (i / n)
      kids <- c(kids, list(grid::segmentsGrob(
        x0 = sx, x1 = sx, y0 = btop, y1 = btop - grid::unit(bh, "pt"),
        gp = grid::gpar(col = "grey88", lwd = 0.6))))
    }
  }
  g <- grid::gTree(children = do.call(grid::gList, kids), name = "egger-footer")
  attr(g, "height") <- grid::unit(top + hd + gap + bh + 8, "points")
  g
}
