test_that("xmax reports an interior nadir only with evidence of non-linearity", {
  path <- testthat::test_path("..", "..", "book", "data", "easydr-data.xlsx")
  skip_if_not(file.exists(path))
  d <- as.data.frame(readxl::read_excel(path, sheet = "Larsson_2011"))
  fit <- easydr(d, sm = "RR", shape = "rcs", knots = c(0.25, 0.5, 0.75),
                dose.unit = "cups/day")
  xm <- dr_xmax(fit)
  expect_true(xm$ok)
  expect_identical(xm$kind, "nadir")
  expect_true(xm$dose > min(d$dose) && xm$dose < max(d$dose))

  tab <- easydr_table(fit, xmax = TRUE)
  expect_equal(attr(tab, "xmax"), xm$dose)
  expect_identical(tab[["Turning point"]][tab[[1L]] == xm$dose], "nadir")
  # Off by default: the table is unchanged.
  expect_null(easydr_table(fit)[["Turning point"]])

  lin <- easydr(d, sm = "RR", shape = "linear", dose.unit = "cups/day")
  expect_message(out <- easydr_table(lin, xmax = TRUE), "x_max is not evaluated")
  expect_null(out[["Turning point"]])
})

test_that("xmax refuses a non-significant Wald test", {
  fit <- list(nonlinearity = list(estimable = TRUE, p = 0.2))
  expect_match(dr_xmax(fit)$note, "p >= 0.05")
  # Wald p = 0.06 on the bundled data.
  cvd <- easydr(alcohol_cvd, sm = "OR", shape = "rcs", dose.unit = "g/day")
  expect_message(easydr_table(cvd, xmax = TRUE), "p >= 0.05")
})

test_that("xmax refuses an extremum on the edge of the observed doses", {
  # Wald p = 0.04, but the spline only rises: the maximum is the top dose.
  fit <- easydr(alcohol_cancer, sm = "RR", shape = "rcs", dose.unit = "g/day")
  expect_lt(fit$nonlinearity$p, 0.05)
  expect_match(dr_xmax(fit)$note, "monotonic")
})
