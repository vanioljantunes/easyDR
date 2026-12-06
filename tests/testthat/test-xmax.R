test_that("xmax reports an interior turning point only with evidence of non-linearity", {
  path <- testthat::test_path("..", "..", "book", "data", "easydr-data.xlsx")
  skip_if_not(file.exists(path))
  skip_if_not_installed("readxl")
  d <- as.data.frame(readxl::read_excel(path, sheet = "Larsson_2011"))
  fit <- easydr(d, sm = "RR", shape = "rcs", knots = c(0.25, 0.5, 0.75),
                dose.unit = "cups/day")
  xm <- dr_xmax(fit)
  expect_true(xm$ok)
  expect_true(xm$dose > min(d$dose) && xm$dose < max(d$dose))

  tab <- easydr_table(fit, xmax = TRUE)
  expect_equal(attr(tab, "xmax"), xm$dose)
  expect_identical(tab[[1L]][tab[["xmax"]]], xm$dose)
  # Off by default: the table is unchanged.
  expect_null(easydr_table(fit)[["xmax"]])

  lin <- easydr(d, sm = "RR", shape = "linear", dose.unit = "cups/day")
  expect_message(out <- easydr_table(lin, xmax = TRUE), "x_max is not evaluated")
  expect_null(out[["xmax"]])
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

test_that("the overall association test matches the linear slope and skips Emax", {
  path <- testthat::test_path("..", "..", "book", "data", "easydr-data.xlsx")
  skip_if_not(file.exists(path))
  skip_if_not_installed("readxl")
  d <- as.data.frame(readxl::read_excel(path, sheet = "Larsson_2011"))
  lin <- easydr(d, sm = "RR", shape = "linear", dose.unit = "cups/day")
  ov <- dr_overall_test(lin)
  expect_true(ov$estimable)
  expect_equal(ov$df, 1L)
  # One term: the overall test is the slope's own test.
  expect_equal(ov$p, dr_pooled_at(lin, list(type = "increment", value = 1))$p,
               tolerance = 1e-6)
  rcs <- easydr(d, sm = "RR", shape = "rcs", dose.unit = "cups/day")
  expect_equal(dr_overall_test(rcs)$df, 2L)
  em <- suppressMessages(easydr(d, sm = "RR", shape = "emax", dose.unit = "cups/day"))
  expect_false(dr_overall_test(em)$estimable)
})

test_that("the subgroup table compares every level at the overall's doses", {
  path <- testthat::test_path("..", "..", "book", "data", "easydr-data.xlsx")
  skip_if_not(file.exists(path))
  skip_if_not_installed("readxl")
  d <- as.data.frame(readxl::read_excel(path, sheet = "Larsson_2011"))
  fs <- easydr(d, sm = "RR", shape = "rcs", knots = c(0.25, 0.5, 0.75),
               dose.unit = "cups/day", subgroup = "nordic")
  tab <- dr_subgroup_summary(fs, digits = 2)
  for (lv in names(fs$subgroup$fits)) {
    want <- easydr_table(fs$subgroup$fits[[lv]], doses = 3)
    got  <- as.numeric(sub(" .*", "", tab[[lv]][1L]))
    expect_equal(got, want[[2L]][want[[1L]] == 3], tolerance = 0.006)
  }
})
