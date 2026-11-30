# easyDR

Dose-response meta-analysis in R, one call per analysis.

easyDR is a front end for **{dosresmeta}** (Crippa and Orsini, 2016). Every
estimate comes from dosresmeta. easyDR adds one call per analysis, checks that
stop a table from being misread, and figures ready for a paper.

The free book teaches the method end to end:
**[vanioljantunes.github.io/easyDR](https://vanioljantunes.github.io/easyDR/)**.
This page is a short version of its Chapter 4, with the same data and code.

Sponsored by [Meta-Analysis Academy](https://metaanalysisacademy.com).

## Install

```r
# install.packages("remotes")
remotes::install_github("vanioljantunes/easyDR")
library(easyDR)
```

## Data

One Excel workbook, one sheet per analysis, one row per dose category of each
study. The example workbook is in [`book/data/easydr-data.xlsx`](book/data/easydr-data.xlsx).

| Column | Holds |
|:---|:---|
| `studlab` | Study name and year. Rows that share it are one study. |
| `type` | Design: `cc` case-control, `ci` cumulative incidence, `ir` incidence rate. |
| `dose` | Dose assigned to the category. |
| `event`, `n` | Cases and total per category (person-time for `ir`). |
| `TE`, `lower`, `upper` | Reported effect and 95% CI, as printed, not logged. |
| `mean`, `sd` | Continuous outcome per category, with its `n`. |
| any other | A study feature for subgroups, such as `nordic`. |

The reference row has `TE = 1`, empty `lower` and `upper`, and its `n`. No
column marks it; easyDR finds it from that pattern.

```r
library(readxl)

myfile <- tempfile(fileext = ".xlsx")
download.file("https://github.com/vanioljantunes/easyDR/raw/main/book/data/easydr-data.xlsx",
              myfile, mode = "wb")

sheet_names <- excel_sheets(myfile)
ma <- lapply(sheet_names, function(x) as.data.frame(read_excel(myfile, sheet = x)))
names(ma) <- sheet_names
```

The examples use `ma$Larsson_2011`: 16 prospective studies of coffee and
stroke (Larsson and Orsini, 2011).

## Fit and draw the curve

```r
easydr.object <- easydr(data             = ma$Larsson_2011,
                        sm               = "RR",
                        shape            = "rcs",
                        knots            = c(0.25, 0.50, 0.75),
                        dose.unit        = "cups/day")

easydr_curve(easydr.object,
             main   = "Coffee and stroke",
             result = TRUE,
             xmax   = TRUE)

easydr.object   # the numbers behind the figure
```

![Coffee and stroke as a restricted cubic spline, with its 95% CI, the effect at 1, 3 and 4.88 cups a day and xmax at 3.56](man/figures/curve.png)

The arguments that matter most:

* `sm`: `"RR"`, `"OR"`, `"MD"` or `"SMD"`. Decides which columns are read and
  how the covariance is rebuilt.
* `shape`: no default. easyDR will not choose the model for you.
* `knots`: percentiles of the doses. Default `c(0.10, 0.50, 0.90)`.
* `proc`: `"2stage"` (default) or `"1stage"`, which keeps studies with only
  two dose levels.
* `result.at`: the doses reported. Left out, the table shows the doses on the
  25th, 50th and 75th percentiles of the doses above the reference, and
  one-number plots (forest, leave-one-out) use the middle one against the
  reference. `overall.per.unit = TRUE` reports per unit of dose instead.
* `xmax = TRUE` (in `easydr_curve()` and `easydr_table()`): adds xmax, the
  dose where the curve turns, to the table, only when the Wald test for non-linearity has p < 0.05
  and the turning point lies inside the observed doses (Crippa and Orsini,
  2016).

Every figure function also takes `file.name`, `path` and `filetype`
(`"png"`, `"pdf"` or `"tiff"`) to write the figure to a file.

## Shapes

| `shape` | Terms | Doses per study | Fit it when |
|:---|:---|:---|:---|
| `"linear"` | 1 | 2 | the effect changes at a constant rate per unit |
| `"log"` | 1 | 2 | equal multiples of dose matter, not equal steps |
| `"fp"` | 1 or 2 | 2 or 3 | the shape should come from a defined family |
| `"rcs"` | 2 | 3 | a bend is expected, position unknown |
| `"quadratic"` | 2 | 3 | one turning point, such as a J shape |
| `"cubic"` | 3 | 4 | two turning points, and the data has the levels |
| `"hyperbolic_emax"` | 1 + ED50 | 3 | the effect rises to a ceiling, steepness fixed at 1 |
| `"emax"` | 1 + steepness | 4 | the same, steepness estimated |

`shape` takes a vector, so several shapes fit in one call:

```r
easydr.objects <- easydr(data      = ma$Larsson_2011,
                         sm        = "RR",
                         shape     = c("linear", "log", "quadratic", "cubic", "rcs", "fp"),
                         dose.unit = "cups/day")

easydr_curve(easydr.objects, mult.curves = TRUE)
```

![Six shapes fitted to the same 16 studies, on shared axes](man/figures/six-shapes.png)

## Choose a shape

Compare candidate shapes by AIC on a one-stage maximum likelihood fit:

```r
easydr_compare_shapes(easydr.object,
                      shapes = c("linear", "quadratic", "rcs", "fp", "hyperbolic_emax"))
```

![Candidate shapes overlaid on one panel, with the comparison table ranked by AIC](man/figures/compare.png)

Check where along the dose range each curve misses. Keep a shape if the
points sit around zero at every dose; change it if a run of points sits on one
side.

```r
easydr_residual(easydr.object, shapes = c("rcs", "quadratic", "linear"))
```

![Decorrelated residuals of the spline, the quadratic and the straight line](man/figures/residual.png)

Check what the knot placement was worth. Curves that lie together mean the
result is the data; curves that fan apart mean it is the knots.

```r
easydr_knot_sensitivity(easydr.object,
                        percentiles = c(0.1, 0.25, 0.5, 0.75, 0.9),
                        nknots      = 3,
                        result      = FALSE)
```

![The spline at all ten three-knot combinations](man/figures/knots.png)

## Heterogeneity

Leave one out: is one study carrying the result?

```r
easydr_loo(easydr.object, digits = 3, position = "top")
```

![The spline refitted once per omitted study, against the full fit](man/figures/loo.png)

Subgroups: name one column.

```r
easydr.object.nordic <- easydr(data      = ma$Larsson_2011,
                               sm        = "RR",
                               shape     = "linear",
                               dose.unit = "cups/day",
                               subgroup  = "nordic")

easydr_curve(easydr.object.nordic,
             main = "Nordic countries or elsewhere")
```

![One straight line per region, with the results by subgroup](man/figures/subgroup.png)

## Forest plot

```r
easydr.object.forest <- easydr(data             = ma$Larsson_2011,
                               sm               = "RR",
                               shape            = "linear",
                               dose.unit        = "cups/day")

easydr_forest(easydr.object.forest, main = FALSE)
```

![Forest plot of the 16 studies, each at 3 vs 0 cups/day](man/figures/forest.png)

Add `subgroup = "nordic"` to `easydr()` and `subgroup = TRUE` to
`easydr_forest()` for subtotals by level:

![The same forest plot by region, with subtotals and tests](man/figures/forest-subgroup.png)

## Small-study effects

One funnel per dose. A study counts at a dose only when that dose lies
inside its own dose range, and Egger's test runs only with 10 or more studies.

```r
easydr_funnel(easydr.object)
```

![One funnel per dose with Egger's test per dose](man/figures/funnel.png)

## Table for the paper

The effect at the default doses, or at the ones the protocol names with `doses = c(2, 4, 6)`:

```r
easydr_table(easydr.object,
             main = "Coffee and stroke",
             gof  = TRUE)
```

## References

Crippa A, Orsini N (2016). Multivariate dose-response meta-analysis: the
dosresmeta R package. *Journal of Statistical Software* 72(1), 1-15.

Crippa A, Discacciati A, Bottai M, Spiegelman D, Orsini N (2019). One-stage
dose-response meta-analysis for aggregated data. *Statistical Methods in
Medical Research* 28(5), 1579-1596.

Discacciati A, Crippa A, Orsini N (2017). Goodness of fit tools for
dose-response meta-analysis of binary outcomes. *Research Synthesis Methods*
8(2), 149-160.

Greenland S, Longnecker MP (1992). Methods for trend estimation from
summarized dose-response data, with applications to meta-analysis. *American
Journal of Epidemiology* 135(11), 1301-1309.

Larsson SC, Orsini N (2011). Coffee consumption and risk of stroke: a
dose-response meta-analysis of prospective studies. *American Journal of
Epidemiology* 174(9), 993-1001.

Egger M, Davey Smith G, Schneider M, Minder C (1997). Bias in meta-analysis
detected by a simple, graphical test. *BMJ* 315(7109), 629-634.

Full bibliography: [`book/references.bib`](book/references.bib).

## License

GPL-2 for the code in `R/`, `man/` and `tests/` (see [`LICENSE`](LICENSE)),
because easyDR imports dosresmeta, which is GPL-2. CC BY-NC-SA 4.0 for the
book text, figures and examples in `book/` (see [`LICENSE-text.md`](LICENSE-text.md)).

The figures on this page come from the code above, run on the example
workbook. Questions and corrections:
[issues](https://github.com/vanioljantunes/easyDR/issues).
