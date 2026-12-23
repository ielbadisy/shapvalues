
<!-- README.md is generated from README.Rmd. Please edit that file -->

# shapvalues <img src="man/figures/logo.png" align="right" height="139" alt="shapvalues hex logo: a star anise fruit" />

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

`shapvalues` computes Shapley additive explanations (SHAP) for the
predictions of any supervised model through a single prediction
callback. It covers regression, binary and multiclass classification,
and right-censored survival analysis with time-dependent attributions.

The sampling (permutation) estimator is used: every coalition prediction
is issued in **large blocks** that are built and reduced in C++. Exact
values (`method = "exact"`) and pairwise interaction values are
available. Alongside the familiar plots, the package ships three
opinionated multivariate views and one colour system with selectable
styles.

## Installation

``` r
# install.packages("pak")
pak::pak("ielbadisy/shapvalues")
```

## Quick start

``` r
library(shapvalues)

fit <- lm(mpg ~ ., data = mtcars)
sv  <- shapvalues(fit, X = mtcars[, -1], bg = mtcars[, -1])
sv
#> <shapvalues>
#>   task     : regression
#>   method   : permutation (nsim = 64, 32 background rows)
#>   explained: 32 obs x 10 features
#>   top features by mean|SHAP|:
#>     wt                   2.713
#>     disp                 1.451
#>     am                   1.216
#>     hp                   1.213
#>     qsec                 1.13
```

Local accuracy holds exactly for the Monte Carlo estimate:

``` r
max(abs(rowSums(sv$phi) + sv$baseline - sv$prediction[, 1]))
#> [1] 5.329071e-15
```

## A larger model for the gallery

The plots below use a random forest on the Boston housing data (506
tracts, 13 features).

``` r
data(Boston, package = "MASS")
rf  <- ranger::ranger(medv ~ ., data = Boston, num.trees = 400)
pf  <- function(object, newdata) predict(object, newdata)$predictions
svb <- shapvalues(rf, X = Boston[, -14], bg = Boston[, -14],
                  pred_fun = pf, bg_size = 50)
```

## Standard plots

``` r
plot(svb, type = "beeswarm")
```

<img src="man/figures/README-beeswarm-1.png" alt="" width="100%" />

``` r
plot(svb, type = "importance")
```

<img src="man/figures/README-importance-1.png" alt="" width="100%" />

``` r
plot(svb, type = "waterfall", row = 1)
```

<img src="man/figures/README-waterfall-1.png" alt="" width="100%" />

``` r
plot(svb, type = "dependence", feature = "rm", colour_by = "lstat")
```

<img src="man/figures/README-dependence-1.png" alt="" width="100%" />

## Pairwise interaction values

``` r
svi <- shapvalues(lm(mpg ~ wt * hp + disp + drat + qsec, data = mtcars),
                  mtcars[, c("wt", "hp", "disp", "drat", "qsec")],
                  mtcars[, c("wt", "hp", "disp", "drat", "qsec")],
                  interactions = TRUE)
plot(svi, type = "interaction", feature = "wt", interact = "hp")
```

<img src="man/figures/README-interaction-1.png" alt="" width="100%" />

## Survival: SurvSHAP(t)

``` r
library(survival)
cox <- coxph(Surv(time, status) ~ age + karno + celltype, data = veteran, x = TRUE)
pf  <- function(object, newdata, times) {
  s <- summary(survfit(object, newdata = newdata), times = times, extend = TRUE)$surv
  t(matrix(s, nrow = length(times)))
}
svs <- shapvalues(cox, veteran[, c("age", "karno", "celltype")],
                  veteran[, c("age", "karno", "celltype")], pred_fun = pf,
                  times = c(30, 90, 180, 270, 365), task = "survival", bg_size = 50)
plot(svs, type = "surv", row = 1)
```

<img src="man/figures/README-survival-1.png" alt="" width="100%" />

## Multivariate attribution views

These summarise the whole attribution vector of each observation rather
than marginalising one feature at a time.

**Compass**: each observation sits where its `|SHAP|` mass points;
distance from the centre is the explanation concentration `EC` in
`[0, 1]`.

``` r
plot(svb, type = "compass")
```

<img src="man/figures/README-compass-1.png" alt="" width="100%" />

**Fingerprint**: a radial `|SHAP|` signature, here one per k-means
cluster of the SHAP profiles.

``` r
plot(svb, type = "fingerprint", k = 4)
```

<img src="man/figures/README-fingerprint-1.png" alt="" width="100%" />

**Pathway**: an alluvial of the top-ranked contributors: node = feature,
flow width = observations, flow colour = the sign of the dominant
contribution.

``` r
plot(svb, type = "pathway", rank = 3)
```

<img src="man/figures/README-pathway-1.png" alt="" width="100%" />

## One colour system, selectable styles

Every plot draws from `svstyle()`: the package’s own diverging pair, or
a `viridisLite` map.

``` r
plot(svb, type = "beeswarm", max_features = 6, title = "style = \"shapvalues\"")
plot(svb, type = "beeswarm", max_features = 6, title = "style = \"plasma\"", style = "plasma")
```

<img src="man/figures/README-styles-1.png" alt="" width="50%" /><img src="man/figures/README-styles-2.png" alt="" width="50%" />

## Speed and accuracy

With the default `nsim`, twice the number of background rows, SHAP
values are exact for models with interactions up to order two. A larger
`nsim` reduces the error for other models, and `method = "exact"`
removes it when there are few features.

We compared packages on three models (gradient boosting, a neural
network, and a parametric survival model) with 100 background rows and
one thread:

- With 10 and 14 features, `nsim = 800` reached similar or lower error
  than the default settings of `kernelshap`, which took about 2 to 11
  times as long.
- For survival curves of a boosted Cox model, `nsim = 3200` gave
  slightly higher error than `kernelshap`, which took about 5 to 7 times
  as long. With `nsim = 6400` the error was lower in most data sets, and
  `kernelshap` took about 3 times as long.
- With 6 and 8 features, exact values took about the same time in both
  packages.
- For tree ensembles, `treeshap` was faster, if path-dependent values
  are acceptable.
- The rows to predict are scored in blocks (`max_rows`), whose size does
  not depend on the number of explained rows. For 1,000 explained rows
  and one output, the extra memory was 37 MB, against 22 to 26 MB for
  `kernelshap`.
