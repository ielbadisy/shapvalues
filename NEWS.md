# shapvalues 0.2.0

Accuracy

* When `nsim` is a multiple of twice the number of background rows and `antithetic = TRUE`, a
  permutation and its reverse share their background row. SHAP values are then exact for models with
  interactions up to order two, and more accurate for other models, at no extra cost.
* `nsim` defaults to this setting (it was 50).
* New `method = "exact"`: all subsets of the features, without sampling error, for few features.

Speed and memory

* The background rows and the explained rows are predicted once, not once per permutation.
* Permutations and the rows to predict are built in C++.
* Explained rows are processed in blocks of at most `max_rows` rows (new argument), so the
  memory for rows to predict no longer grows with the number of explained rows. Interaction values
  are also computed in blocks of this size.
* `nthreads` applies to the call only. Before, it changed the setting of the R session.

These changes modify sampled SHAP values for a given `seed`.

Other changes

* The returned object has a `bg_size` element, the number of background rows used, and `print()` shows it.
* `shapvalues()` stops with a clear message when the prediction function returns the wrong number of
  rows. Before, it read outside the predictions (bug fix).
* `ranger` classification forests without `probability = TRUE` and survival forests without `pred_fun`
  now stop with a clear message. The former were explained as a regression on class codes (bug fix).
* The built-in function for `xgb.Booster` keeps rows with missing values (bug fix).
* The README reports an updated comparison with other packages. The old benchmark in `inst/benchmarks/` is removed.

# shapvalues 0.1.6

* `svtable()` failed with "conflicting types" when the explained data mixed integer and double
  columns; feature values are now always stored as double (bug fix).

# shapvalues 0.1.5

* `plot(type = "waterfall")` labelled rows "151 = height" (value before feature); they now read
  "height = 151" (bug fix).
* `plot(type = "waterfall")` printed tiny contributions as "+0" / "-0". Labels now use decimals that
  follow the plot span (at least 2), and values that would round to zero keep one significant digit,
  e.g. "-0.002" (bug fix). SHAP values unchanged.

# shapvalues 0.1.4

* `plot()` no longer prints inside the method: it returns the `ggplot` object (printed when not
  assigned), so knitr no longer draws twice and `+ labs()` or other layers apply to what is drawn
  (bug fix).
* `plot()` gains `subtitle` and `caption` arguments (default `NULL`, none drawn); `title` is passed
  on as before.
* The compass view no longer adds an automatic subtitle.
* The default `"shapvalues"` style now uses the colour-blind-safe Okabe-Ito blue (#0072B2) and
  vermillion (#D55E00) pair and the Okabe-Ito qualitative set, shared with the author's other
  packages. Plot look only; SHAP values are unchanged.

# shapvalues 0.1.3

* Exported functions are renamed to glued lowercase. The old names remain as deprecated wrappers for one release.

| Old | New |
|---|---|
| `sv_concentration()` | `svconcentration()` |
| `sv_importance_table()` | `svimportancetable()` |
| `sv_palette()` | `svpalette()` |
| `sv_style()` | `svstyle()` |
| `sv_table()` | `svtable()` |
| `theme_shapvalues()` | `themeshapvalues()` |

* `README.Rmd` now calls the plots through `plot(x, type = ...)` (the `sv_*` plot functions are not exported) and `README.md` is re-knit.

# shapvalues 0.1.2

* `sv$phi` is always a matrix (`n_obs x n_feature`) for single-output models,
  also when one row is explained (it used to collapse to a vector).
* Internal table operations use 'basetable' (row binding, the
  observation-feature merge in `sv_table()`, and the pathway counts in
  `sv_pathway()`). Values are unchanged.
* `sv_table()` rows for multi-output models (classification, survival) now
  follow a fixed order: observation, then feature, then output. Before, the
  output order within an observation-feature pair was arbitrary.

# shapvalues 0.1.1

* `theme_shapvalues()` is exported. Every `sv_*` plot returns a plain `ggplot`
  object, so you can re-theme it with any `ggplot2::theme_*()` via `+`.
* New multivariate attribution views:
  - `sv_compass()` places each observation where its attribution mass points;
    distance from the centre is the explanation concentration index `EC`.
  - `sv_concentration()` returns the compass numbers (`cx`, `cy`, `ec`,
    `angle`, `dominant`, `total_abs`), optionally over feature groups.
  - `sv_fingerprint()` draws a radial `|SHAP|` signature per observation or per
    k-means cluster of the SHAP profiles.
  - `sv_pathway()` is an alluvial of the top-`rank` contributors (node =
    feature, flow width = observations, flow colour = dominant SHAP sign);
    needs the `ggalluvial` package.
* One colour system for every plot, with selectable styles. `sv_style()` sets
  the active style; `sv_palette()` shows the colours. The default `"shapvalues"`
  style is the package's own diverging pair; the others are the `viridisLite`
  maps `"viridis"`, `"magma"`, `"inferno"`, `"plasma"`, `"cividis"`. Each plot
  also takes a `style =` argument.
* New: pairwise SHAP interaction values. `shapvalues(..., interactions = TRUE)`
  returns an `n x n_feature x n_feature` array in `$interactions` (the halved,
  symmetrised Grabisch-Roubens index; each row sums to the SHAP value).
  Single-output models only. Plot with `sv_interaction()`.
* Removed `sv_force()`. Use `sv_waterfall()` for a single-instance breakdown.
* `sv_waterfall()` restyled to match the Python `shap` waterfall: `value =
  feature` y-axis labels, value labels inside wide arrows / outside narrow
  ones, `+0` / `-0` for near-zero contributions, value axis at the bottom.

* Reworked the plot layer to match the Python `shap` library: white ground, no
  gridlines or panel border, light-grey axis lines only, the shap blue-to-red
  colour map (`#008bfb` to `#ff0d57`), and a slim unframed colour bar.
* `sv_beeswarm()` uses a deterministic centre-out swarm offset (no random
  jitter) with dashed per-feature row separators and the "SHAP value (impact on
  model output)" axis label.
* `sv_waterfall()` is now the shap waterfall: fat red/blue arrows, `E[f(x)]`
  and `f(x)` annotations, top axis, dashed connectors.
* `sv_force()` is the shap additive force layout (red features push above the
  baseline, blue pull back, blocks meet at the prediction).
* Every `sv_*` plot gains a `title` argument (default `NULL`);
  `sv_dependence()` gains `smooth` for a loess trend line and reports its y
  axis as "SHAP value for <feature>".
* Fixed `sv_dependence(colour_by = ...)`: the `colour` aesthetic was being
  silently overridden, so points rendered monochrome with no colour bar. The
  interaction colouring and colour bar now display, with smaller points to
  reduce overplotting.
* `sv_waterfall()` bars are now crisp triangle-tipped rectangles (the blob
  arrowheads are gone), near-zero contributions label as `0.00` rather than
  `-0.00`, and the connector lines line up.
* `sv_force()` rebuilt with interlocking arrow blocks, a lower default
  `max_features` (5), greedy non-overlapping labels, and `feature = value`
  sublabels only on the dominant block of each side, so labels no longer
  collide.

# shapvalues 0.1.0

* First release.
* `shapvalues()`: model-agnostic sampling (permutation) SHAP via a single
  batched prediction call, with the marginal-contribution reduction in
  parallel C++ (`RcppParallel`).
* Regression, binary and multiclass classification, and right-censored
  survival (time-dependent SHAP) tasks, auto-detected from a probe prediction.
* Plots: `sv_beeswarm()`, `sv_importance()`, `sv_waterfall()`, `sv_force()`,
  `sv_dependence()`, `sv_surv()`, plus `plot()` / native `ggplot2`.
* Tables: `sv_table()`, `sv_importance_table()`, `as.data.frame()`.
* `inst/benchmarks/bench-shapvalues.R`: reproducible comparison against
  `kernelshap`, `fastshap`, `iml` and `treeshap` (runtime, accuracy vs exact,
  convergence, thread scaling), with precomputed results and figures.
