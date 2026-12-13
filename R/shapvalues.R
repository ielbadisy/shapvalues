#' Compute SHAP values
#'
#' Sampling (permutation) estimator of Shapley additive explanations for the
#' predictions of any supervised model, or exact values by enumeration. Rows are
#' scored in large blocks, built and reduced in C++.
#'
#' Each permutation is paired with one background row. The values target the
#' interventional (marginal) SHAP values with respect to the sampled background.
#' Three choices of `nsim` matter. `B` is the number of background rows actually used,
#' the smaller of `bg_size` and `nrow(bg)`; `print()` shows it.
#' \itemize{
#'   \item `nsim < B`: a cheap approximation. Only part of the background is used.
#'   \item `nsim` a multiple of `B`: every background row is used equally often.
#'     Values are exact for additive models. An odd `nsim`
#'     is rounded up when `antithetic = TRUE`, so for odd `B` use `2 * B`.
#'   \item `nsim` a multiple of `2 * B`, with `antithetic = TRUE`: each permutation
#'     and its reverse also share their background row. Values are exact for models
#'     with interactions up to order two, and the error is much lower for others.
#' }
#' Additivity and interactions refer to the scale returned by the prediction function.
#' A logistic regression without interactions is additive on the log-odds scale, not on
#' the probability scale.
#'
#' The background rows and the explained rows are predicted once, so one explained row costs
#' about `nsim * (p - 1)` predictions for `p` features, or `nsim * p` when `features` leaves out
#' some columns.
#'
#' @param object A fitted model, or a function. If a function is supplied it is
#'   used directly as the prediction callback (see `pred_fun`) and `X` becomes
#'   its first data argument.
#' @param X Data frame (or matrix) of rows to explain.
#' @param bg Background data frame used to marginalise absent features. Defaults
#'   to `X` (a random subsample of size `bg_size` is taken).
#' @param pred_fun Prediction callback with signature `function(object, newdata)`
#'   returning either a numeric vector (regression / single score), or a numeric
#'   matrix with one column per class (classification) or per time point
#'   (survival). If `NULL`, a callback is chosen from the class of `object`
#'   (`lm`, `glm`, `ranger`, `xgb.Booster`) or falls back to `stats::predict`.
#'   It must be deterministic, and the prediction of a row must not depend on the other rows
#'   of `newdata`.
#' @param features Character vector of columns in `X` to attribute. Defaults to
#'   all columns of `X`. For survival (`times` or `task` set), columns named `time`,
#'   `status`, `event`, or `Surv` are left out.
#' @param nsim Number of random feature permutations per explained row. `NULL` (default)
#'   uses twice the number of background rows, see Details. Larger multiples of it reduce
#'   the error further, for example four times this value.
#' @param method `"permutation"` samples feature orders. `"exact"` evaluates all subsets of the
#'   features over all background rows, without sampling error. Its cost doubles with each
#'   feature, so it suits up to about 10 features (at most 16). It ignores `nsim`, except for
#'   `interactions`, which are always sampled.
#' @param task One of `"auto"`, `"regression"`, `"classification"`,
#'   `"survival"`. `"auto"` inspects a probe prediction and the `times`
#'   argument.
#' @param times Numeric vector of evaluation times. Required for, and only used
#'   by, `task = "survival"`; forwarded to `pred_fun` as `times = times`.
#' @param bg_size Number of background rows to sample from `bg`. All rows are used
#'   when `bg` has fewer.
#' @param antithetic If `TRUE`, permutations are drawn in reversed pairs to
#'   reduce variance (`nsim` is rounded up to an even number). A pair shares its
#'   background row when `nsim` is a multiple of twice the number of background rows used.
#' @param interactions If `TRUE`, also estimate the pairwise SHAP interaction
#'   matrix (one `n_feature x n_feature` matrix per explained row, stored in
#'   `$interactions`). Single-output models only; costs `O(n_feature^2)` more
#'   predictions.
#' @param nthreads Number of C++ threads for the reduction, a small part of the run time. `NULL` uses the
#'   'RcppParallel' default.
#' @param seed Optional integer seed for permutation and background sampling.
#' @param verbose If `TRUE`, report the number of rows scored and timing.
#' @param max_rows Target for the number of rows passed to the prediction function at once.
#'   A block holds at least one explained row (for `method = "exact"`, one pair of an
#'   explained and a background row), and is larger than `max_rows` when that unit needs more rows:
#'   `nsim * (p - 1)` rows, or `2^p - 2`. It limits the memory used for
#'   the rows to predict and does not change the results.
#'
#' @return An object of class `"shapvalues"`: a list with
#'   \item{phi}{numeric array `n_obs x n_feature x n_output` of attributions
#'     (a `n_obs x n_feature` matrix, also for a single row, when `n_output == 1`).}
#'   \item{baseline}{length-`n_output` vector, the mean prediction over the background rows. Rows are
#'     weighted by their number of uses when `nsim` is not a multiple of the number of rows.}
#'   \item{prediction}{`n_obs x n_output` matrix of model predictions for `X`.}
#'   \item{feature_values}{the explained rows, `X[, features]`.}
#'   \item{bg_size}{number of background rows used.}
#'   \item{features, task, method, outputs, times}{metadata.}
#'
#' @references Strumbelj, E. and Kononenko, I. (2014). Explaining prediction
#'   models and individual predictions with feature contributions.
#'   \emph{Knowledge and Information Systems} 41(3), 647-665.
#'   \doi{10.1007/s10115-013-0679-x}
#'
#' @examples
#' fit <- lm(mpg ~ ., data = mtcars)
#' sv <- shapvalues(fit, X = mtcars[1:5, -1], bg = mtcars[, -1], nsim = 20,
#'                  nthreads = 2)
#' sv
#'
#' @export
shapvalues <- function(object, X, bg = NULL, pred_fun = NULL, features = NULL,
                       nsim = NULL, method = c("permutation", "exact"),
                       task = c("auto", "regression", "classification", "survival"),
                       times = NULL, bg_size = 100L, antithetic = TRUE,
                       interactions = FALSE, nthreads = NULL, seed = NULL,
                       verbose = FALSE, max_rows = 8192L) {
  method <- match.arg(method)
  task <- match.arg(task)
  if (is.function(object)) {
    if (is.null(pred_fun)) pred_fun <- object
    object <- NULL
  }
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
    set.seed(seed)
    if (!is.null(old_seed)) on.exit(assign(".Random.seed", old_seed, .GlobalEnv), add = TRUE)
  }
  threads <- if (is.null(nthreads)) -1L else max(1L, as.integer(nthreads))

  X <- .sv_as_df(X)
  pf <- .sv_resolve_pred_fun(object, pred_fun)

  if (is.null(features)) features <- .sv_default_features(X, task, times)
  .sv_check_features(features, X)

  if (is.null(bg)) bg <- X else bg <- .sv_as_df(bg)
  bg <- .sv_align_bg(bg, X)
  bg_size <- min(as.integer(bg_size), nrow(bg))
  bg <- bg[sample.int(nrow(bg), bg_size), , drop = FALSE]

  nsim <- if (is.null(nsim)) 2L * nrow(bg) else as.integer(nsim)
  if (nsim < 1L) stop("`nsim` must be >= 1.", call. = FALSE)
  if (antithetic && nsim %% 2L == 1L) nsim <- nsim + 1L
  exact <- method == "exact"
  if (exact && length(features) > 16L)
    stop("`method = \"exact\"` allows at most 16 features.", call. = FALSE)

  n_obs <- nrow(X)
  p <- length(features)
  ## One background row per permutation, and the same nsim rows for every explained
  ## observation, so the baseline is common and sum_f phi[i, f] + baseline equals
  ## prediction[i] exactly. See .sv_bg_rows().
  bg_idx <- if (exact) seq_len(nrow(bg)) else .sv_bg_rows(nrow(bg), nsim, antithetic)
  used <- sort(unique(bg_idx)); bg_row <- match(bg_idx, used) - 1L

  predict1 <- function(newdata) {
    det <- .sv_detect_task(.sv_predict(pf, object, newdata, times, task), task, times)
    if (nrow(det$preds) != nrow(newdata))
      stop(sprintf("the prediction function returned %d rows for %d rows of data.", nrow(det$preds),
                   nrow(newdata)), call. = FALSE)
    det
  }
  ## background rows, and explained rows, are predicted once
  t0 <- proc.time()[["elapsed"]]
  all_cols <- setequal(features, names(bg))       # else unexplained columns keep background values
  ends <- bg[used, , drop = FALSE]
  if (all_cols) ends <- rbind(ends, X[names(bg)])
  rownames(ends) <- NULL
  k <- ceiling(nrow(ends) / max(max_rows, 2))     # blocks of about equal size, so none has a single row
  dets <- lapply(split(seq_len(nrow(ends)), floor((seq_len(nrow(ends)) - 1) * k / nrow(ends))),
                 function(i) predict1(ends[i, , drop = FALSE]))
  task <- dets[[1L]]$task; preds <- do.call(rbind, lapply(dets, `[[`, "preds")); n_out <- ncol(preds)
  f0 <- preds[seq_along(used), , drop = FALSE]
  f1 <- preds[-seq_along(used), , drop = FALSE]

  out_names <- .sv_output_names(preds, task, times)
  phi <- numeric(n_obs * p * n_out)
  bgu <- bg[used, , drop = FALSE]
  ## unit: what is never split between two calls, an explained row (permutation) or a pair of an
  ## explained and a background row (exact), with `size` rows to predict per unit
  K <- if (all_cols) p - 1L else p                # permutation steps that need predictions
  M <- 2^p - 1 - all_cols                         # subsets that need predictions
  size <- if (exact) M else nsim * K
  units <- if (exact) as.numeric(n_obs) * nrow(bgu) else n_obs
  per <- max(1, max_rows %/% max(size, 1))
  if (verbose) message(sprintf("shapvalues: %.0f rows to predict in %.0f blocks", units * size, ceiling(units / per)))
  for (first in seq(0, units - 1, by = per)) {
    n <- min(per, units - first)
    if (!exact) perm <- shap_perms_cpp(n * nsim, p, antithetic)
    mid <- if (size == 0) matrix(0, 0L, n_out)
           else predict1(if (exact) .sv_subsets(X, bgu, features, first, n, M)
                         else .sv_coalitions(X, bgu, features, perm, bg_row, first, n, K))$preds
    if (ncol(mid) != n_out) stop("the prediction function changed its number of outputs.", call. = FALSE)
    if (exact) shap_exact_reduce_cpp(phi, mid, f0, f1, p, n_obs, nrow(bgu), first, n, M)
    else shap_reduce_cpp(phi, mid, f0, f1, perm, bg_row, first, n, n_obs, K, threads)
  }
  if (verbose) message(sprintf("shapvalues: done in %.2fs", proc.time()[["elapsed"]] - t0))

  dim(phi) <- c(n_obs, p, n_out)
  dimnames(phi) <- list(rownames(X), features, out_names)
  baseline <- colMeans(f0[bg_row + 1L, , drop = FALSE])
  ## with unexplained columns, the average prediction over the background rows
  pred_obs <- if (all_cols) f1 else matrix(apply(phi, c(1, 3), sum), n_obs) + rep(baseline, each = n_obs)
  dimnames(pred_obs) <- list(NULL, out_names)
  names(baseline) <- out_names

  inter <- NULL
  if (isTRUE(interactions)) {
    if (n_out != 1L)
      stop("interactions currently support single-output models ",
           "(regression or binary).", call. = FALSE)
    if (verbose) message("shapvalues: computing pairwise interactions")
    phi_mat <- matrix(phi[, , 1L], nrow = dim(phi)[1L],
                      dimnames = list(NULL, features))
    inter <- .sv_interactions(pf, object, X, bg, features,
                              phi_mat = phi_mat, nsim = nsim, max_rows = max_rows)
  }

  structure(
    list(
      phi = if (n_out == 1L) matrix(phi[, , 1L, drop = FALSE], nrow = dim(phi)[1L],
                                    ncol = dim(phi)[2L],
                                    dimnames = dimnames(phi)[1:2]) else phi,
      phi_array = phi,
      baseline = baseline,
      prediction = pred_obs,
      feature_values = X[, features, drop = FALSE],
      features = features,
      task = task,
      method = method,
      outputs = out_names,
      times = if (identical(task, "survival")) times else NULL,
      nsim = if (exact) NA_integer_ else nsim,
      bg_size = nrow(bg),
      interactions = inter,
      call = match.call()
    ),
    class = "shapvalues"
  )
}

## background row of each permutation -----------------------------------------
## - nsim < B: a systematic sample of the shuffled rows.
## - nsim a multiple of B: every row is used equally often, so the baseline is the
##   full background mean and additive models are exact.
## - antithetic and nsim a multiple of 2B: a permutation and its reverse also share
##   their row, so models with interactions up to order two are exact. At any other
##   nsim, sharing would halve the number of distinct rows or leave rows unequally used.

.sv_bg_rows <- function(B, nsim, antithetic) {
  pool <- sample.int(B)
  if (antithetic && nsim %% (2L * B) == 0L) rep(rep_len(pool, nsim %/% 2L), each = 2L)
  else if (nsim >= B) rep_len(pool, nsim)
  else pool[floor((seq_len(nsim) - 1) * B / nsim) + 1L]
}

## rows to predict in one block -------------------------------------------------
## Layouts in src/shap_reduce.cpp. Columns of equal type are built in C++ (`fast`), the
## others by assignment in R (`on`: rows that take the explained value), which converts.

.sv_rows <- function(X, bg, features, n_row, fast, on, obs, bgr) {
  col1 <- function(nm) {
    j <- match(nm, features, 0L) - 1L
    b <- bg[[nm]]; x <- if (j < 0L) b[rep_len(1L, nrow(X))] else X[[nm]]
    if (is.integer(x) && is.double(b) && is.null(attributes(x)) && is.null(attributes(b))) x <- as.double(x)
    if (typeof(x) == typeof(b) && identical(attributes(x), attributes(b)) && is.null(dim(b)) &&
        typeof(b) %in% c("double", "integer", "logical", "character")) {
      out <- fast(x, b, j)
      attributes(out) <- attributes(b)
      return(out)
    }
    out <- b[bgr()]
    if (j >= 0L) { w <- on(j); out[w] <- x[obs()[w]] }
    out
  }
  structure(lapply(stats::setNames(nm = names(bg)), col1), class = "data.frame",
            row.names = .set_row_names(n_row))
}

.sv_coalitions <- function(X, bg, features, perm, bg_row, first, n, K) {
  step <- shap_steps_cpp(perm); nsim <- length(bg_row)
  .sv_rows(X, bg, features, n * nsim * K,
           fast = function(x, b, j) shap_column_cpp(x, b, step, j, bg_row, first, n, K),
           on = function(j) rep.int(seq_len(K), n * nsim) >= rep(step[j + 1L, ], each = K),
           obs = function() first + rep(seq_len(n), each = nsim * K),
           bgr = function() rep(rep(bg_row + 1L, each = K), n))
}

.sv_subsets <- function(X, bg, features, first, n, M) {
  B <- nrow(bg); u <- first + seq_len(n) - 1
  .sv_rows(X, bg, features, n * M,
           fast = function(x, b, j) shap_exact_column_cpp(x, b, j, B, first, n, M),
           on = function(j) rep.int(bitwAnd(seq_len(M), bitwShiftL(1L, j)) > 0L, n),
           obs = function() rep(u %/% B + 1, each = M),
           bgr = function() rep(u %% B + 1, each = M))
}
