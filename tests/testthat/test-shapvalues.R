set.seed(1)

test_that("regression: SHAP satisfies local accuracy", {
  fit <- lm(mpg ~ ., data = mtcars)
  sv <- shapvalues(fit, X = mtcars[, -1], bg = mtcars[, -1],
                   nsim = 60, nthreads = 2, seed = 1)
  expect_s3_class(sv, "shapvalues")
  expect_equal(sv$task, "regression")
  expect_equal(dim(sv$phi), c(nrow(mtcars), ncol(mtcars) - 1L))
  # local accuracy: sum of phi + baseline == prediction, per observation
  recon <- rowSums(sv$phi) + sv$baseline[1]
  expect_equal(unname(recon), unname(sv$prediction[, 1]), tolerance = 1e-6)
})

test_that("function interface works without a model object", {
  fit <- lm(mpg ~ ., data = mtcars)
  pf <- function(object, newdata) predict(fit, newdata)
  sv <- shapvalues(pf, X = mtcars[1:5, -1], bg = mtcars[, -1],
                   nsim = 20, nthreads = 2, seed = 2)
  expect_equal(dim(sv$phi), c(5L, ncol(mtcars) - 1L))
})

test_that("classification: multi-output array and per-class local accuracy", {
  fit <- suppressWarnings(
    glm(vs ~ mpg + hp + wt + drat, data = mtcars, family = "binomial"))
  pf <- function(object, newdata) {
    p <- suppressWarnings(predict(fit, newdata, type = "response"))
    cbind(no = 1 - p, yes = p)
  }
  vars <- c("mpg", "hp", "wt", "drat")
  sv <- shapvalues(pf, X = mtcars[, vars], bg = mtcars[, vars],
                   nsim = 40, task = "classification", nthreads = 2, seed = 3)
  expect_equal(sv$task, "classification")
  expect_equal(dim(sv$phi), c(nrow(mtcars), 4L, 2L))
  recon <- rowSums(sv$phi[, , 2]) + sv$baseline[2]
  expect_equal(unname(recon), unname(sv$prediction[, 2]), tolerance = 1e-6)
  # attributions across the two classes are equal and opposite
  expect_equal(sv$phi[, , 1], -sv$phi[, , 2], tolerance = 1e-6)
})

test_that("survival: time-dependent SHAP shape and times metadata", {
  skip_if_not_installed("survival")
  data(cancer, package = "survival", envir = environment())
  fit <- survival::coxph(survival::Surv(time, status) ~ age + karno + diagtime,
                         data = veteran, x = TRUE)
  tt <- c(30, 90, 180, 365)
  pf <- function(object, newdata, times) {
    sf <- survival::survfit(object, newdata = newdata)
    s <- summary(sf, times = times, extend = TRUE)$surv
    t(matrix(s, nrow = length(times)))
  }
  sv <- shapvalues(fit, X = veteran[1:6, c("age", "karno", "diagtime")],
                   bg = veteran[, c("age", "karno", "diagtime")],
                   pred_fun = pf, times = tt, task = "survival",
                   nsim = 20, nthreads = 2, seed = 4)
  expect_equal(sv$task, "survival")
  expect_equal(dim(sv$phi), c(6L, 3L, 4L))
  expect_equal(sv$times, tt)
})

test_that("tables and importance are consistent", {
  fit <- lm(mpg ~ ., data = mtcars)
  sv <- shapvalues(fit, mtcars[1:8, -1], mtcars[, -1], nsim = 20,
                   nthreads = 2, seed = 5)
  tab <- svtable(sv)
  expect_equal(nrow(tab), 8L * (ncol(mtcars) - 1L))
  expect_true(all(c("observation", "feature", "phi", "feature_value") %in% names(tab)))
  imp <- svimportancetable(sv)
  expect_equal(nrow(imp), ncol(mtcars) - 1L)
  expect_true(!is.unsorted(rev(imp$mean_abs)))
})

test_that("svtable handles mixed integer and double columns", {
  d <- data.frame(y = mtcars$mpg, a = as.integer(mtcars$cyl), b = mtcars$wt)
  sv <- shapvalues(lm(y ~ ., d), d[1:4, -1], d[, -1], nsim = 10, nthreads = 2, seed = 1)
  tab <- svtable(sv)
  expect_equal(nrow(tab), 8L)
  expect_equal(tab$feature_value[tab$feature == "a"], as.double(d$a[1:4]))
})

test_that("plots build when ggplot2 is available", {
  skip_if_not_installed("ggplot2")
  fit <- lm(mpg ~ ., data = mtcars)
  sv <- shapvalues(fit, mtcars[, -1], mtcars[, -1], nsim = 20,
                   nthreads = 2, seed = 6)
  expect_s3_class(sv_beeswarm(sv), "ggplot")
  expect_s3_class(sv_importance(sv), "ggplot")
  expect_s3_class(sv_waterfall(sv, row = 1), "ggplot")
  expect_s3_class(sv_dependence(sv, "wt", colour_by = "hp"), "ggplot")
})

test_that("interaction matrix rows sum to the SHAP values", {
  vars <- c("wt", "hp", "disp", "drat", "qsec")
  fit <- lm(mpg ~ wt * hp + disp + drat + qsec, data = mtcars)
  sv <- shapvalues(fit, mtcars[, vars], mtcars[, vars], nsim = 80,
                   interactions = TRUE, nthreads = 2, seed = 7)
  Phi <- sv$interactions
  expect_equal(dim(Phi), c(nrow(mtcars), 5L, 5L))
  # symmetry
  expect_equal(Phi, aperm(Phi, c(1, 3, 2)), tolerance = 1e-8)
  # each row of the interaction matrix sums to the SHAP value
  rowsum_phi <- apply(Phi, c(1, 2), sum)
  expect_equal(unname(rowsum_phi), unname(as.matrix(sv$phi)), tolerance = 1e-6)
  # everything sums to prediction - baseline
  total <- apply(Phi, 1, sum) + sv$baseline[1]
  expect_equal(unname(total), unname(sv$prediction[, 1]), tolerance = 1e-6)
  skip_if_not_installed("ggplot2")
  expect_s3_class(sv_interaction(sv, "wt", "hp"), "ggplot")
})

test_that("colour styles resolve", {
  expect_named(svpalette(), c("ink", "axis", "line", "zero", "grid", "style",
                               "neg", "pos", "mid", "bar", "grad_low",
                               "grad_high", "ramp", "qualitative"),
               ignore.order = TRUE)
  expect_length(svpalette("plasma")$ramp(7), 7L)
  old <- svstyle("inferno")
  expect_identical(getOption("shapvalues.style"), "inferno")
  svstyle("shapvalues")
})

test_that("concentration and the multivariate views build", {
  skip_if_not_installed("ggplot2")
  fit <- lm(mpg ~ ., data = mtcars)
  sv <- shapvalues(fit, mtcars[, -1], mtcars[, -1], nsim = 20,
                   nthreads = 2, seed = 8)
  ec <- svconcentration(sv)
  expect_equal(nrow(ec), nrow(mtcars))
  expect_true(all(ec$ec >= 0 & ec$ec <= 1 + 1e-8))
  expect_true(all(c("observation", "cx", "cy", "ec", "dominant") %in% names(ec)))
  expect_s3_class(sv_compass(sv), "ggplot")
  expect_s3_class(sv_compass(sv, groups = list(a = c("hp", "disp", "cyl"),
                                               b = c("wt", "drat", "qsec"))),
                  "ggplot")
  expect_s3_class(sv_fingerprint(sv, k = 3), "ggplot")
  expect_s3_class(sv_fingerprint(sv, rows = c(1, 5)), "ggplot")
  skip_if_not_installed("ggalluvial")
  expect_s3_class(sv_pathway(sv, rank = 3), "ggplot")
  expect_s3_class(sv_pathway(sv, rank = 2, signed = TRUE), "ggplot")
})

test_that("single explained row keeps phi as a 1-row matrix", {
  fit <- lm(mpg ~ ., data = mtcars)
  sv <- shapvalues(fit, X = mtcars[1, -1], bg = mtcars[, -1],
                   nsim = 20, nthreads = 2, seed = 1)
  expect_true(is.matrix(sv$phi))
  expect_equal(dim(sv$phi), c(1L, ncol(mtcars) - 1L))
  expect_equal(colnames(sv$phi), colnames(mtcars)[-1])
  expect_output(print(sv), "1 obs")
  expect_s3_class(sv_waterfall(sv), "ggplot")
  expect_s3_class(sv_importance(sv), "ggplot")
  expect_equal(nrow(svimportancetable(sv)), ncol(mtcars) - 1L)
})

test_that("plot() returns an unprinted ggplot with editable text and shared colours", {
  skip_if_not_installed("ggplot2")
  fit <- lm(mpg ~ ., data = mtcars)
  sv <- shapvalues(fit, mtcars[, -1], mtcars[, -1], nsim = 20, nthreads = 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(g <- plot(sv, type = "waterfall", row = 1))
  expect_s3_class(g, "ggplot")
  expect_null(g$labels$title)
  expect_null(g$labels$subtitle)
  g2 <- plot(sv, type = "importance", title = "T", subtitle = "S", caption = "C") +
    ggplot2::labs(x = "Mean |SHAP| (mpg)")
  expect_identical(unlist(g2$labels[c("title", "subtitle", "caption", "x")], use.names = FALSE),
                   c("T", "S", "C", "Mean |SHAP| (mpg)"))
  expect_null(suppressMessages(plot(sv, type = "compass"))$labels$subtitle)
  pal <- svpalette("shapvalues")
  expect_identical(c(pal$neg, pal$pos), c("#0072B2", "#D55E00"))
  b <- ggplot2::ggplot_build(g)
  expect_setequal(unique(b$data[[2]]$fill), c("#0072B2", "#D55E00"))
})

test_that("waterfall labels read 'feature = value' and tiny contributions are not '+0' / '-0'", {
  skip_if_not_installed("ggplot2")
  set.seed(1)
  d <- transform(mtcars, z = rnorm(32))
  d$y <- 30 - 3 * d$wt - 0.03 * d$hp + 0.002 * d$z
  X <- d[c("wt", "hp", "z")]
  sv <- shapvalues(lm(y ~ wt + hp + z, d), X, X, nsim = 20, nthreads = 1, seed = 1)
  g <- plot(sv, type = "waterfall", row = 3)
  yl <- ggplot2::ggplot_build(g)$layout$panel_params[[1]]$y$get_labels()
  expect_true(all(c("wt = 2.32", "hp = 93") %in% yl))
  lb <- ggplot2::ggplot_build(g)$data[[4]]$label
  expect_false(any(lb %in% c("+0", "-0", "+0.00", "-0.00")))
  expect_equal(.sv_signed(c(-0.0017, 3.191, 0), 5), c("-0.002", "+3.19", "0"))
})

test_that("nsim = 2 * bg_size is exact for interactions up to order two", {
  set.seed(1)
  X <- as.data.frame(matrix(rnorm(60), 15, 4))
  names(X) <- letters[1:4]
  x <- X[1:3, ]; bg <- X[4:13, ]
  f <- function(object, newdata) with(newdata, a - b^2 + 2 * a * b + c * d)
  m <- colMeans(bg)
  ## closed form of the interventional value: half of each centred product difference
  pr <- function(u, v) 0.5 * vapply(1:3, function(i)
    x[[u]][i] * x[[v]][i] - mean(bg[[u]] * bg[[v]]) + x[[u]][i] * m[[v]] - m[[u]] * x[[v]][i], 0)
  truth <- cbind(a = x$a - m[["a"]] + 2 * pr("a", "b"), b = mean(bg$b^2) - x$b^2 + 2 * pr("b", "a"),
                 c = pr("c", "d"), d = pr("d", "c"))
  for (k in c(20, 40)) {
    sv <- shapvalues(f, x, bg, nsim = k, bg_size = 10, nthreads = 1, seed = k)
    expect_equal(unname(sv$phi), unname(truth), tolerance = 1e-10)
    expect_equal(unname(sv$baseline), mean(f(NULL, bg)), tolerance = 1e-10)
  }
  ## not exact below that budget
  sv <- shapvalues(f, x, bg, nsim = 10, bg_size = 10, nthreads = 1, seed = 1)
  expect_gt(max(abs(sv$phi - truth)), 1e-3)
})

test_that("background rows are used equally often when nsim is a multiple of bg_size", {
  set.seed(1)
  for (r in c(5, 10, 15, 20))
    expect_equal(as.integer(table(factor(.sv_bg_rows(5L, r, TRUE), 1:5))), rep(r / 5, 5))
  b <- .sv_bg_rows(5L, 10L, TRUE)
  expect_identical(b[c(TRUE, FALSE)], b[c(FALSE, TRUE)])
  expect_length(unique(.sv_bg_rows(5L, 4L, TRUE)), 4L)
})

test_that("wrong prediction length and unsupported forests give clear errors", {
  f <- function(object, newdata) newdata$wt[-1]
  expect_error(shapvalues(f, mtcars[1:3, -1], nsim = 4, nthreads = 1), "returned")
  sv <- shapvalues(lm(mpg ~ wt, mtcars), mtcars[1:5, "wt", drop = FALSE], nsim = 10, nthreads = 1)
  expect_identical(sv$bg_size, 5L)
  expect_output(print(sv), "5 background rows")
  skip_if_not_installed("ranger")
  expect_error(shapvalues(ranger::ranger(Species ~ ., iris, num.trees = 5), iris[1:3, -5]), "probability")
})

test_that("xgb.Booster adapter keeps rows with missing values", {
  skip_if_not_installed("xgboost")
  x <- as.matrix(mtcars[, -1]); x[2, 3] <- NA
  fit <- xgboost::xgb.train(list(nthread = 1), xgboost::xgb.DMatrix(x, label = mtcars$mpg), nrounds = 3)
  sv <- shapvalues(fit, as.data.frame(x)[1:4, ], as.data.frame(x), nsim = 10, nthreads = 1, seed = 1)
  expect_equal(unname(sv$prediction[, 1]), unname(predict(fit, x[1:4, ])), tolerance = 1e-6)
})

## mixed column types, a three-way interaction, and brute-force Shapley values
ref_data <- function(n = 14) {
  set.seed(1)
  data.frame(a = rnorm(n), b = sample(1:5, n, TRUE), f = factor(rep_len(c("u", "v", "w"), n)),
             s = rep_len(c("x", "y"), n), l = rep_len(c(TRUE, FALSE, FALSE), n))
}
ref_fun <- function(object, newdata) with(newdata, a * b * (f == "v") + sin(a) * l + b * (s == "x"))
brute <- function(f, x, bg) {
  nm <- names(x); p <- length(nm)
  v <- function(S) { z <- bg; for (k in S) z[[k]] <- rep(x[[k]], nrow(z)); mean(f(NULL, z)) }
  perms <- expand.grid(rep(list(seq_len(p)), p)); perms <- perms[apply(perms, 1, anyDuplicated) == 0, ]
  phi <- setNames(numeric(p), nm)
  for (r in seq_len(nrow(perms))) for (k in seq_len(p)) {
    o <- nm[unlist(perms[r, ])]
    phi[o[k]] <- phi[o[k]] + (v(o[seq_len(k)]) - v(o[seq_len(k - 1)])) / nrow(perms)
  }
  phi
}

test_that("method = 'exact' equals the definition, with mixed column types and any block size", {
  d <- ref_data(); X <- d[1:2, ]; bg <- d[3:9, ]
  e <- shapvalues(ref_fun, X, bg, method = "exact", nthreads = 1)
  expect_equal(unname(e$phi[1, ]), unname(brute(ref_fun, X[1, ], bg)), tolerance = 1e-12)
  expect_equal(shapvalues(ref_fun, X, bg, method = "exact", max_rows = 10, nthreads = 1)$phi, e$phi)
  expect_true(is.na(e$nsim)); expect_output(print(e), "exact \\(7 background rows")
  X2 <- X; X2$b <- as.double(X2$b); X2$f <- factor(as.character(X2$f), levels = c("w", "v", "u"))
  expect_equal(shapvalues(ref_fun, X2, bg, method = "exact", nthreads = 1)$phi, e$phi)
  s <- shapvalues(ref_fun, X, bg, nsim = 14000, seed = 1, nthreads = 1)
  expect_lt(max(abs(s$phi - e$phi)), 0.03)
})

test_that("blocks do not change sampled values, and the default nsim is exact for order two", {
  d <- ref_data(); X <- d[1:5, ]; bg <- d[6:14, ]
  a <- shapvalues(ref_fun, X, bg, seed = 2, nthreads = 1)
  expect_identical(a$nsim, 18L)
  expect_identical(shapvalues(ref_fun, X, bg, seed = 2, nthreads = 1, max_rows = 1)$phi, a$phi)
  f2 <- function(object, newdata) with(newdata, a * b + b * (s == "x") + l)
  expect_equal(shapvalues(f2, X, bg, seed = 1, nthreads = 1)$phi,
               shapvalues(f2, X, bg, method = "exact", nthreads = 1)$phi, tolerance = 1e-12)
})

test_that("a subset of features keeps the other columns at background values", {
  d <- ref_data(); X <- d[1:3, ]; bg <- d[4:12, ]; F <- c("b", "f")
  e <- shapvalues(ref_fun, X, bg, features = F, method = "exact", nthreads = 1)
  s <- shapvalues(ref_fun, X, bg, features = F, nthreads = 1, seed = 1)
  z <- bg; z$b <- X$b[1]; z$f <- rep(X$f[1], nrow(z))
  expect_equal(unname(e$prediction[1, 1]), mean(ref_fun(NULL, z)))
  expect_equal(s$prediction, e$prediction); expect_equal(s$phi, e$phi, tolerance = 1e-12)
})

test_that("permutations are valid, uniform, and come in reversed pairs", {
  set.seed(1); o <- shapvalues:::shap_perms_cpp(6000L, 3L, TRUE)
  expect_true(all(apply(o, 2, sort) == 0:2))
  expect_identical(o[, c(FALSE, TRUE)], o[3:1, c(TRUE, FALSE)])
  expect_gt(chisq.test(table(apply(o[, c(TRUE, FALSE)], 2, paste, collapse = "")))$p.value, 0.001)
  expect_identical(shapvalues:::shap_perms_cpp(2L, 1L, TRUE), matrix(0L, 1, 2))
})

test_that("background and explained rows are predicted in blocks of at most max_rows rows", {
  n <- integer()
  f <- function(object, newdata) { n <<- c(n, nrow(newdata)); newdata$a * newdata$b + newdata$c }
  set.seed(1); d <- as.data.frame(matrix(rnorm(300), 100, dimnames = list(NULL, c("a", "b", "c"))))
  s1 <- shapvalues(f, d, d, bg_size = 5, seed = 1, max_rows = 20)
  expect_lte(max(n), 20)
  expect_equal(s1$phi, shapvalues(f, d, d, bg_size = 5, seed = 1)$phi)
  expect_equal(s1$prediction[, 1], d$a * d$b + d$c)
})
