# The second group repeats exactly the first group's interval pattern at
# twice the concentration. The expected common acceleration factor is two.
aft_example <- function() {
  at <- rep(c(0.5, 1, 2, 4, 8, 8), times = c(2, 4, 7, 5, 3, 2))
  kind <- rep(c("left", rep("interval", 4), "right"), times = c(2, 4, 7, 5, 3, 2))
  group <- factor(rep(c("A", "B"), each = length(at)), levels = c("A", "B"))
  value <- rep(at, 2) * rep(c(1, 2), each = length(at))
  kind <- rep(kind, 2)
  raw <- as.character(value)
  raw[kind == "left"] <- paste0("<=", raw[kind == "left"])
  raw[kind == "right"] <- paste0(">", raw[kind == "right"])
  # Independent expected bounds in the backend's interval2 convention.
  lower <- ifelse(kind == "left", NA_real_, ifelse(kind == "right", value, value / 2))
  upper <- ifelse(kind == "right", NA_real_, value)
  visit <- rep(rep_len(0:4, length(at)), 2)
  data.frame(raw, group, visit, lower, upper)
}

test_that("three AFT families recover the twofold contrast and survreg inference", {
  data <- aft_example()
  for (family in c("loglogistic", "lognormal", "weibull")) {
    result <- fit_micsurv(mic_to_interval(raw, dilution_factor = 2) ~ group,
                          data = data, dist = family)
    reference <- survival::survreg(
      survival::Surv(lower, upper, type = "interval2") ~ group, data = data, dist = family
    )
    expect_s3_class(result, "micsurv")
    expect_equal(stats::coef(result), stats::coef(reference), tolerance = 1e-6)
    expect_equal(unname(stats::coef(result)["groupB"]), log(2), tolerance = 1e-5)
    expect_equal(as.numeric(stats::logLik(result)), as.numeric(stats::logLik(reference)),
                 tolerance = 1e-6)
    terms <- names(stats::coef(reference))
    expect_equal(stats::vcov(result)[terms, terms], stats::vcov(reference)[terms, terms],
                 tolerance = 1e-6)

    effects <- tidy_micsurv(result, conf.level = 0.90)
    expect_identical(as.character(effects$term), "groupB")
    beta <- unname(stats::coef(reference)["groupB"])
    se <- sqrt(stats::vcov(reference)["groupB", "groupB"])
    ci <- beta + c(-1, 1) * stats::qnorm(0.95) * se
    expect_equal(effects$estimate, beta, tolerance = 1e-6)
    expect_equal(effects$std.error, se, tolerance = 1e-6)
    expect_equal(effects$fold_change, 2, tolerance = 1e-5)
    expect_equal(effects$log2_shift, 1, tolerance = 1e-5)
    expect_equal(c(effects$conf.low, effects$conf.high), exp(ci), tolerance = 1e-6)
    expect_equal(c(effects$log2.low, effects$log2.high), ci / log(2), tolerance = 1e-6)
    expect_equal(effects$p.value, 2 * stats::pnorm(-abs(beta / se)), tolerance = 1e-6)
  }
})

test_that("precomputed and inline responses on either scale preserve the model", {
  data <- aft_example()
  data$bounds <- mic_to_interval(data$raw, scale = "log2", dilution_factor = 2)
  reference <- survival::survreg(
    survival::Surv(lower, upper, type = "interval2") ~ group + I(visit / 2),
    data = data, dist = "loglogistic"
  )
  formulas <- list(
    bounds ~ group + I(visit / 2),
    mic_to_interval(raw, scale = "log2", dilution_factor = 2) ~ group + I(visit / 2),
    mic_to_interval(raw, dilution_factor = 2) ~ group + I(visit / 2)
  )
  for (f in formulas) {
    model <- fit_micsurv(f, data = data)
    expect_equal(stats::coef(model), stats::coef(reference), tolerance = 1e-6)
    expect_equal(as.numeric(stats::logLik(model)), as.numeric(stats::logLik(reference)),
                 tolerance = 1e-6)
    expect_equal(as.character(tidy_micsurv(model)$term), names(stats::coef(reference))[-1])
  }
})

test_that("intercept-only fits have an empty table with the same effect columns", {
  data <- aft_example()
  model <- fit_micsurv(mic_to_interval(raw, dilution_factor = 2) ~ 1, data = data)
  out <- tidy_micsurv(model)
  expect_equal(length(stats::coef(model)), 1L)
  expect_equal(nrow(out), 0L)
  expect_true(all(c("term", "estimate", "std.error", "fold_change", "log2_shift",
                    "conf.low", "conf.high", "log2.low", "log2.high", "p.value") %in% names(out)))
})

test_that("missing outcome and covariate rows follow the selected NA action", {
  data <- aft_example()
  data$raw[3] <- NA_character_
  data$visit[9] <- NA_real_
  f <- mic_to_interval(raw, dilution_factor = 2) ~ group + visit
  expect_error(fit_micsurv(f, data = data))
  fit <- fit_micsurv(f, data = data, na.action = stats::na.omit)
  reference <- survival::survreg(
    survival::Surv(lower, upper, type = "interval2") ~ group + visit, dist = "loglogistic",
    data = data[-c(3, 9), ]
  )
  expect_equal(stats::coef(fit), stats::coef(reference), tolerance = 1e-6)
  expect_equal(as.numeric(stats::logLik(fit)), as.numeric(stats::logLik(reference)),
               tolerance = 1e-6)
})

test_that("row omission cannot hide an invalid MIC measurement", {
  data <- aft_example()
  data$raw[2] <- "4/2"
  data$visit[2] <- NA_real_
  data$bounds <- mic_to_interval(data$raw, dilution_factor = 2, invalid = "report")
  expect_error(fit_micsurv(bounds ~ group + visit, data = data, na.action = stats::na.omit),
               "[Ii]nvalid|4/2|row 2")
  expect_error(fit_micsurv(
    mic_to_interval(raw, dilution_factor = 2, invalid = "report") ~ group + visit,
    data = data, na.action = stats::na.omit
  ), "[Ii]nvalid|4/2|row 2")
})

test_that("interval probabilities reproduce the fitted likelihood for all families", {
  data <- aft_example()
  # For positive concentrations these values give F(0) = 0 and F(Inf) = 1.
  lower <- replace(data$lower, is.na(data$lower), 0)
  upper <- replace(data$upper, is.na(data$upper), Inf)
  design <- stats::model.matrix(~ group + visit, data)
  for (family in c("loglogistic", "lognormal", "weibull")) {
    fit <- fit_micsurv(mic_to_interval(raw, dilution_factor = 2) ~ group + visit,
                       data = data, dist = family)
    location <- drop(design %*% stats::coef(fit))
    sigma <- fit$scale
    cdf <- switch(family,
      loglogistic = function(x) stats::plogis(log(x), location = location, scale = sigma),
      lognormal = function(x) stats::plnorm(x, meanlog = location, sdlog = sigma),
      weibull = function(x) stats::pweibull(x, shape = 1 / sigma, scale = exp(location))
    )
    probability <- cdf(upper) - cdf(lower)
    expect_true(all(probability > 0 & probability < 1))
    expect_equal(sum(log(probability)), as.numeric(stats::logLik(fit)), tolerance = 1e-8)
  }
})

test_that("reversing a factor contrast reciprocates its fold change and interval", {
  data <- aft_example()
  f <- mic_to_interval(raw, dilution_factor = 2) ~ group
  forward <- tidy_micsurv(fit_micsurv(f, data = data))
  data$group <- stats::relevel(data$group, ref = "B")
  reverse <- tidy_micsurv(fit_micsurv(f, data = data))
  expect_identical(as.character(reverse$term), "groupA")
  expect_equal(reverse$fold_change, 0.5, tolerance = 1e-5)
  expect_equal(reverse$log2_shift, -1, tolerance = 1e-5)
  expect_equal(reverse$conf.low, 1 / forward$conf.high, tolerance = 1e-6)
  expect_equal(reverse$conf.high, 1 / forward$conf.low, tolerance = 1e-6)
  expect_equal(reverse$log2.low, -forward$log2.high, tolerance = 1e-6)
  expect_equal(reverse$log2.high, -forward$log2.low, tolerance = 1e-6)
})

test_that("confidence level must be a scalar probability inside the unit interval", {
  data <- aft_example()
  model <- fit_micsurv(mic_to_interval(raw, dilution_factor = 2) ~ group, data = data)
  for (level in list(0, 1, -0.01, 1.01, NA_real_, Inf, c(0.9, 0.95), "0.95")) {
    expect_error(tidy_micsurv(model, conf.level = level), "conf.level", fixed = TRUE)
  }
})

test_that("a movable group with purely one-sided data cannot yield a finite effect", {
  d <- aft_example()
  d$raw[d$group == "B"] <- ">8"
  expect_error(fit_micsurv(mic_to_interval(raw, dilution_factor = 2) ~ group, d,
                           dist = "lognormal"),
               "one-sided|converge|singular")
  # Left/right outcomes at several different cutoffs can still identify a scale.
  d <- data.frame(raw = rep(c("<=1", ">1", "<=2", ">2", "<=4", ">4"),
                            times = c(2, 7, 5, 5, 7, 2)))
  fit <- fit_micsurv(mic_to_interval(raw) ~ 1, d)
  expect_true(is.finite(fit$scale) && fit$scale > 0)
})

test_that("a common endpoint cannot identify scale even with two adjacent intervals", {
  d <- data.frame(value = rep(c(2, 4), c(5, 7)))
  expect_error(fit_micsurv(mic_to_interval(value, dilution_factor = 2) ~ 1, d))
})

test_that("dot expansion uses the original data and formula environment", {
  d <- aft_example()[c("raw", "group")]
  form <- (function(p) mic_to_interval(raw, panel = p) ~ .)(2 ^ (-2:4))
  explicit <- fit_micsurv(mic_to_interval(raw, dilution_factor = 2) ~ group, d)
  fit <- fit_micsurv(form, d)
  expect_equal(stats::coef(fit), stats::coef(explicit))
  expect_equal(stats::nobs(fit), nrow(d))
})

test_that("fitting rejects unlabelled or unrepresentable response bounds", {
  d <- aft_example()
  d$b <- mic_to_interval(d$raw, scale = "log2", dilution_factor = 2)
  d$b$right[1] <- 1500
  expect_error(fit_micsurv(b ~ group, d), "log2")
  attr(d$b, "scale") <- NULL
  expect_error(fit_micsurv(b ~ group, d), "scale")
})
