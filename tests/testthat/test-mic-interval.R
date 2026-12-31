test_that("each hand-checked laboratory example matches its expected interval", {
  reference <- read.csv(
    system.file("extdata", "mic_reference.csv", package = "micsurv"),
    fileEncoding = "UTF-8", colClasses = "character", na.strings = "",
    strip.white = FALSE
  )
  expect_false(anyDuplicated(reference$case_id) > 0L)
  expect_gte(nrow(reference), 12L)
  for (i in seq_len(nrow(reference))) {
    case <- reference[i, ]
    panel <- if (!is.na(case$panel)) {
      as.numeric(strsplit(case$panel, ";", fixed = TRUE)[[1]])
    }
    dilution <- if (!is.na(case$dilution_factor)) as.numeric(case$dilution_factor)
    got <- mic_to_interval(
      case$input, panel = panel, ge = case$ge,
      dilution_factor = dilution, invalid = "report"
    )
    expect_equal(nrow(got), 1L, info = case$case_id)
    expect_identical(got$raw, case$input, info = case$case_id)
    expect_equal(got$left, as.numeric(case$left), info = case$case_id)
    expect_equal(got$right, as.numeric(case$right), info = case$case_id)
    expect_identical(as.character(got$censoring), case$censoring, info = case$case_id)
    expect_identical(as.character(got$issue), case$issue, info = case$case_id)
  }
})

test_that("an explicit panel takes precedence over a nominal dilution factor", {
  result <- mic_to_interval(c(1, 3, 10), panel = c(1, 3, 10), dilution_factor = 2)
  expect_equal(result$left, c(0, 1, 3))
  expect_equal(result$right, c(1, 3, 10))
  expect_equal(as.character(result$censoring), c("left", "interval", "interval"))
})

test_that("a change of panel can change the interval for the same reported value", {
  values <- factor(c("4", "4", "4"))
  panels <- list(c(1, 2, 4), c(4, 8), c(1, 4, 8))
  result <- mic_to_interval(values, panel = panels)
  expect_equal(result$left, c(2, 0, 1))
  expect_equal(result$right, rep(4, 3))
  expect_equal(as.character(result$censoring), c("interval", "left", "interval"))
  expect_error(mic_to_interval(values, panel = list(c(1, 2, 4))))
})

test_that("log2 output transforms both bounds and keeps one-sided limits", {
  result <- mic_to_interval(c("<=0.25", "0.5", ">8"), scale = "log2",
                            panel = c(0.25, 0.5, 1, 2, 4, 8))
  expect_equal(result$left, c(-Inf, -2, 3))
  expect_equal(result$right, c(-2, -1, Inf))
})

test_that("report mode preserves invalid rows and missing measurements in order", {
  values <- c("4", NA_character_, "four", ">0", "7", "<=2", "4 mg/mL", ">=4")
  result <- mic_to_interval(values, panel = c(1, 2, 4, 8), invalid = "report")
  expect_true(all(c("raw", "left", "right", "censoring", "issue") %in% names(result)))
  expect_identical(result$raw, values)
  expect_equal(as.character(result$censoring),
               c("interval", "missing", rep("invalid", 3), "left", "invalid", "invalid"))
  expect_equal(as.character(result$issue),
               c(NA, NA, "invalid_format", "nonpositive_or_nonfinite", "off_panel",
                 NA, "unsupported_unit", "ambiguous_ge"))
  expect_equal(result$left, c(2, NA, NA, NA, NA, 0, NA, NA))
  expect_equal(result$right, c(4, NA, NA, NA, NA, 2, NA, NA))
})

test_that("strict mode reports the index of the invalid measurement", {
  expect_error(mic_to_interval(c("4", NA, "typo"), panel = c(2, 4)),
               regexp = "row 3.*invalid_format")
})

test_that("empty cells are missing and nonfinite numbers have a distinct issue", {
  empty <- mic_to_interval(c(NA_character_, "", "  "), invalid = "report")
  expect_identical(empty$raw, c(NA_character_, "", "  "))
  expect_equal(as.character(empty$censoring), rep("missing", 3))
  expect_true(all(is.na(empty$issue)))
  invalid <- mic_to_interval(c(NA_real_, NaN, Inf, -Inf, 0, -4),
                             dilution_factor = 2, invalid = "report")
  expect_equal(as.character(invalid$censoring), c("missing", rep("invalid", 5)))
  expect_equal(as.character(invalid$issue), c(NA_character_,
                                               rep("nonpositive_or_nonfinite", 5)))
})

test_that("raw-scale bounds can represent all three censoring types in Surv", {
  skip_if_not_installed("survival")
  result <- mic_to_interval(c("1", "3", ">10"), panel = c(1, 3, 10))
  # For interval2, represent an open end by NA so zero does not become an event.
  lower <- replace(result$left, result$censoring == "left", NA_real_)
  upper <- replace(result$right, result$censoring == "right", NA_real_)
  obs <- survival::Surv(lower, upper, type = "interval2")
  expect_equal(as.numeric(obs[, "status"]), c(2, 3, 0))
})

test_that("an invalid panel or dilution factor is rejected", {
  for (bad_panel in list(c(1, 1, 4), c(2, 1, 4), c(0, 2), c(1, Inf), c(1, NA))) {
    expect_error(mic_to_interval("2", panel = bad_panel))
  }
  for (bad_factor in c(1, 0.5, Inf, NA)) {
    expect_error(mic_to_interval(4, dilution_factor = bad_factor))
  }
})

test_that("a measured MIC object retains qualifiers, levels and true missingness", {
  skip_if_not_installed("AMR")
  labels <- c("<=0.25", ">=8", ">64", "4", NA_character_)
  observed <- AMR::as.mic(labels)
  result <- mic_to_interval(observed, panel = c(0.25, 1, 2, 4, 8, 64),
                            ge = "previous")
  expect_identical(result$raw, labels)
  expect_equal(result$left, c(0, 4, 64, 2, NA))
  expect_equal(result$right, c(0.25, Inf, Inf, 4, NA))
  expect_identical(result$censoring, c("left", "right", "right", "interval", "missing"))
})

test_that("numeric matching allows round-off but cannot merge nearby dilutions", {
  expect_equal(mic_to_interval("0.3", panel = c(0.2, 0.1 + 0.2))$left, 0.2)
  eps <- .Machine$double.eps
  grid <- c(1, 1 + 2 * eps)
  expect_identical(mic_to_interval(1 + eps, panel = grid, invalid = "report")$issue, "off_panel")
  expect_equal(mic_to_interval(grid[2], panel = grid)$left, 1, tolerance = 0)
  tiny <- .Machine$double.xmin * .Machine$double.eps
  expect_identical(mic_to_interval(tiny, dilution_factor = 2,
                                   invalid = "report")$issue, "bounds_precision")
})

test_that("qualifiers preserve units and whitespace in the original text", {
  labels <- c("\u2264\u00a0,25 mg/L", "> 6.4e1 ug/mL", "\u2265\u202f4 \u03bcg/mL")
  result <- mic_to_interval(labels, panel = c(0.25, 1, 4, 64), ge = "previous")
  expect_identical(result$raw, labels)
  expect_equal(result$left, c(0, 64, 1))
  expect_equal(result$right, c(0.25, Inf, Inf))
  expect_identical(attr(result, "unit"), "mg/L")
  expect_identical(attr(result, "scale"), "raw")
  expect_identical(attr(mic_to_interval(">1", scale = "log2"), "scale"), "log2")
})

test_that("empty input returns a typed frame and malformed list panels fail eagerly", {
  for (x in list(numeric(), character(), factor(), logical())) {
    result <- mic_to_interval(x, panel = list())
    expect_identical(nrow(result), 0L)
    expect_type(result$left, "double")
    expect_type(result$right, "double")
  }
  expect_error(mic_to_interval(NA, panel = list(NULL)), "Invalid panel")
  expect_error(mic_to_interval(">4", panel = numeric()), "Invalid panel")
  expect_error(mic_to_interval(c(TRUE, FALSE)), "x must be")
})

test_that("explicit limits on a supplied panel may be internal but must be present", {
  labels <- c("<=4", ">4", "<=3", ">5")
  result <- mic_to_interval(labels, panel = c(1, 2, 4, 8), invalid = "report")
  expect_equal(result$left, c(0, 4, NA, NA))
  expect_equal(result$right, c(4, Inf, NA, NA))
  expect_identical(result$issue, c(NA, NA, "off_panel", "off_panel"))
})
