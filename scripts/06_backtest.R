# Project 4, step 6: back-test on the locked diagonal (the only place the hold-out file is opened).
#
# What is tested: fit each method on the 9 x 9 training triangle, with the rules fixed in steps 2 to 5,
# and predict the next diagonal, i.e. the claims paid in the latest calendar year for origin years
# 1 to 9. Then compare with what actually emerged.
#   Chain-ladder: volume-weighted factors, tail 1.00
#   Bornhuetter-Ferguson: a priori ultimate = mean chain-ladder ultimate of the four oldest training
#                          origin years (same rule as step 5), tail 1.00
#   Cape Cod: equal exposure, as in step 5
# Nothing is tuned after seeing these results. Limits: a single diagonal, nine points, and the
# triangle is a well-known benchmark that was printed in full in step 1, so this is a procedural
# test, not a clean out-of-sample one.
#
# Run from the project folder:
#   setwd("C:/Actuarial Projects/Chain Ladder Reserving")
#   source("scripts/06_backtest.R")
# Output: output/step6_log.txt, two CSV tables and two PNG charts in output/.

library(ChainLadder)
if (!dir.exists("output")) dir.create("output")
sink("output/step6_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  data("GenIns", package = "ChainLadder")
  full <- matrix(as.numeric(GenIns), 10, 10)
  train <- readRDS("output/train_triangle.rds")
  holdout <- readRDS("output/LOCKED_holdout_do_not_open.rds")
  m <- nrow(train)
  stopifnot(ncol(train) == m, nrow(holdout) == m)

  latest <- vapply(1:m, function(i) train[i, m + 1 - i], numeric(1))
  dev_now <- m + 1 - (1:m)
  stopifnot(all(holdout$dev == dev_now + 1), all(holdout$origin == 1:m))
  actual_cum <- holdout$value
  actual_inc <- actual_cum - latest

  # ---- fit on the training triangle (rules unchanged) -----------------------------------------
  f <- vapply(1:(m - 1), function(j) {
    ok <- !is.na(train[, j + 1])
    sum(train[ok, j + 1]) / sum(train[ok, j])
  }, numeric(1))
  cdf <- rev(cumprod(rev(c(f, 1))))       # tail 1.00 beyond development year 9
  share <- 1 / cdf                         # share of ultimate reported, by development year 1..9
  share_now <- share[dev_now]
  share_next <- ifelse(dev_now < m, share[pmin(dev_now + 1, m)], 1)
  ult_train <- latest / share_now
  prior <- mean(ult_train[1:4])
  cc_prior <- sum(latest) / sum(share_now)

  cat("== 1. Fitted on the training triangle ==\n")
  cat("Volume-weighted factors:", paste(round(f, 4), collapse = " "), "\n")
  cat("BF a priori ultimate (mean of training origins 1-4):", format(round(prior), big.mark = ","), "\n")
  cat("Cape Cod prior:", format(round(cc_prior), big.mark = ","), "\n\n")

  expected <- data.frame(
    cl = latest * ifelse(dev_now < m, c(f, 1)[dev_now] - 1, 0),
    bf = prior * (share_next - share_now),
    cc = cc_prior * (share_next - share_now))

  # ---- 2. Actual against expected, by origin year ---------------------------------------------
  cat("== 2. Claims paid in the latest calendar year: actual against expected ==\n")
  tab <- data.frame(origin = 1:m, dev_from = dev_now, dev_to = dev_now + 1, latest = latest,
                    actual = round(actual_inc),
                    exp_cl = round(expected$cl), exp_bf = round(expected$bf), exp_cc = round(expected$cc))
  ae <- function(e) ifelse(e > 0, round(actual_inc / e, 3), NA)
  tab$ae_cl <- ae(expected$cl)
  tab$ae_bf <- ae(expected$bf)
  tab$ae_cc <- ae(expected$cc)
  print(tab, row.names = FALSE)
  write.csv(tab, "output/06_backtest_by_origin.csv", row.names = FALSE)
  cat("\nOrigin 1 goes from development year 9 to 10, which the training triangle cannot see. The tail of 1.00\n")
  cat("predicts no further claims, so its actual-to-expected ratio is undefined.\n")

  # ---- 3. Summary ------------------------------------------------------------------------------
  cat("\n\n== 3. Summary (origin years 1 to 9) ==\n")
  metrics <- function(label, e) {
    data.frame(method = label, total_expected = round(sum(e)), total_actual = round(sum(actual_inc)),
               ae_total = round(sum(actual_inc) / sum(e), 3),
               ae_origins_2_to_9 = round(sum(actual_inc[-1]) / sum(e[-1]), 3),
               mean_error = round(mean(actual_inc - e)), mae = round(mean(abs(actual_inc - e))),
               rmse = round(sqrt(mean((actual_inc - e)^2))), origins_actual_above = sum(actual_inc > e))
  }
  summ <- rbind(metrics("Chain-ladder", expected$cl), metrics("Bornhuetter-Ferguson", expected$bf),
                metrics("Cape Cod", expected$cc))
  print(summ, row.names = FALSE)
  write.csv(summ, "output/06_backtest_summary.csv", row.names = FALSE)
  cat("\nae_total is actual divided by expected: above 1 means more claims emerged than the method expected.\n")

  # ---- 4. A new origin year (BF and Cape Cod only) --------------------------------------------
  cat("\n\n== 4. Newest origin year, first development year ==\n")
  cat("Chain-ladder cannot predict it (no data yet). BF and Cape Cod use the prior and the first-year share.\n")
  actual10 <- full[10, 1]
  e10 <- c(BF = prior * share[1], CapeCod = cc_prior * share[1])
  print(data.frame(method = names(e10), expected = round(e10), actual = actual10,
                   actual_over_expected = round(actual10 / e10, 3), row.names = NULL), row.names = FALSE)

  cat("\nThe full-triangle factor from development year 9 to 10 (first observed here):",
      round(full[1, 10] / full[1, 9], 4), "\n")
  cat("The full-triangle chain-ladder in step 3 uses it. The tail beyond year 10 is still an assumption.\n")

  # ---- charts ----------------------------------------------------------------------------------
  png("output/06_backtest_actual_vs_expected.png", width = 1600, height = 1000, res = 150)
  bars <- rbind(actual_inc, expected$cl, expected$bf) / 1e3
  barplot(bars, beside = TRUE, names.arg = 1:m, col = c("grey20", "grey60", "grey88"),
          xlab = "Origin year", ylab = "Claims paid in the latest calendar year (thousands)",
          main = "Back-test: actual against expected claims in the latest diagonal")
  legend("topleft", legend = c("Actual", "Chain-ladder", "Bornhuetter-Ferguson"),
         fill = c("grey20", "grey60", "grey88"))
  dev.off()

  png("output/06_backtest_ae_total.png", width = 1600, height = 1000, res = 150)
  bp <- barplot(summ$ae_total, names.arg = summ$method, col = "grey70",
                ylim = c(0, max(1.4, max(summ$ae_total) * 1.1)),
                ylab = "Actual / expected (total, origin years 1 to 9)",
                main = "Back-test: actual-to-expected ratio of the latest diagonal")
  abline(h = 1, lty = 2)
  text(bp, summ$ae_total, labels = summ$ae_total, pos = 3)
  dev.off()

  cat("\nDone. Please send output/step6_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
