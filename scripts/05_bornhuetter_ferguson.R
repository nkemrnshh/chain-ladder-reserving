# Project 4, step 5: Bornhuetter-Ferguson (BF) and Cape Cod estimates, GenIns full triangle.
#
# GenIns has no premiums or other exposure, so the usual "premium x expected loss ratio" prior
# is not available. The a priori ultimate is therefore set by a stated rule, fixed here before
# the back-test in step 6:
#   BASE RULE: the a priori ultimate is the same for every origin year (the first-year claims are
#   fairly steady across origins, so volume is treated as roughly constant) and equals the average
#   chain-ladder ultimate of the four oldest origin years (the ones at least 87% developed).
# Sensitivity: a range of priors, plus the average of all chain-ladder ultimates and Cape Cod.
# BF ultimate = latest + prior ultimate x (1 - share of ultimate already reported).
# The locked hold-out file is NOT opened here.
#
# Run from the project folder:
#   setwd("C:/Actuarial Projects/Chain Ladder Reserving")
#   source("scripts/05_bornhuetter_ferguson.R")
# Output: output/step5_log.txt, two CSV tables and two PNG charts in output/.

library(ChainLadder)
if (!dir.exists("output")) dir.create("output")
sink("output/step5_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  data("GenIns", package = "ChainLadder")
  tri <- GenIns
  n <- nrow(tri)
  x <- matrix(as.numeric(tri), n, n, dimnames = dimnames(tri))
  latest <- vapply(1:n, function(i) x[i, n + 1 - i], numeric(1))

  # ---- chain-ladder pieces (volume-weighted factors, tail 1.00, as in step 3) --------------
  f <- vapply(1:(n - 1), function(j) {
    ok <- !is.na(x[, j + 1])
    sum(x[ok, j + 1]) / sum(x[ok, j])
  }, numeric(1))
  cdf <- rev(cumprod(rev(c(f, 1))))
  share <- 1 / cdf[n + 1 - (1:n)]          # share of ultimate reported, for each origin year
  cl_ult <- latest / share
  cl_res <- cl_ult - latest

  # ---- a priori ultimate ------------------------------------------------------------------------
  prior_rule <- mean(cl_ult[1:4])
  prior_all <- mean(cl_ult)
  cc_prior <- sum(latest) / sum(share)      # Cape Cod with equal exposure for every origin year
  bf <- function(prior) prior * (1 - share)

  cat("== 1. The a priori ultimate ==\n")
  cat("Share of ultimate reported, by origin year:\n")
  print(round(share, 4))
  cat("\nChain-ladder ultimates, origins 1 to 4:", paste(format(round(cl_ult[1:4]), big.mark = ","), collapse = ", "), "\n")
  cat("Base prior (mean of those four):          ", format(round(prior_rule), big.mark = ","), "\n")
  cat("Mean of all ten chain-ladder ultimates:   ", format(round(prior_all), big.mark = ","), "\n")
  cat("Cape Cod prior (equal exposure):          ", format(round(cc_prior), big.mark = ","), "\n")
  cat("First-year claims range from", format(min(x[, 1]), big.mark = ","), "to",
      format(max(x[, 1]), big.mark = ","), "across origin years (volume is not exactly constant).\n")

  # ---- by origin year -------------------------------------------------------------------------
  cat("\n\n== 2. Reserve by origin year ==\n")
  tab <- data.frame(origin = as.character(1:n), latest = latest, share_reported = round(share, 4),
                    cl_reserve = round(cl_res), bf_reserve = round(bf(prior_rule)),
                    cape_cod_reserve = round(bf(cc_prior)))
  tab$bf_minus_cl <- tab$bf_reserve - tab$cl_reserve
  tab <- rbind(tab, data.frame(origin = "Total", latest = sum(latest), share_reported = NA,
                               cl_reserve = sum(tab$cl_reserve), bf_reserve = sum(tab$bf_reserve),
                               cape_cod_reserve = sum(tab$cape_cod_reserve),
                               bf_minus_cl = sum(tab$bf_minus_cl)))
  print(tab, row.names = FALSE)
  write.csv(tab, "output/05_bf_by_origin.csv", row.names = FALSE)

  # ---- sensitivity to the prior ---------------------------------------------------------------
  cat("\n\n== 3. Sensitivity of the BF reserve to the a priori ultimate ==\n")
  priors <- data.frame(
    prior_name = c("4.0 million", "4.5 million", "Base rule (mean of origins 1-4)", "5.0 million",
                   "Cape Cod", "Mean of all chain-ladder ultimates", "5.5 million", "6.0 million"),
    prior = c(4.0e6, 4.5e6, prior_rule, 5.0e6, cc_prior, prior_all, 5.5e6, 6.0e6))
  priors <- priors[order(priors$prior), ]
  priors$total_reserve <- round(sapply(priors$prior, function(p) sum(bf(p))))
  priors$origins_8_to_10 <- round(sapply(priors$prior, function(p) sum(bf(p)[8:10])))
  priors$change_vs_cl_total <- round(priors$total_reserve / sum(cl_res) - 1, 3)
  priors$prior <- round(priors$prior)
  print(priors, row.names = FALSE)
  write.csv(priors, "output/05_prior_sensitivity.csv", row.names = FALSE)
  breakeven <- sum(cl_res) / sum(1 - share)
  cat("\nChain-ladder total reserve:", format(round(sum(cl_res)), big.mark = ","), "\n")
  cat("The prior at which BF gives the same total as chain-ladder:", format(round(breakeven), big.mark = ","), "\n")
  cat("Origins 8 to 10 account for", round(sum(bf(prior_rule)[8:10]) / sum(bf(prior_rule)) * 100),
      "% of the BF total with the base prior.\n")

  # ---- where do these sit in the bootstrap distribution? ------------------------------------
  if (file.exists("output/04_bootstrap_total_simulations.rds")) {
    sims <- readRDS("output/04_bootstrap_total_simulations.rds")$od_pois
    pos <- function(v) round(mean(sims <= v) * 100, 1)
    cat("\n\n== 4. Position in the step 4 bootstrap distribution (over-dispersed Poisson) ==\n")
    pts <- c("BF, base prior" = sum(bf(prior_rule)), "Cape Cod" = sum(bf(cc_prior)),
             "Chain-ladder" = sum(cl_res),
             "Chain-ladder with tail 1.05" = sum(cl_ult * 1.05 - latest),
             "Chain-ladder with tail 1.10" = sum(cl_ult * 1.10 - latest))
    print(data.frame(estimate = names(pts), total_reserve = round(pts),
                     percentile_in_bootstrap = sapply(pts, pos), row.names = NULL), row.names = FALSE)
  }

  cat("\n\nBF gives no standard error here: it is a point estimate whose spread depends on how much the\n")
  cat("prior is trusted. The prior is the main assumption, and it is not tested by the triangle.\n")

  # ---- charts ----------------------------------------------------------------------------------
  png("output/05_reserve_by_method.png", width = 1600, height = 1000, res = 150)
  bars <- rbind(tab$cl_reserve[2:n], tab$bf_reserve[2:n], tab$cape_cod_reserve[2:n]) / 1e3
  barplot(bars, beside = TRUE, names.arg = 2:n, col = c("grey25", "grey60", "grey88"),
          xlab = "Origin year", ylab = "Reserve (thousands, units as in the package data)",
          main = "Reserve by origin year: chain-ladder, Bornhuetter-Ferguson and Cape Cod")
  legend("topleft", legend = c("Chain-ladder", "BF (base prior)", "Cape Cod"),
         fill = c("grey25", "grey60", "grey88"))
  dev.off()

  png("output/05_bf_prior_sensitivity.png", width = 1600, height = 1000, res = 150)
  pr <- seq(3.5e6, 6.5e6, by = 0.05e6)
  plot(pr / 1e6, sapply(pr, function(p) sum(bf(p))) / 1e6, type = "l", lwd = 2,
       xlab = "A priori ultimate per origin year (millions)", ylab = "Total BF reserve (millions)",
       main = "Total BF reserve against the a priori ultimate")
  abline(h = sum(cl_res) / 1e6, lty = 2)
  abline(v = prior_rule / 1e6, lty = 3)
  legend("topleft", legend = c("BF total", "Chain-ladder total", "Base prior"), lty = c(1, 2, 3), lwd = c(2, 1, 1))
  dev.off()

  cat("\nDone. Please send output/step5_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
