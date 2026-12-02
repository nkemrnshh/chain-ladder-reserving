# Project 4, step 3: chain-ladder reserve and Mack standard errors on the FULL GenIns triangle.
#
# Choices (made in step 2, on the training triangle, before the locked diagonal is used):
#   - volume-weighted age-to-age factors from all origin years
#   - base tail factor 1.00 (usual treatment for this triangle), with a sensitivity table
#   - no calendar-year adjustment (no consistent pattern in the step 2 check)
# The locked hold-out file is NOT opened here.
#
# Run from the project folder:
#   setwd("C:/Actuarial Projects/Chain Ladder Reserving")
#   source("scripts/03_chain_ladder_mack.R")
# Output: output/step3_log.txt, three CSV tables and two PNG charts in output/.

library(ChainLadder)
if (!dir.exists("output")) dir.create("output")
sink("output/step3_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  data("GenIns", package = "ChainLadder")
  tri <- GenIns
  n <- nrow(tri)
  x <- matrix(as.numeric(tri), n, n, dimnames = dimnames(tri))
  latest <- vapply(1:n, function(i) x[i, n + 1 - i], numeric(1))

  # ---- helper functions (own implementation, used to cross-check the package) -------------
  factors_by <- function(tr, type = "vw") {
    k <- ncol(tr)
    vapply(1:(k - 1), function(j) {
      ok <- !is.na(tr[, j + 1])
      num <- tr[ok, j + 1]
      den <- tr[ok, j]
      last3 <- tail(seq_along(num), 3)
      switch(type,
             vw = sum(num) / sum(den),
             simple = mean(num / den),
             latest = (num / den)[length(num)],
             vw3 = sum(num[last3]) / sum(den[last3]))
    }, numeric(1))
  }
  cdf_by <- function(f, tail = 1) rev(cumprod(rev(c(f, tail))))   # development to ultimate, by dev year
  ultimate_by <- function(tr, f, tail = 1) {
    k <- nrow(tr)
    lat <- vapply(1:k, function(i) tr[i, k + 1 - i], numeric(1))
    lat * cdf_by(f, tail)[k + 1 - (1:k)]
  }

  # ---- 1. Chain-ladder (own calculation) ------------------------------------------------------
  cat("== 1. Chain-ladder, volume-weighted factors, tail 1.00 ==\n")
  f <- factors_by(x, "vw")
  cdf <- cdf_by(f, 1)
  ult <- ultimate_by(x, f, 1)
  cat("Volume-weighted age-to-age factors:\n")
  print(round(f, 4))
  dev_pattern <- data.frame(dev_year = 1:n, cdf_to_ultimate = round(cdf, 4),
                            share_developed = round(1 / cdf, 4))
  cat("\nDevelopment pattern (share of ultimate claims reported by each development year):\n")
  print(dev_pattern, row.names = FALSE)
  by_origin <- data.frame(origin = 1:n, latest = latest, ultimate = round(ult),
                          reserve = round(ult - latest), share_developed = round(latest / ult, 4))
  cat("\nBy origin year:\n")
  print(by_origin, row.names = FALSE)
  cat("\nTotal latest:", format(sum(latest), big.mark = ","),
      " total ultimate:", format(round(sum(ult)), big.mark = ","),
      " TOTAL RESERVE:", format(round(sum(ult - latest)), big.mark = ","), "\n")
  write.csv(data.frame(dev_pattern), "output/03_development_pattern.csv", row.names = FALSE)

  # ---- 2. Mack's method (package) -------------------------------------------------------------
  cat("\n\n== 2. Mack standard errors ==\n")
  M_ll <- MackChainLadder(tri, weights = 1, alpha = 1, est.sigma = "log-linear", tail = FALSE)
  M_mk <- MackChainLadder(tri, weights = 1, alpha = 1, est.sigma = "Mack", tail = FALSE)
  cat("Largest difference between my ultimates and the package's:",
      max(abs(M_ll$FullTriangle[, n] - ult)), "(should be about 0)\n\n")

  mack_table <- function(M) {
    u <- M$FullTriangle[, n]
    se <- M$Mack.S.E[, n]
    data.frame(origin = 1:n, latest = latest, ultimate = round(u), reserve = round(u - latest),
               mack_se = round(se), cv = round(ifelse(u - latest > 0, se / (u - latest), NA), 3))
  }
  tab_ll <- mack_table(M_ll)
  tab_mk <- mack_table(M_mk)

  cat("Package default (sigma for the last factor from a log-linear fit):\n")
  print(tab_ll, row.names = FALSE)
  cat("Total reserve:", format(round(sum(tab_ll$reserve)), big.mark = ","),
      " total Mack s.e.:", format(round(M_ll$Total.Mack.S.E), big.mark = ","),
      " CV:", round(M_ll$Total.Mack.S.E / sum(tab_ll$reserve), 3), "\n")
  cat("Sigma estimates:", paste(round(M_ll$sigma, 1), collapse = " "), "\n")

  cat("\nMack's original rule for the last sigma (sensitivity):\n")
  print(tab_mk, row.names = FALSE)
  cat("Total reserve:", format(round(sum(tab_mk$reserve)), big.mark = ","),
      " total Mack s.e.:", format(round(M_mk$Total.Mack.S.E), big.mark = ","),
      " CV:", round(M_mk$Total.Mack.S.E / sum(tab_mk$reserve), 3), "\n")
  cat("Sigma estimates:", paste(round(M_mk$sigma, 1), collapse = " "), "\n")
  cat("\nThe Mack standard errors cover process and parameter risk under the model. They do not include\n")
  cat("tail uncertainty, model error or calendar-year effects.\n")
  write.csv(tab_ll, "output/03_chain_ladder_by_origin.csv", row.names = FALSE)

  # ---- 3. Sensitivity to the averaging method ----------------------------------------------
  cat("\n\n== 3. Sensitivity of the total reserve to the averaging method (tail 1.00) ==\n")
  types <- c(vw = "Volume-weighted, all years (base)", simple = "Simple average, all years",
             latest = "Latest diagonal only", vw3 = "Volume-weighted, last 3 years")
  avg_tab <- do.call(rbind, lapply(names(types), function(tp) {
    ff <- factors_by(x, tp)
    r <- sum(ultimate_by(x, ff, 1) - latest)
    data.frame(method = types[[tp]], total_reserve = round(r))
  }))
  avg_tab$change_vs_base <- round(avg_tab$total_reserve / avg_tab$total_reserve[1] - 1, 4)
  print(avg_tab, row.names = FALSE)
  write.csv(avg_tab, "output/03_averaging_sensitivity.csv", row.names = FALSE)

  # ---- 4. Sensitivity to the tail factor ---------------------------------------------------
  cat("\n\n== 4. Sensitivity of the total reserve to the tail factor (volume-weighted factors) ==\n")
  tails <- c(1.00, 1.01, 1.02, 1.05, 1.10)
  tail_tab <- data.frame(tail = tails,
                         total_reserve = round(sapply(tails, function(tl) sum(ultimate_by(x, f, tl) - latest))))
  tail_tab$change_vs_base <- round(tail_tab$total_reserve / tail_tab$total_reserve[1] - 1, 4)
  print(tail_tab, row.names = FALSE)
  cat("The tail is an assumption the triangle cannot test. It is the largest single driver of the total.\n")
  write.csv(tail_tab, "output/03_tail_sensitivity.csv", row.names = FALSE)

  # ---- 5. Charts ------------------------------------------------------------------------------
  png("output/03_reserve_by_origin.png", width = 1600, height = 1000, res = 150)
  bp <- barplot(tab_ll$reserve, names.arg = tab_ll$origin,
                ylim = c(0, max(tab_ll$reserve + tab_ll$mack_se) * 1.1),
                xlab = "Origin year", ylab = "Chain-ladder reserve (units as in the package data)",
                main = "GenIns: chain-ladder reserve by origin year, with +/- 1 Mack standard error")
  arrows(bp, pmax(tab_ll$reserve - tab_ll$mack_se, 0), bp, tab_ll$reserve + tab_ll$mack_se,
         angle = 90, code = 3, length = 0.05)
  dev.off()

  tryCatch({
    png("output/03_mack_diagnostics.png", width = 1800, height = 2200, res = 150)
    plot(M_ll, lattice = FALSE)
    dev.off()
  }, error = function(e) {
    try(dev.off(), silent = TRUE)
    cat("\nThe Mack diagnostic chart could not be drawn:", conditionMessage(e), "\n")
  })

  cat("\nDone. Please send output/step3_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
