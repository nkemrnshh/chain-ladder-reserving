# Project 4, step 4: bootstrap distribution of the chain-ladder reserve (GenIns, full triangle).
#
# Method: the package's BootChainLadder (England and Pearson style bootstrap of Pearson residuals,
# then a process-error step). Run twice, once with an over-dispersed Poisson process distribution
# and once with a gamma one. 10,000 simulations each, fixed seed 2026.
# Compared with the Mack standard errors from step 3. The locked hold-out file is NOT opened.
#
# Run from the project folder:
#   setwd("C:/Actuarial Projects/Chain Ladder Reserving")
#   source("scripts/04_bootstrap.R")
# Output: output/step4_log.txt, two CSV tables, one RDS of the simulated totals and two PNG charts.

library(ChainLadder)
if (!dir.exists("output")) dir.create("output")
sink("output/step4_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  data("GenIns", package = "ChainLadder")
  tri <- GenIns
  n <- nrow(tri)
  x <- matrix(as.numeric(tri), n, n, dimnames = dimnames(tri))
  latest <- vapply(1:n, function(i) x[i, n + 1 - i], numeric(1))
  R_SIM <- 10000
  qs <- c(0.5, 0.75, 0.95, 0.995)

  # Chain-ladder and Mack (package default sigma rule, as in step 3) for comparison
  M <- MackChainLadder(tri, weights = 1, alpha = 1, est.sigma = "log-linear", tail = FALSE)
  cl_reserve <- M$FullTriangle[, n] - latest
  mack_se <- M$Mack.S.E[, n]
  mack_total_se <- M$Total.Mack.S.E

  cat("== Chain-ladder and Mack (from step 3) ==\n")
  cat("Total reserve:", format(round(sum(cl_reserve)), big.mark = ","),
      " Mack total s.e.:", format(round(mack_total_se), big.mark = ","), "\n\n")

  # ---- bootstrap runs ------------------------------------------------------------------------
  run_boot <- function(distr) BootChainLadder(tri, R = R_SIM, process.distr = distr, seed = 2026)
  summarise <- function(B) {
    by <- matrix(B$IBNR.ByOrigin, nrow = n)          # one column per simulation
    if (ncol(by) != R_SIM) {
      stop("Unexpected layout of IBNR.ByOrigin: dim = ", paste(dim(B$IBNR.ByOrigin), collapse = " x "))
    }
    list(by = by, tot = colSums(by))
  }
  skew <- function(v) mean((v - mean(v))^3) / sd(v)^3

  cat("Running the bootstrap (10,000 simulations each)...\n")
  B_pois <- run_boot("od.pois")
  B_gam <- run_boot("gamma")
  S_pois <- summarise(B_pois)
  S_gam <- summarise(B_gam)
  cat("Done.\n\n")

  # ---- 1. By origin year (over-dispersed Poisson) ----------------------------------------------
  cat("== 1. Reserve by origin year: bootstrap (over-dispersed Poisson) against Mack ==\n")
  by_tab <- do.call(rbind, lapply(1:n, function(i) {
    v <- S_pois$by[i, ]
    pq <- quantile(v, qs, names = FALSE)
    data.frame(origin = as.character(i), cl_reserve = round(cl_reserve[i]),
               boot_mean = round(mean(v)), boot_sd = round(sd(v)),
               boot_cv = round(ifelse(mean(v) > 0, sd(v) / mean(v), NA), 3),
               p75 = round(pq[2]), p95 = round(pq[3]), p995 = round(pq[4]),
               mack_se = round(mack_se[i]),
               mack_cv = round(ifelse(cl_reserve[i] > 0, mack_se[i] / cl_reserve[i], NA), 3))
  }))
  pt <- quantile(S_pois$tot, qs, names = FALSE)
  by_tab <- rbind(by_tab, data.frame(origin = "Total", cl_reserve = round(sum(cl_reserve)),
                                     boot_mean = round(mean(S_pois$tot)), boot_sd = round(sd(S_pois$tot)),
                                     boot_cv = round(sd(S_pois$tot) / mean(S_pois$tot), 3),
                                     p75 = round(pt[2]), p95 = round(pt[3]), p995 = round(pt[4]),
                                     mack_se = round(mack_total_se),
                                     mack_cv = round(mack_total_se / sum(cl_reserve), 3)))
  print(by_tab, row.names = FALSE)
  write.csv(by_tab, "output/04_bootstrap_by_origin.csv", row.names = FALSE)

  # ---- 2. Total reserve: distribution summary and sensitivity to the process distribution -----
  cat("\n\n== 2. Total reserve distribution ==\n")
  dist_row <- function(label, tot) {
    pq <- quantile(tot, qs, names = FALSE)
    data.frame(source = label, mean = round(mean(tot)), sd = round(sd(tot)),
               cv = round(sd(tot) / mean(tot), 3), skewness = round(skew(tot), 2),
               p50 = round(pq[1]), p75 = round(pq[2]), p95 = round(pq[3]), p995 = round(pq[4]))
  }
  mu <- sum(cl_reserve)
  normal_row <- data.frame(source = "Mack, normal approximation", mean = round(mu),
                           sd = round(mack_total_se), cv = round(mack_total_se / mu, 3), skewness = 0,
                           p50 = round(mu), p75 = round(mu + qnorm(0.75) * mack_total_se),
                           p95 = round(mu + qnorm(0.95) * mack_total_se),
                           p995 = round(mu + qnorm(0.995) * mack_total_se))
  dist_tab <- rbind(dist_row("Bootstrap, over-dispersed Poisson", S_pois$tot),
                    dist_row("Bootstrap, gamma", S_gam$tot), normal_row)
  print(dist_tab, row.names = FALSE)
  write.csv(dist_tab, "output/04_bootstrap_total_comparison.csv", row.names = FALSE)

  cat("\nMargin above the mean (over-dispersed Poisson bootstrap):\n")
  m0 <- mean(S_pois$tot)
  cat("  75th percentile: ", round((pt[2] / m0 - 1) * 100, 1), "%\n", sep = "")
  cat("  95th percentile: ", round((pt[3] / m0 - 1) * 100, 1), "%\n", sep = "")
  cat("  99.5th percentile: ", round((pt[4] / m0 - 1) * 100, 1), "%\n", sep = "")
  cat("\nThe bootstrap covers parameter and process risk under the model and does NOT include the tail,\n")
  cat("model error or calendar-year effects. The tail table from step 3 is not part of these ranges.\n")
  saveRDS(list(od_pois = S_pois$tot, gamma = S_gam$tot), "output/04_bootstrap_total_simulations.rds")

  # ---- 3. Charts ------------------------------------------------------------------------------
  png("output/04_bootstrap_total_distribution.png", width = 1600, height = 1000, res = 150)
  tot_m <- S_pois$tot / 1e6
  hist(tot_m, breaks = 60, freq = FALSE, col = "grey85", border = "white",
       xlab = "Total reserve (millions, units as in the package data)", ylab = "Density",
       main = "GenIns: bootstrap distribution of the total reserve (over-dispersed Poisson)")
  abline(v = sum(cl_reserve) / 1e6, lwd = 2)
  abline(v = pt[3] / 1e6, lty = 2, lwd = 2)
  abline(v = pt[4] / 1e6, lty = 3, lwd = 2)
  legend("topright", legend = c("Chain-ladder reserve", "95th percentile", "99.5th percentile"),
         lty = c(1, 2, 3), lwd = 2)
  dev.off()

  png("output/04_bootstrap_vs_mack_by_origin.png", width = 1600, height = 1000, res = 150)
  bars <- rbind(by_tab$boot_sd[2:n], by_tab$mack_se[2:n]) / 1e3
  barplot(bars, beside = TRUE, names.arg = 2:n, col = c("grey40", "grey80"),
          xlab = "Origin year", ylab = "Standard deviation / standard error (thousands)",
          main = "Uncertainty by origin year: bootstrap against Mack")
  legend("topleft", legend = c("Bootstrap (over-dispersed Poisson)", "Mack"), fill = c("grey40", "grey80"))
  dev.off()

  cat("\nDone. Please send output/step4_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
