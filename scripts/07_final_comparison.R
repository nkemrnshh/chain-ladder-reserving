# Project 4, step 7: bring the results together.
#
# Selected central estimate, fixed in advance (stated before step 6): chain-ladder with volume-weighted
# factors and a tail of 1.00. Bornhuetter-Ferguson and Cape Cod are cross-checks. The range comes from
# the bootstrap (step 4) and from the tail and averaging sensitivities (step 3).
# This script only reads the tables saved by steps 3 to 6. It runs no new model.
#
# Run from the project folder:
#   setwd("C:/Actuarial Projects/Chain Ladder Reserving")
#   source("scripts/07_final_comparison.R")
# Output: output/step7_log.txt, two CSV tables and two PNG charts in output/.

if (!dir.exists("output")) dir.create("output")
sink("output/step7_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  need <- c("output/03_chain_ladder_by_origin.csv", "output/03_tail_sensitivity.csv",
            "output/03_averaging_sensitivity.csv", "output/04_bootstrap_by_origin.csv",
            "output/04_bootstrap_total_simulations.rds", "output/05_bf_by_origin.csv",
            "output/06_backtest_summary.csv")
  missing <- need[!file.exists(need)]
  if (length(missing) > 0) stop("Missing files from earlier steps: ", paste(missing, collapse = ", "))

  cl <- read.csv("output/03_chain_ladder_by_origin.csv", stringsAsFactors = FALSE)
  tails <- read.csv("output/03_tail_sensitivity.csv")
  avg <- read.csv("output/03_averaging_sensitivity.csv", stringsAsFactors = FALSE)
  bt <- read.csv("output/04_bootstrap_by_origin.csv", stringsAsFactors = FALSE)
  bf <- read.csv("output/05_bf_by_origin.csv", stringsAsFactors = FALSE)
  back <- read.csv("output/06_backtest_summary.csv", stringsAsFactors = FALSE)
  sims <- readRDS("output/04_bootstrap_total_simulations.rds")$od_pois
  stopifnot(identical(as.character(bt$origin), as.character(bf$origin)))

  selected_total <- sum(cl$reserve)
  q <- quantile(sims, c(0.05, 0.25, 0.5, 0.75, 0.95, 0.995), names = FALSE)
  pos <- function(v) round(mean(sims <= v) * 100, 1)

  # ---- 1. By origin year ------------------------------------------------------------------------
  cat("== 1. Reserve by origin year ==\n")
  fin <- data.frame(origin = as.character(bt$origin), latest = bf$latest,
                    selected_chain_ladder = bt$cl_reserve, mack_se = bt$mack_se,
                    bootstrap_mean = bt$boot_mean, bootstrap_sd = bt$boot_sd, bootstrap_p95 = bt$p95,
                    bf_reserve = bf$bf_reserve, cape_cod_reserve = bf$cape_cod_reserve)
  print(fin, row.names = FALSE)
  write.csv(fin, "output/07_final_summary_by_origin.csv", row.names = FALSE)

  # ---- 2. Reserve ladder: every scenario for the total ------------------------------------------
  cat("\n\n== 2. Total reserve under each method and assumption ==\n")
  get_tail <- function(t) tails$total_reserve[abs(tails$tail - t) < 1e-9]
  ladder <- data.frame(
    scenario = c("Chain-ladder, volume-weighted, tail 1.00 (SELECTED)",
                 "Bootstrap mean (over-dispersed Poisson)",
                 "Bornhuetter-Ferguson, base prior", "Cape Cod",
                 avg$method[avg$method != avg$method[1]],
                 "Chain-ladder, tail 1.01", "Chain-ladder, tail 1.02", "Chain-ladder, tail 1.05",
                 "Chain-ladder, tail 1.10"),
    group = c("Selected", "Model", "Cross-check", "Cross-check",
              rep("Averaging", nrow(avg) - 1), rep("Tail", 4)),
    total_reserve = c(selected_total, bt$boot_mean[bt$origin == "Total"],
                      bf$bf_reserve[bf$origin == "Total"], bf$cape_cod_reserve[bf$origin == "Total"],
                      avg$total_reserve[-1], get_tail(1.01), get_tail(1.02), get_tail(1.05), get_tail(1.10)))
  ladder$change_vs_selected <- round(ladder$total_reserve / selected_total - 1, 3)
  ladder$percentile_in_bootstrap <- sapply(ladder$total_reserve, pos)
  ladder <- ladder[order(ladder$total_reserve), ]
  print(ladder, row.names = FALSE)
  write.csv(ladder, "output/07_reserve_ladder.csv", row.names = FALSE)

  # ---- 3. Back-test recap ------------------------------------------------------------------------
  cat("\n\n== 3. Back-test recap (from step 6) ==\n")
  print(back[, c("method", "ae_total", "mae", "rmse", "origins_actual_above")], row.names = FALSE)
  cat("All three methods expected fewer claims than emerged in the latest diagonal. This is one diagonal,\n")
  cat("so it does not justify changing the selected method.\n")

  # ---- 4. Conclusion ----------------------------------------------------------------------------
  cat("\n\n== 4. Selected estimate and range ==\n")
  cat("Selected best estimate (chain-ladder, tail 1.00):", format(round(selected_total), big.mark = ","), "\n")
  cat("Bootstrap 5th to 95th percentile:", format(round(q[1]), big.mark = ","), "to",
      format(round(q[5]), big.mark = ","), "\n")
  cat("Bootstrap 75th / 99.5th percentile:", format(round(q[4]), big.mark = ","), "/",
      format(round(q[6]), big.mark = ","), "\n")
  cat("Cross-checks (Bornhuetter-Ferguson to Cape Cod):",
      format(round(bf$bf_reserve[bf$origin == "Total"]), big.mark = ","), "to",
      format(round(bf$cape_cod_reserve[bf$origin == "Total"]), big.mark = ","), "\n")
  cat("Tail 1.00 to 1.05:", format(round(get_tail(1.00)), big.mark = ","), "to",
      format(round(get_tail(1.05)), big.mark = ","), "\n")
  cat("\nThe bootstrap range does not include the tail, the choice of method or a calendar-year effect.\n")
  cat("The tail sensitivity and the cross-checks are shown separately because the triangle cannot test them.\n")

  # ---- charts ------------------------------------------------------------------------------------
  png("output/07_reserve_ladder.png", width = 1800, height = 1100, res = 150)
  par(mar = c(5, 24, 4, 2))
  vals <- ladder$total_reserve / 1e6
  cols <- c(Selected = "black", Model = "grey40", "Cross-check" = "steelblue", Averaging = "darkorange",
            Tail = "firebrick")[ladder$group]
  dotchart(vals, labels = ladder$scenario, pch = 16, color = cols, xlim = c(min(q[1] / 1e6, min(vals)) - 1,
           max(vals) + 1), xlab = "Total reserve (millions, units as in the package data)",
           main = "GenIns total reserve under each method and assumption")
  usr <- par("usr")
  rect(q[1] / 1e6, usr[3], q[5] / 1e6, usr[4], col = adjustcolor("grey60", alpha.f = 0.25), border = NA)
  abline(v = selected_total / 1e6, lty = 2)
  legend("bottomright", legend = c("Selected", "Bootstrap mean", "Cross-check", "Averaging", "Tail",
                                   "Bootstrap 5th-95th percentile"),
         pch = c(16, 16, 16, 16, 16, 15), col = c("black", "grey40", "steelblue", "darkorange", "firebrick",
                                                    adjustcolor("grey60", alpha.f = 0.4)), cex = 0.8)
  dev.off()

  png("output/07_final_by_origin.png", width = 1600, height = 1000, res = 150)
  idx <- 2:10
  bp <- barplot(fin$selected_chain_ladder[idx] / 1e3, names.arg = idx, col = "grey75",
                ylim = c(0, max(fin$bootstrap_p95[idx]) / 1e3 * 1.08),
                xlab = "Origin year", ylab = "Reserve (thousands, units as in the package data)",
                main = "Selected reserve by origin year, with cross-checks and bootstrap 95th percentile")
  points(bp, fin$bf_reserve[idx] / 1e3, pch = 17, col = "steelblue", cex = 1.4)
  points(bp, fin$cape_cod_reserve[idx] / 1e3, pch = 15, col = "darkorange", cex = 1.2)
  points(bp, fin$bootstrap_p95[idx] / 1e3, pch = 25, bg = "firebrick", col = "firebrick", cex = 1.2)
  legend("topleft", legend = c("Chain-ladder (selected)", "Bornhuetter-Ferguson", "Cape Cod",
                               "Bootstrap 95th percentile"),
         pch = c(15, 17, 15, 25), col = c("grey75", "steelblue", "darkorange", "firebrick"),
         pt.bg = c(NA, NA, NA, "firebrick"), cex = 0.85)
  dev.off()

  cat("\nDone. Please send output/step7_log.txt and the two PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
