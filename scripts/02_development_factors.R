# Project 4, step 2: lock the latest diagonal, then development factors and diagnostics.
#
# Triangle: GenIns from the ChainLadder package (10 x 10, cumulative claims).
# The newest diagonal is set aside as a hold-out for the back-test in step 6. Every choice in
# this step is made on the remaining training triangle (9 x 9).
#
# Run from the project folder:
#   setwd("C:/Actuarial Projects/Chain Ladder Reserving")
#   source("scripts/02_development_factors.R")
# Output: output/step2_log.txt, output/train_triangle.rds, output/LOCKED_holdout_do_not_open.rds,
#         output/02_age_to_age_training.csv, output/02_calendar_year_check.csv and three PNG charts.

library(ChainLadder)
if (!dir.exists("output")) dir.create("output")
sink("output/step2_log.txt", split = TRUE)
options(scipen = 10)

tryCatch({
  # ---- 1. Structure checks on the full triangle (no model, no choices) ----------------------
  data("GenIns", package = "ChainLadder")
  tri <- GenIns
  n <- nrow(tri)
  x <- matrix(as.numeric(tri), n, n, dimnames = dimnames(tri))   # plain numeric matrix

  cat("== 1. Structure checks on GenIns ==\n")
  observed <- outer(1:n, 1:n, function(i, j) i + j <= n + 1)
  cat("Rows x columns:", n, "x", ncol(x), "\n")
  cat("All cells inside the triangle are filled:", all(!is.na(x[observed])), "\n")
  cat("All cells outside the triangle are empty:", all(is.na(x[!observed])), "\n")
  incr <- x
  incr[, 2:n] <- x[, 2:n] - x[, 1:(n - 1)]
  cat("Negative incremental amounts:", sum(incr < 0, na.rm = TRUE), "\n\n")

  # ---- 2. Lock the latest diagonal ------------------------------------------------------------
  cat("== 2. Lock the latest diagonal ==\n")
  train_full <- x
  for (i in 1:n) train_full[i, n + 1 - i] <- NA
  train <- train_full[1:(n - 1), 1:(n - 1)]
  holdout <- data.frame(origin = 1:(n - 1),
                        dev = (n + 1) - (1:(n - 1)),
                        value = sapply(1:(n - 1), function(i) x[i, n + 1 - i]))
  saveRDS(train, "output/train_triangle.rds")
  saveRDS(holdout, "output/LOCKED_holdout_do_not_open.rds")
  m <- nrow(train)
  cat("Training triangle:", m, "x", ncol(train),
      "(latest diagonal and the newest origin year removed)\n")
  cat("The removed diagonal is saved in output/LOCKED_holdout_do_not_open.rds.\n")
  cat("Do not open that file until step 6.\n\n")
  cat("Training triangle (cumulative):\n")
  print(train)

  # ---- 3. Age-to-age factors on the training triangle ----------------------------------------
  cat("\n== 3. Age-to-age factors (training triangle only) ==\n")
  ata_table <- function(tr) {
    k <- ncol(tr)
    out <- lapply(1:(k - 1), function(j) {
      ok <- !is.na(tr[, j + 1])
      num <- tr[ok, j + 1]
      den <- tr[ok, j]
      ratios <- num / den
      last3 <- tail(seq_along(ratios), 3)
      data.frame(from = j, to = j + 1, n_obs = length(ratios),
                 simple = mean(ratios),
                 vol_weighted = sum(num) / sum(den),
                 latest = ratios[length(ratios)],
                 vw_last3 = sum(num[last3]) / sum(den[last3]),
                 min = min(ratios), max = max(ratios),
                 sd = if (length(ratios) > 1) sd(ratios) else NA_real_)
    })
    do.call(rbind, out)
  }
  tab <- ata_table(train)
  print(round(tab, 4), row.names = FALSE)
  write.csv(tab, "output/02_age_to_age_training.csv", row.names = FALSE)

  chk <- tryCatch({
    a <- ChainLadder::ata(as.triangle(train))
    ref <- as.numeric(attr(a, "vwtd"))
    max(abs(ref[1:(m - 1)] - tab$vol_weighted))
  }, error = function(e) NA_real_)
  cat("\nLargest difference from ChainLadder::ata volume-weighted factors:", chk,
      "(should be about 0; NA means the cross-check could not run)\n")

  # ---- 4. Calendar-year check ----------------------------------------------------------------
  cat("\n== 4. Calendar-year check ==\n")
  fac <- do.call(rbind, lapply(1:(m - 1), function(j) {
    ok <- which(!is.na(train[, j + 1]))
    data.frame(origin = ok, from = j, calendar = ok + j, factor = train[ok, j + 1] / train[ok, j])
  }))
  fac$relative <- fac$factor / tab$vol_weighted[fac$from]
  cal <- do.call(rbind, lapply(split(fac, fac$calendar), function(d)
    data.frame(calendar = d$calendar[1], n_factors = nrow(d),
               mean_relative_to_average = mean(d$relative))))
  print(round(cal, 4), row.names = FALSE)
  write.csv(cal, "output/02_calendar_year_check.csv", row.names = FALSE)
  cat("Each factor is divided by the volume-weighted average for its development year, then averaged by\n")
  cat("calendar year. Values well above or below 1 for several years in a row would suggest a calendar-year\n")
  cat("effect such as inflation or a change in claims handling. Early years rest on one or two factors.\n")

  # ---- 5. Exploratory tail fit (not a decision) ----------------------------------------------
  cat("\n== 5. Exploratory tail fit ==\n")
  use <- tab$from >= 3 & tab$vol_weighted > 1
  fit <- lm(log(vol_weighted - 1) ~ from, data = tab[use, ])
  a0 <- unname(coef(fit)[1])
  b0 <- unname(coef(fit)[2])
  future <- m:(m + 60)
  tail_implied <- prod(1 + exp(a0 + b0 * future))
  cat("Fit: log(factor - 1) = a + b * development year, using years", min(tab$from[use]), "to",
      max(tab$from[use]), "\n")
  cat("a =", round(a0, 4), " b =", round(b0, 4), " R-squared =", round(summary(fit)$r.squared, 3), "\n")
  cat("Implied tail factor beyond development year", m, ":", round(tail_implied, 4), "\n")
  cat("This rests on", sum(use), "points and is unstable. It is shown for the tail sensitivity in step 3,\n")
  cat("not as the chosen tail.\n")

  # ---- 6. Charts ------------------------------------------------------------------------------
  pal <- hcl.colors(m, "viridis")

  png("output/02_cumulative_by_development_year.png", width = 1600, height = 1000, res = 150)
  matplot(1:m, t(train), type = "b", pch = 16, lty = 1, col = pal,
          xlab = "Development year", ylab = "Cumulative claims (units as in the package data)",
          main = "GenIns training triangle: cumulative claims by origin year")
  legend("bottomright", legend = paste("Origin", 1:m), col = pal, lty = 1, pch = 16, cex = 0.75, ncol = 2)
  dev.off()

  png("output/02_age_to_age_factors.png", width = 1600, height = 1000, res = 150)
  plot(fac$from, fac$factor, log = "y", pch = 16, col = pal[fac$origin], xaxt = "n",
       xlab = "Development year (factor from this year to the next)",
       ylab = "Age-to-age factor (log scale)",
       main = "Individual age-to-age factors and the volume-weighted average")
  axis(1, at = 1:(m - 1))
  lines(tab$from, tab$vol_weighted, type = "b", pch = 3, lwd = 2)
  legend("topright", legend = c(paste("Origin", 1:m), "Volume-weighted average"),
         col = c(pal, "black"), pch = c(rep(16, m), 3), lty = c(rep(NA, m), 1), cex = 0.7, ncol = 2)
  dev.off()

  png("output/02_tail_fit.png", width = 1600, height = 1000, res = 150)
  plot(tab$from, tab$vol_weighted - 1, log = "y", pch = 16, xlim = c(1, m + 3),
       xlab = "Development year (factor from this year to the next)",
       ylab = "Volume-weighted factor minus 1 (log scale)",
       main = "Exploratory tail fit: how fast do the factors fall towards 1?")
  xs <- 3:(m + 3)
  lines(xs, exp(a0 + b0 * xs), lty = 2)
  legend("topright", legend = c("Observed", "Fitted from year 3"), pch = c(16, NA), lty = c(NA, 2))
  dev.off()

  cat("\nDone. Please send output/step2_log.txt and the three PNG files in output/.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
