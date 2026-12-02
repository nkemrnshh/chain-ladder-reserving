# Project 4, step 1: look at the datasets that come with the ChainLadder package.
# Nothing is modelled here. The aim is to see what is available and pick ONE triangle
# that comes with premiums (needed for Bornhuetter-Ferguson later).
#
# Run from the project folder (forward slashes work on Windows):
#   setwd("C:/Projects/Chain Ladder Reserving")
#   source("scripts/01_inspect_data.R")
# Output: console text, output/step1_log.txt and output/step1_dataset_overview.csv

if (!requireNamespace("ChainLadder", quietly = TRUE)) install.packages("ChainLadder")
library(ChainLadder)

if (!dir.exists("output")) dir.create("output")
sink("output/step1_log.txt", split = TRUE)

tryCatch({
  cat("Working folder:", getwd(), "\n")
  cat("R version:", R.version.string, "\n")
  cat("ChainLadder version:", as.character(packageVersion("ChainLadder")), "\n\n")

  # 1. What does the package contain?
  res <- data(package = "ChainLadder")$results
  items <- data.frame(item = sub(" \\(.*$", "", res[, "Item"]),
                      title = res[, "Title"], stringsAsFactors = FALSE)
  items <- items[!duplicated(items$item), ]
  cat("Datasets listed by the package:", nrow(items), "\n")
  print(items, row.names = FALSE, right = FALSE)

  # 2. Load each one and describe it
  hint_words <- "premium|exposure|earned|volume|units"
  overview <- list()
  objects <- list()
  for (nm in items$item) {
    e <- new.env()
    loaded <- tryCatch({
      suppressWarnings(data(list = nm, package = "ChainLadder", envir = e))
      TRUE
    }, error = function(err) FALSE)
    if (!loaded || length(ls(e)) == 0) {
      overview[[nm]] <- data.frame(object = nm, kind = "could not load", shape = "",
                                   names = "", exposure_hint = NA, stringsAsFactors = FALSE)
      next
    }
    for (obj in ls(e)) {
      x <- get(obj, envir = e)
      objects[[obj]] <- x
      if (is.data.frame(x)) {
        kind <- "data.frame"
        shape <- paste(dim(x), collapse = " x ")
        nms <- names(x)
      } else if (is.list(x)) {
        kind <- "list"
        shape <- paste(length(x), "elements")
        nms <- names(x)
      } else if (is.matrix(x)) {
        kind <- paste(class(x), collapse = "/")
        shape <- paste(dim(x), collapse = " x ")
        nms <- colnames(x)
      } else {
        kind <- paste(class(x), collapse = "/")
        shape <- as.character(length(x))
        nms <- names(x)
      }
      nms_all <- paste(c(nms, names(attributes(x))), collapse = ", ")
      overview[[obj]] <- data.frame(object = obj, kind = kind, shape = shape,
                                    names = paste(nms, collapse = ", "),
                                    exposure_hint = grepl(hint_words, nms_all, ignore.case = TRUE),
                                    stringsAsFactors = FALSE)
    }
  }
  overview <- do.call(rbind, overview)
  rownames(overview) <- NULL
  cat("\n\nOverview of everything that loaded\n")
  print(overview, row.names = FALSE, right = FALSE)
  write.csv(overview, "output/step1_dataset_overview.csv", row.names = FALSE)

  # 3. Look closely at the ones most likely to be useful
  wanted <- unique(c(overview$object[which(overview$exposure_hint %in% TRUE)],
                     intersect(c("GenIns", "RAA", "MW2008", "MW2014", "UKMotor", "ABC", "auto"),
                               names(objects))))
  cat("\n\nDetail for", length(wanted), "objects:", paste(wanted, collapse = ", "), "\n")
  for (obj in wanted) {
    x <- objects[[obj]]
    cat("\n----", obj, "----\n")
    str(x, max.level = 1)
    if (is.data.frame(x)) {
      print(head(x, 12))
    } else if (is.matrix(x) && nrow(x) <= 15) {
      print(x)
    }
  }

  cat("\n\nObjects whose names suggest premiums or exposure:\n")
  print(overview$object[overview$exposure_hint %in% TRUE])
  cat("\nDone. Please send output/step1_log.txt.\n")
}, error = function(err) {
  cat("\nERROR:", conditionMessage(err), "\n")
}, finally = {
  sink()
})
