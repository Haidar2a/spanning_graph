suppressPackageStartupMessages({ library(igraph); library(parallel) })
NC <- 6L; dir.create("data/vt_catalog_26_types_by_degree", showWarnings = FALSE)
all_types <- readRDS("data/vt_catalog_26.rds")
canonN <- function(g) { el <- as_edgelist(permute(g, canonical_permutation(g)$labeling), names = FALSE)
  paste(sort(paste(pmin(el[, 1], el[, 2]), pmax(el[, 1], el[, 2]), sep = "-")), collapse = ",") }
tot_in <- 0; tot_out <- 0
for (d in 2:24) {
  ty <- all_types[sapply(all_types, `[[`, "d") == d]
  key <- unlist(mclapply(ty, function(t) canonN(make_graph(as.vector(t(t$edges)), n = 26, directed = FALSE)), mc.cores = NC))
  keep <- ty[!duplicated(key)]
  stopifnot(all(sapply(keep, function(t) nrow(t$edges)) == 13 * d))
  saveRDS(keep, sprintf("data/vt_catalog_26_types_by_degree/d%02d.rds", d))
  cat(sprintf("d=%2d  entries %6d  types %5d\n", d, length(ty), length(keep)))
  tot_in <- tot_in + length(ty); tot_out <- tot_out + length(keep); rm(ty, key, keep); invisible(gc())
}
cat("total entries", tot_in, " total types", tot_out, "\n")
