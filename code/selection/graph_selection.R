# Can a structural property select a good regular graph for k = 10?
# Run from the repository root:  Rscript code/selection/graph_selection.R
# The SVM, data and coupling functions are taken unchanged from the main experiment scripts.
#
# Selection protocol (fixed before the results were seen):
#   1. On the simulation only, Spearman correlation of each property with the mean
#      accuracy of a graph type, separately for d = 3, 4, 5, 6.
#   2. Eligible properties have the same sign in all four degrees; the one with the
#      largest mean |rho| is selected, its sign giving the preferred direction.
#   3. Ties between graphs: lower Kirchhoff index, then larger lambda2, then catalog order.
#   4. The chosen graphs are then evaluated on MNIST and Catalan.

suppressPackageStartupMessages({ library(igraph); library(parallel) })

N_RUNS    <- 20L
N_LAB     <- 1000L          # labelings per graph type (all of them if fewer exist)
DEGREES   <- 3:6
LAB_SEED  <- 2024L
DATASETS  <- c("simulation", "mnist", "catalan")
N_CORES   <- max(1L, detectCores() - 2L)
CACHE_DIR <- "results/graph_selection/cache"
OUT_DIR   <- "results/real/summary/graph_selection"
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Evaluate only the named top-level definitions of a script (and cppFunction if asked).
load_defs <- function(file, names, cpp = FALSE) {
  env <- new.env(parent = globalenv())
  for (ex in parse(file)) {
    if (is.call(ex) && identical(ex[[1]], as.name("<-")) && is.name(ex[[2]]) &&
        as.character(ex[[2]]) %in% names) eval(ex, env)
    if (cpp && is.call(ex) && identical(ex[[1]], as.name("cppFunction")))
      Rcpp::cppFunction(ex[[2]], env = env)
  }
  env
}
SVM_DEFS <- c("BASE_SEED", "TUNE_MODE", "TUNE_FOLDS", "PLATT_CV", "PLATT_FOLDS", "MIN_PROB",
              "C_GRID", "G_GRID", "TUNE_METRIC", "PROB_METHOD", "PLATT_PRIOR", "make_edge_id",
              "rbf_K", "svm_dual", "svm_score", "platt_fit", "platt_prob", "stratified_folds",
              "cv_grid", "tune_svm", "cv_decision_values", "build_r")

# ---- stage 1: L2-SVM pairwise probabilities ------------------------------------------
train_job <- function(job) {
  f <- file.path(CACHE_DIR, sprintf("r_%s_%02d.rds", job$data, job$run))
  if (file.exists(f)) return(f)
  suppressPackageStartupMessages(library(quadprog))
  r <- job$run
  if (job$data == "simulation") {
    env <- load_defs("code/simulation/vt_vs_nonvt_10.R",
                     c(SVM_DEFS, "mk", "N_TRAIN", "N_TEST", "min_angle_deg", "tammes_numeric",
                       "rvmf_3d", "gen_vmf"))
    centers <- env$tammes_numeric(10L)
    tr <- env$gen_vmf(10L, centers, 8, env$N_TRAIN, env$BASE_SEED + r)
    te <- env$gen_vmf(10L, centers, 8, env$N_TEST,  env$BASE_SEED + r + 1000L)
  } else {
    env <- load_defs("code/real_data/coupling_experiment.R", c(SVM_DEFS, "read_libsvm", "data_files"))
    env$DATA_DIR <- "data/splits"; env$DATA_NAME <- job$data
    n_feat <- max(sapply(seq_len(N_RUNS), function(i) max(sapply(readLines(env$data_files(i)[1]),
      function(l) max(as.integer(sub(":.*", "", strsplit(l, " ", fixed = TRUE)[[1]][-1])))))))
    fl <- env$data_files(r)
    tr <- env$read_libsvm(fl[1], n_feat); te <- env$read_libsvm(fl[2], n_feat)
    if (min(tr$y, te$y) == 0L) { tr$y <- tr$y + 1L; te$y <- te$y + 1L }
  }
  ed <- env$make_edge_id(10L)
  pairs <- lapply(seq_len(ed$NP), function(i) ed$pairs[, i])
  b <- env$build_r(tr$X, tr$y, te$X, "L2", 10L, pairs, seed = env$BASE_SEED + r + 22L)
  saveRDS(list(r = b$r, yte = te$y), f)
  f
}

# ---- graphs ----------------------------------------------------------------------------
EDGE_ID <- matrix(0L, 10, 10); PAIRS <- combn(10L, 2L)
for (i in seq_len(ncol(PAIRS))) EDGE_ID[PAIRS[1, i], PAIRS[2, i]] <- EDGE_ID[PAIRS[2, i], PAIRS[1, i]] <- i

CAT <- read.csv("data/graph_catalog_k10/regular_types_k10.csv", stringsAsFactors = FALSE)
CAT <- CAT[CAT$d %in% DEGREES, ]
edge_list <- function(s) do.call(rbind, lapply(strsplit(strsplit(s, " ")[[1]], "-"), as.integer))

labelings <- function(el, n_total) {
  want <- min(N_LAB, n_total); seen <- new.env(hash = TRUE); out <- vector("list", want); n <- 0L
  while (n < want) {
    p <- sample.int(10L)
    e <- sort(EDGE_ID[cbind(p[el[, 1]], p[el[, 2]])]); key <- paste(e, collapse = ",")
    if (is.null(seen[[key]])) { seen[[key]] <- TRUE; n <- n + 1L; out[[n]] <- e }
  }
  E <- do.call(rbind, out); storage.mode(E) <- "integer"; E
}

properties <- function(el) {
  g <- make_graph(as.vector(t(el)), n = 10L, directed = FALSE)
  L <- as.matrix(laplacian_matrix(g, sparse = FALSE))
  mu <- sort(eigen(L, symmetric = TRUE, only.values = TRUE)$values)[-1]
  data.frame(Kirchhoff = 10 * sum(1 / mu), Lambda2 = mu[1], LogSpanningTrees = sum(log(mu)) - log(10),
             AvgPathLength = mean_distance(g), Diameter = diameter(g), Girth = girth(g)$girth,
             Triangles = length(triangles(g)) / 3, Bipartite = as.integer(bipartite_mapping(g)$res))
}
PROPS <- c("Kirchhoff", "Lambda2", "LogSpanningTrees", "AvgPathLength", "Diameter", "Girth",
           "Triangles", "Bipartite")

# ---- stage 2: coupling -----------------------------------------------------------------
# one evaluation per graph type (graphs of different degree have different edge counts)
coupling_job <- function(job) {
  suppressPackageStartupMessages(library(quadprog))
  env <- load_defs("code/real_data/coupling_experiment.R", c("wlw_qp_single", "eval_all_graphs"),
                   cpp = TRUE)
  x <- readRDS(file.path(CACHE_DIR, sprintf("r_%s_%02d.rds", job$data, job$run)))
  acc <- vapply(GRAPHS, function(E) mean(env$eval_all_graphs(x$r, E, PAIRS, x$yte, 10L)$acc), 0)
  complete <- env$eval_all_graphs(x$r, matrix(1:45, 1), PAIRS, x$yte, 10L)$acc
  data.frame(Dataset = job$data, Run = job$run, Row = c(seq_along(GRAPHS), 0L), Acc = c(acc, complete))
}

# ---- run -------------------------------------------------------------------------------
t0 <- Sys.time()
set.seed(LAB_SEED)
GRAPHS <- lapply(seq_len(nrow(CAT)), function(i)
  labelings(edge_list(CAT$Edges[i]), as.integer(round(factorial(10) / CAT$Aut[i]))))
PROP <- do.call(rbind, lapply(CAT$Edges, function(s) properties(edge_list(s))))
TYPES <- cbind(Row = seq_len(nrow(CAT)), CAT[, c("d", "m", "Type", "VT", "Aut")],
               N_labelings = sapply(GRAPHS, nrow), PROP)

jobs <- expand.grid(run = seq_len(N_RUNS), data = DATASETS, stringsAsFactors = FALSE)
jobs <- split(jobs, seq_len(nrow(jobs)))
cl <- makeCluster(N_CORES)
clusterEvalQ(cl, suppressPackageStartupMessages({ library(igraph); library(parallel) }))
clusterExport(cl, c("N_RUNS", "CACHE_DIR", "SVM_DEFS", "load_defs", "PAIRS", "GRAPHS"))
cat("training pairwise classifiers\n")
invisible(parLapplyLB(cl, jobs, train_job, chunk.size = 1))
cat(sprintf("  done [%.1f min]\ncoupling\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
ACC <- do.call(rbind, parLapplyLB(cl, jobs, coupling_job, chunk.size = 1))
stopCluster(cl)
cat(sprintf("  done [%.1f min]\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
# accuracy of every type (Row; 0 = complete graph) in every run, used by the figure
write.csv(ACC, file.path(OUT_DIR, "run_level_accuracy.csv"), row.names = FALSE)

# ---- check against the saved results of the main experiment ----------------------------
saved <- list(
  simulation = subset(read.csv("results/simulation/summary/run_level_group_means_k10.csv"),
                      Config == "10_45" & kappa == 8 & SVM == "L2-SVM"),
  mnist = subset(read.csv("results/real/mnist/stats/run_level_group_means.csv"),
                 Config == "10_45" & SVM == "L2-SVM"),
  catalan = subset(read.csv("results/real/catalan/stats/run_level_group_means.csv"),
                   Config == "10_45" & SVM == "L2-SVM"))
check <- do.call(rbind, lapply(DATASETS, function(ds) {
  s <- saved[[ds]]; s <- s$Acc[order(s$Run)]
  n <- ACC[ACC$Dataset == ds & ACC$Row == 0, ]; n <- n$Acc[order(n$Run)]
  stopifnot(length(s) == N_RUNS, length(n) == N_RUNS)
  data.frame(Dataset = ds, Saved_mean = mean(s), New_mean = mean(n), Max_abs_diff_per_run = max(abs(s - n)))
}))
cat("\nComplete graph, saved versus recomputed:\n"); print(check, row.names = FALSE)
write.csv(check, file.path(OUT_DIR, "reproduction_check.csv"), row.names = FALSE)

# ---- analysis --------------------------------------------------------------------------
M <- aggregate(Acc ~ Dataset + Row, ACC, mean)
for (ds in DATASETS) {
  z <- M[M$Dataset == ds, ]
  TYPES[[paste0("Acc_", ds)]] <- z$Acc[match(TYPES$Row, z$Row)]
}
write.csv(TYPES, file.path(OUT_DIR, "type_accuracy_and_properties.csv"), row.names = FALSE)

RHO <- do.call(rbind, lapply(DATASETS, function(ds) do.call(rbind, lapply(DEGREES, function(d) {
  s <- TYPES[TYPES$d == d, ]
  data.frame(Dataset = ds, d = d, Property = PROPS, N_types = nrow(s), rho = sapply(PROPS, function(p) {
    v <- round(s[[p]], 8)
    if (length(unique(v)) < 2) NA else cor(v, s[[paste0("Acc_", ds)]], method = "spearman") }))
}))))
rownames(RHO) <- NULL
write.csv(RHO, file.path(OUT_DIR, "spearman_by_degree.csv"), row.names = FALSE)

SEL <- do.call(rbind, lapply(PROPS, function(p) {
  r <- RHO$rho[RHO$Dataset == "simulation" & RHO$Property == p]
  data.frame(Property = p, Eligible = !anyNA(r) && length(unique(sign(r))) == 1, Mean_rho = mean(r),
             Mean_abs_rho = mean(abs(r)))
}))
SEL <- SEL[order(-SEL$Eligible, -SEL$Mean_abs_rho), ]
write.csv(SEL, file.path(OUT_DIR, "property_selection_on_simulation.csv"), row.names = FALSE)
cat("\nSpearman correlation by degree:\n")
print(reshape(RHO[, c("Dataset", "Property", "d", "rho")], idvar = c("Dataset", "Property"),
              timevar = "d", direction = "wide"), row.names = FALSE, digits = 3)
cat("\nSelection on the simulation:\n"); print(SEL, row.names = FALSE, digits = 3)
stopifnot(any(SEL$Eligible))
best_prop <- SEL$Property[1]; direction <- sign(SEL$Mean_rho[1])

EVAL <- do.call(rbind, lapply(DEGREES, function(d) {
  s <- TYPES[TYPES$d == d, ]
  s <- s[order(-direction * round(s[[best_prop]], 8), round(s$Kirchhoff, 8), -round(s$Lambda2, 8), s$Type), ]
  chosen <- s$Row[1]
  n_tied <- sum(round(s[[best_prop]], 8) == round(s[[best_prop]][1], 8))
  do.call(rbind, lapply(DATASETS, function(ds) {
    a <- ACC[ACC$Dataset == ds, ]
    W <- sapply(c(s$Row, 0L), function(i) { z <- a[a$Row == i, ]; z$Acc[order(z$Run)] })
    ch <- W[, 1]; avg <- rowMeans(W[, seq_len(nrow(s))]); comp <- W[, ncol(W)]
    type_means <- colMeans(W[, seq_len(nrow(s))])
    tt <- t.test(ch - avg)
    data.frame(Dataset = ds, d = d, Property = best_prop, Chosen_type = s$Type[1], Chosen_VT = s$VT[1],
               N_tied = n_tied, N_types = nrow(s), Chosen = mean(ch), Average = mean(avg),
               Best = max(type_means), Worst = min(type_means), Complete = mean(comp),
               Rank_of_chosen = 1 + sum(type_means > mean(ch) + 1e-12),
               Gain_pp = 100 * mean(ch - avg), CI_lo_pp = 100 * tt$conf.int[1],
               CI_hi_pp = 100 * tt$conf.int[2], p = tt$p.value)
  }))
}))
test <- EVAL$Dataset != "simulation"
EVAL$p_holm <- NA_real_; EVAL$p_holm[test] <- p.adjust(EVAL$p[test], "holm")
write.csv(EVAL, file.path(OUT_DIR, "chosen_graph_evaluation.csv"), row.names = FALSE)
cat(sprintf("\nSelected property: %s (%s is better)\n", best_prop, ifelse(direction > 0, "larger", "smaller")))
print(EVAL, row.names = FALSE, digits = 4)
cat(sprintf("\nTotal time %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
