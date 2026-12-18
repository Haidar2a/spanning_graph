suppressPackageStartupMessages({
  library(igraph)
  library(quadprog)
  library(dplyr)
  library(parallel)
  library(Rcpp)
})

RUN_CONFIGS <- strsplit(Sys.getenv("RUN_CONFIGS", "4_4,4_6,5_5,5_10,6_6,6_12,6_15,7_7,7_21"), ",")[[1]]
N_RUNS       <- as.integer(Sys.getenv("N_RUNS", "20"))
KAPPA        <- as.numeric(Sys.getenv("KAPPA", "8"))
N_TRAIN      <- 50L
N_TEST       <- 100L
BASE_SEED    <- 120L
TUNE_MODE    <- "kfold"
TUNE_FOLDS   <- 5L
PLATT_CV     <- TRUE
PLATT_FOLDS  <- 5L
MIN_PROB     <- 1e-7
C_GRID       <- 2^seq(-5, 15, 2)
G_GRID       <- 2^seq(-15, 15, 2)
N_CORES      <- as.integer(Sys.getenv("N_CORES", detectCores()))
OUTPUT_DIR   <- Sys.getenv("OUTPUT_DIR", "results/simulation/kappa8/all_graphs_k4_7")
dir.create(OUTPUT_DIR, showWarnings = FALSE)
t_start <- Sys.time()

CONFIGS <- setNames(lapply(RUN_CONFIGS, function(cn) { km <- as.integer(strsplit(cn, "_")[[1]]); list(k = km[1], m = km[2]) }), RUN_CONFIGS)

REF_6_9 <- read.table(header = TRUE, text = "
Type_ID Labeled Regular Aut_Order VT Triangles Vertex_Orbits Edge_Orbits
 1   10  TRUE 72  TRUE 0 1 1
 2   15 FALSE 48 FALSE 4 2 2
 3   60 FALSE 12 FALSE 5 3 4
 4   60  TRUE 12  TRUE 2 1 2
 5   90 FALSE  8 FALSE 4 3 3
 6   90 FALSE  8 FALSE 2 3 3
 7  120 FALSE  6 FALSE 4 2 2
 8  180 FALSE  4 FALSE 5 4 5
 9  180 FALSE  4 FALSE 3 4 4
10  180 FALSE  4 FALSE 4 3 5
11  360 FALSE  2 FALSE 5 5 7
12  360 FALSE  2 FALSE 4 5 7
13  360 FALSE  2 FALSE 4 4 5
14  360 FALSE  2 FALSE 5 5 6
15  360 FALSE  2 FALSE 4 5 6
16  360 FALSE  2 FALSE 4 3 5
17  360 FALSE  2 FALSE 3 4 5
18  360 FALSE  2 FALSE 2 5 6
19  360 FALSE  2 FALSE 3 5 7
20  720 FALSE  1 FALSE 3 6 9")

REF_7_14 <- read.table(header = TRUE, text = "
ID Type Labeled Regular_4 Aut_Order VT Tri Vertex_Orbits Edge_Orbits Lambda2
19 1 105 FALSE 48 FALSE 8 3 3 1.000000
63 2 105 TRUE 48 FALSE 6 2 2 0.750000
2 1 210 FALSE 24 FALSE 12 3 4 0.725708
59 2 210 FALSE 24 FALSE 9 3 4 0.593152
60 1 315 FALSE 16 FALSE 8 3 3 0.846887
64 1 360 TRUE 14 TRUE 7 1 2 0.799516
1 1 420 FALSE 12 FALSE 11 4 5 0.846887
26 2 420 FALSE 12 FALSE 13 4 5 0.549258
27 3 420 FALSE 12 FALSE 10 4 4 0.673130
57 4 420 FALSE 12 FALSE 6 4 4 0.895838
4 1 630 FALSE 8 FALSE 11 4 6 0.634570
11 2 630 FALSE 8 FALSE 12 4 5 0.741801
24 3 630 FALSE 8 FALSE 8 3 4 0.771286
28 4 630 FALSE 8 FALSE 12 3 4 0.641742
39 5 630 FALSE 8 FALSE 7 4 6 0.854804
10 1 840 FALSE 6 FALSE 12 5 8 0.536261
25 2 840 FALSE 6 FALSE 13 5 6 0.641742
3 1 1260 FALSE 4 FALSE 11 4 6 0.810424
5 2 1260 FALSE 4 FALSE 13 5 8 0.735713
6 3 1260 FALSE 4 FALSE 11 5 8 0.684798
7 4 1260 FALSE 4 FALSE 12 4 7 0.768338
9 5 1260 FALSE 4 FALSE 10 4 7 0.730192
15 6 1260 FALSE 4 FALSE 11 5 9 0.542398
20 7 1260 FALSE 4 FALSE 10 5 8 0.646447
21 8 1260 FALSE 4 FALSE 10 4 7 0.676181
23 9 1260 FALSE 4 FALSE 10 3 5 0.591752
29 10 1260 FALSE 4 FALSE 11 5 8 0.632778
30 11 1260 FALSE 4 FALSE 11 4 6 0.721406
31 12 1260 FALSE 4 FALSE 12 5 7 0.646447
34 13 1260 FALSE 4 FALSE 10 5 7 0.654705
36 14 1260 FALSE 4 FALSE 10 4 6 0.711135
37 15 1260 FALSE 4 FALSE 8 5 7 0.776328
38 16 1260 FALSE 4 FALSE 9 5 8 0.652092
46 17 1260 FALSE 4 FALSE 9 5 7 0.819648
52 18 1260 FALSE 4 FALSE 9 4 6 0.693137
53 19 1260 FALSE 4 FALSE 8 5 7 0.771797
62 20 1260 FALSE 4 FALSE 8 4 5 0.711325
13 1 2520 FALSE 2 FALSE 10 6 10 0.763849
16 2 2520 FALSE 2 FALSE 10 6 11 0.745678
17 3 2520 FALSE 2 FALSE 10 5 8 0.711325
18 4 2520 FALSE 2 FALSE 9 6 11 0.746505
22 5 2520 FALSE 2 FALSE 9 5 9 0.806680
32 6 2520 FALSE 2 FALSE 11 6 10 0.571872
33 7 2520 FALSE 2 FALSE 10 6 10 0.738887
35 8 2520 FALSE 2 FALSE 9 6 10 0.741385
41 9 2520 FALSE 2 FALSE 10 5 9 0.607211
42 10 2520 FALSE 2 FALSE 9 6 10 0.744145
43 11 2520 FALSE 2 FALSE 9 4 8 0.777015
44 12 2520 FALSE 2 FALSE 9 5 8 0.787379
45 13 2520 FALSE 2 FALSE 10 6 11 0.613466
47 14 2520 FALSE 2 FALSE 9 6 11 0.655669
48 15 2520 FALSE 2 FALSE 9 4 8 0.709760
51 16 2520 FALSE 2 FALSE 8 6 10 0.720825
54 17 2520 FALSE 2 FALSE 8 4 8 0.770492
55 18 2520 FALSE 2 FALSE 8 5 9 0.715079
56 19 2520 FALSE 2 FALSE 8 6 11 0.681190
58 20 2520 FALSE 2 FALSE 7 6 10 0.781037
61 21 2520 FALSE 2 FALSE 8 5 8 0.741486
8 1 5040 FALSE 1 FALSE 11 7 14 0.719929
12 2 5040 FALSE 1 FALSE 11 7 14 0.643134
14 3 5040 FALSE 1 FALSE 10 7 14 0.661521
40 4 5040 FALSE 1 FALSE 10 7 14 0.696887
49 5 5040 FALSE 1 FALSE 8 7 14 0.773673
50 6 5040 FALSE 1 FALSE 9 7 14 0.634611")
vertex_orbit_count <- function(g) {
  n <- vcount(g); parent <- seq_len(n)
  find <- function(x) { while (parent[x] != x) x <- parent[x]; x }
  for (gen in automorphism_group(g)) {
    p <- as.integer(gen)
    for (v in seq_len(n)) { a <- find(v); b <- find(p[v]); if (a != b) parent[a] <- b }
  }
  length(unique(vapply(seq_len(n), find, 1L)))
}
edge_orbit_count <- function(g) {
  el <- as_edgelist(g, names = FALSE); m <- nrow(el)
  if (m == 0L) return(0L)
  ekey <- function(a, b) paste(sort(c(a, b)), collapse = "-")
  keys <- apply(el, 1, function(x) ekey(x[1], x[2]))
  parent <- seq_len(m)
  find <- function(x) { while (parent[x] != x) x <- parent[x]; x }
  for (gen in automorphism_group(g)) {
    p <- as.integer(gen)
    for (i in seq_len(m)) {
      j <- match(ekey(p[el[i, 1]], p[el[i, 2]]), keys)
      if (!is.na(j)) { a <- find(i); b <- find(j); if (a != b) parent[a] <- b }
    }
  }
  length(unique(vapply(seq_len(m), find, 1L)))
}
lambda2_norm <- function(g) {
  A <- as.matrix(as_adjacency_matrix(g, sparse = FALSE)); d <- degree(g)
  if (any(d == 0)) return(NA_real_)
  Dinv <- diag(1 / sqrt(d))
  L <- (diag(vcount(g)) - Dinv %*% A %*% Dinv); L <- (L + t(L)) / 2
  sort(eigen(L, symmetric = TRUE, only.values = TRUE)$values)[2]
}
n_triangles <- function(g) as.integer(length(triangles(g)) / 3)

make_edge_id <- function(k) {
  pairs <- combn(k, 2L); M <- matrix(0L, k, k)
  for (i in seq_len(ncol(pairs))) { u <- pairs[1, i]; v <- pairs[2, i]; M[u, v] <- M[v, u] <- i }
  list(pairs = pairs, EDGE_ID = M, NP = ncol(pairs))
}

enumerate_connected_types <- function(k, m) {
  ed <- make_edge_id(k); S <- combn(ed$NP, m)
  conn <- logical(ncol(S)); key <- character(ncol(S))
  for (c in seq_len(ncol(S))) {
    g <- make_graph(as.vector(ed$pairs[, S[, c]]), n = k, directed = FALSE)
    if (is_connected(g)) {
      conn[c] <- TRUE
      cg <- permute(g, canonical_permutation(g)$labeling)
      el <- as_edgelist(cg, names = FALSE)
      key[c] <- paste(sort(ed$EDGE_ID[el]), collapse = ",")
    }
  }
  S <- S[, conn, drop = FALSE]; key <- key[conn]
  types <- split(seq_len(ncol(S)), factor(key, levels = unique(key)))
  list(ed = ed, S = S, types = types)
}

type_invariants <- function(g) {
  vo <- vertex_orbit_count(g)
  data.frame(Aut = as.numeric(count_automorphisms(g)$group_size),
             Regular = length(unique(degree(g))) == 1L, VT = vo == 1L,
             Triangles = n_triangles(g), Vertex_Orbits = vo, Edge_Orbits = edge_orbit_count(g),
             Lambda2 = round(lambda2_norm(g), 6), Degree_Seq = paste(sort(degree(g), decreasing = TRUE), collapse = ""))
}

match_reference <- function(cn, info) {
  if (!cn %in% c("6_9", "7_14")) {
    o <- order(info$Labeled, info$Triangles, info$Lambda2, info$Degree_Seq)
    id <- integer(nrow(info)); id[o] <- seq_len(nrow(info))
    return(data.frame(Ref_ID = id, Ref_Type = id))
  }
  if (cn == "6_9") {
    ref <- REF_6_9
    kr <- with(ref, paste(Labeled, Regular, Aut_Order, VT, Triangles, Vertex_Orbits, Edge_Orbits))
    ki <- with(info, paste(Labeled, Regular, Aut, VT, Triangles, Vertex_Orbits, Edge_Orbits))
    j <- match(ki, kr)
    out <- data.frame(Ref_ID = ref$Type_ID[j], Ref_Type = ref$Type_ID[j])
  } else {
    ref <- REF_7_14
    kr <- with(ref, paste(Labeled, Aut_Order, VT, Tri, Vertex_Orbits, Edge_Orbits, sprintf("%.4f", Lambda2)))
    ki <- with(info, paste(Labeled, Aut, VT, Triangles, Vertex_Orbits, Edge_Orbits, sprintf("%.4f", Lambda2)))
    j <- match(ki, kr)
    out <- data.frame(Ref_ID = ref$ID[j], Ref_Type = ref$Type[j])
  }
  if (anyNA(j) || anyDuplicated(j) || anyDuplicated(kr) || nrow(ref) != nrow(info))
    stop("Type matching with your table failed for ", cn)
  out
}

TAMMES_OPT_DEG <- c("4" = acos(-1/3) * 180 / pi, "5" = 90, "6" = 90, "7" = 77.8695)
min_angle_deg <- function(M) { G <- tcrossprod(M); diag(G) <- -1; acos(min(1, max(G))) * 180 / pi }
tammes_numeric <- function(k, starts = 100, seed = 1) {
  set.seed(seed); iu <- which(upper.tri(diag(k)))
  tox <- function(par) { M <- matrix(par, k, 3); M / sqrt(rowSums(M^2)) }
  best <- NULL; best_a <- -1
  for (s in seq_len(starts)) {
    par <- rnorm(3 * k)
    for (beta in c(20, 100, 500, 2000, 1e4, 5e4, 2e5, 1e6)) {
      f <- function(par) { d <- tcrossprod(tox(par))[iu]; mx <- max(d)
                           mx + log(sum(exp(beta * (d - mx)))) / beta }
      par <- optim(par, f, method = "BFGS", control = list(maxit = 5000, reltol = 1e-16))$par
    }
    a <- min_angle_deg(tox(par)); if (a > best_a) { best_a <- a; best <- tox(par) }
  }
  best
}
CENTERS <- list()
CENTERS[["4"]] <- rbind(c(1,1,1), c(1,-1,-1), c(-1,1,-1), c(-1,-1,1)) / sqrt(3)
CENTERS[["5"]] <- rbind(c(0,0,1), c(0,0,-1), cbind(cos(2*pi*(0:2)/3), sin(2*pi*(0:2)/3), 0))
CENTERS[["6"]] <- rbind(c(1,0,0), c(-1,0,0), c(0,1,0), c(0,-1,0), c(0,0,1), c(0,0,-1))
CENTERS[["7"]] <- tammes_numeric(7L)
centers_k <- function(k) CENTERS[[as.character(k)]]
cat("\n===== TAMMES CHECK =====\n")
tammes_tab <- list()
for (k in 4:7) {
  M <- centers_k(k); a <- min_angle_deg(M)
  cat(sprintf("  k=%d  min angle = %.4f deg | known optimum = %.4f deg\n", k, a, TAMMES_OPT_DEG[as.character(k)]))
  stopifnot(abs(a - TAMMES_OPT_DEG[as.character(k)]) < 1e-3)
  tammes_tab[[k]] <- data.frame(k = k, Center = seq_len(k), x = M[, 1], y = M[, 2], z = M[, 3], MinAngleDeg = a)
}
write.csv(do.call(rbind, tammes_tab), file.path(OUTPUT_DIR, "tammes_centers.csv"), row.names = FALSE)

rvmf_3d <- function(n, mu, kappa) {
  mu <- as.numeric(mu) / sqrt(sum(mu^2))
  if (kappa < 1e-8) { X <- matrix(rnorm(n * 3), n, 3); return(X / sqrt(rowSums(X^2))) }
  b <- (-2 * kappa + sqrt(4 * kappa^2 + 4)) / 2
  x0 <- (1 - b) / (1 + b); c0 <- kappa * x0 + 2 * log(1 - x0^2)
  W <- numeric(n); t <- 1L
  while (t <= n) {
    z <- rbeta(1, 1, 1); u <- runif(1)
    w <- (1 - (1 + b) * z) / (1 - (1 - b) * z)
    if (kappa * w + 2 * log(1 - x0 * w) - c0 >= log(u)) { W[t] <- w; t <- t + 1L }
  }
  V <- matrix(rnorm(n * 3), n, 3)
  V <- V - tcrossprod(V %*% mu, mu); V <- V / sqrt(rowSums(V^2))
  sqrt(1 - W^2) * V + W * matrix(mu, n, 3, byrow = TRUE)
}
gen_vmf <- function(k, centers, kappa, n_per, seed) {
  set.seed(seed)
  X <- do.call(rbind, lapply(seq_len(k), function(i) rvmf_3d(n_per, centers[i, ], kappa)))
  list(X = X, y = rep(seq_len(k), each = n_per))
}
local({
  set.seed(999); X <- rvmf_3d(2e5, c(0, 0, 1), KAPPA)
  cat(sprintf("\n===== vMF CHECK =====\n  kappa=%g  mean(mu'x) = %.5f  theory = %.5f  |x|=1: %s\n",
              KAPPA, mean(X[, 3]), 1 / tanh(KAPPA) - 1 / KAPPA,
              isTRUE(all.equal(rowSums(X^2), rep(1, nrow(X))))))
})

rbf_K <- function(X1, X2, g) {
  sq1 <- rowSums(X1^2); sq2 <- rowSums(X2^2)
  exp(-g * pmax(outer(sq1, sq2, "+") - 2 * tcrossprod(X1, X2), 0))
}
svm_dual <- function(X, y, g, C, type = c("L1", "L2"), eps = 1e-6, Km = NULL) {
  type <- match.arg(type); n <- nrow(X); if (is.null(Km)) Km <- rbf_K(X, X, g)
  if (var(as.vector(Km)) < 1e-12) return(NULL)
  Q <- (y %*% t(y)) * Km
  if (type == "L1") {
    Amat <- cbind(y, diag(n), -diag(n)); bvec <- c(0, rep(0, n), rep(-C, n)); base <- 0
  } else {
    Amat <- cbind(y, diag(n)); bvec <- c(0, rep(0, n)); base <- 1/(2 * C)
  }
  sol <- NULL
  for (ridge in c(1e-7, 1e-6, 1e-5, 1e-4)) {
    sol <- tryCatch(solve.QP(Q + diag(base + ridge, n), rep(1, n), Amat, bvec, meq = 1),
                    error = function(e) NULL)
    if (!is.null(sol)) break
  }
  if (is.null(sol)) return(NULL)
  a <- pmax(sol$solution, 0); fv <- as.numeric(Km %*% (a * y))
  if (type == "L1") {
    sv <- which(a > eps & a < C - eps); if (!length(sv)) sv <- which(a > eps)
    if (!length(sv)) sv <- which.max(a); b <- mean(y[sv] - fv[sv])
  } else {
    sv <- which(a > eps); if (!length(sv)) sv <- which.max(a)
    b <- mean(y[sv] - fv[sv] - a[sv] * y[sv] / (2 * C))
  }
  keep <- which(a > eps)
  list(sv_X = X[keep, , drop = FALSE], sv_coef = (a * y)[keep], b = b, gamma = g)
}
svm_score <- function(m, Xn) as.numeric(t(rbf_K(m$sv_X, Xn, m$gamma)) %*% m$sv_coef + m$b)

platt_fit <- function(fv, y) {
  np <- max(sum(y == 1), 1); nn <- max(sum(y == -1), 1)
  tp <- (np + 1)/(np + 2); tn <- 1/(nn + 2); tt <- ifelse(y == 1, tp, tn)
  nll <- function(ab) {
    p <- 1/(1 + exp(-pmin(pmax(ab[1]*fv + ab[2], -500), 500)))
    p <- pmax(pmin(p, 1 - 1e-12), 1e-12)
    -sum(tt * log(p) + (1 - tt) * log(1 - p))
  }
  tryCatch(optim(c(0, log((np + 1)/(nn + 1))), nll, method = "L-BFGS-B")$par,
           error = function(e) c(0, 0))
}
platt_prob <- function(fv, AB) 1/(1 + exp(-pmin(pmax(AB[1]*fv + AB[2], -500), 500)))

stratified_folds <- function(y, K) {
  f <- integer(length(y))
  for (cl in unique(y)) { idx <- which(y == cl); f[idx] <- sample(rep(seq_len(K), length.out = length(idx))) }
  f
}

cv_grid <- function(X, y, type, ALL_PAIRS, folds, eval_folds = seq_len(max(folds))) {
  S <- array(0, c(length(C_GRID), length(G_GRID)))
  for (f in eval_folds) {
    tr <- which(folds != f); va <- which(folds == f)
    acc <- array(0, c(length(C_GRID), length(G_GRID), length(ALL_PAIRS)))
    for (pi_ in seq_along(ALL_PAIRS)) {
      pr <- ALL_PAIRS[[pi_]]
      itr <- tr[y[tr] %in% pr]; iva <- va[y[va] %in% pr]
      ym <- ifelse(y[itr] == pr[1], 1L, -1L); yv <- y[iva]
      maj <- if (sum(ym == 1) >= sum(ym == -1)) pr[1] else pr[2]
      for (gi in seq_along(G_GRID)) {
        g <- G_GRID[gi]; Ktr <- rbf_K(X[itr, , drop = FALSE], X[itr, , drop = FALSE], g)
        for (ci in seq_along(C_GRID)) {
          fit <- svm_dual(X[itr, , drop = FALSE], ym, g, C_GRID[ci], type, Km = Ktr)
          acc[ci, gi, pi_] <- if (is.null(fit)) mean(yv == maj) else
            mean(ifelse(svm_score(fit, X[iva, , drop = FALSE]) > 0, pr[1], pr[2]) == yv)
        }
      }
    }
    S <- S + apply(acc, c(1, 2), mean)
  }
  S / length(eval_folds)
}

tune_svm <- function(X, y, type, ALL_PAIRS, seed) {
  set.seed(seed)
  if (TUNE_MODE == "holdout") {
    folds <- rep(2L, nrow(X)); folds[sample(nrow(X), floor(0.2 * nrow(X)))] <- 1L
    S <- cv_grid(X, y, type, ALL_PAIRS, folds, eval_folds = 1L)
  } else if (TUNE_MODE == "kfold") {
    S <- cv_grid(X, y, type, ALL_PAIRS, stratified_folds(y, TUNE_FOLDS))
  } else stop("TUNE_MODE must be 'holdout' or 'kfold'")
  best <- which(t(S) == max(S))[1]; ci <- (best - 1) %/% length(G_GRID) + 1
  gi <- (best - 1) %% length(G_GRID) + 1
  list(C = C_GRID[ci], gamma = G_GRID[gi], cv_acc = S[ci, gi])
}

cv_decision_values <- function(X, ym, g, C, type) {
  n <- nrow(X); fv <- numeric(n); folds <- stratified_folds(ym, PLATT_FOLDS)
  for (f in seq_len(PLATT_FOLDS)) {
    te <- which(folds == f); tr <- which(folds != f)
    fit <- svm_dual(X[tr, , drop = FALSE], ym[tr], g, C, type)
    fv[te] <- if (is.null(fit)) 0 else svm_score(fit, X[te, , drop = FALSE])
  }
  fv
}

build_r <- function(Xtr, ytr, Xte, type, k, ALL_PAIRS, seed) {
  hyp <- tune_svm(Xtr, ytr, type, ALL_PAIRS, seed)
  set.seed(seed + 7919L)
  nte <- nrow(Xte); r <- array(0.5, c(k, k, nte))
  for (pr in ALL_PAIRS) {
    ci <- pr[1]; cj <- pr[2]
    msk <- ytr %in% c(ci, cj); Xp <- Xtr[msk, , drop = FALSE]
    ym <- ifelse(ytr[msk] == ci, 1L, -1L)
    fit <- svm_dual(Xp, ym, hyp$gamma, hyp$C, type)
    if (is.null(fit)) next
    fv_cal <- if (PLATT_CV) cv_decision_values(Xp, ym, hyp$gamma, hyp$C, type) else svm_score(fit, Xp)
    AB <- platt_fit(fv_cal, ym)
    pij <- pmin(pmax(platt_prob(svm_score(fit, Xte), AB), MIN_PROB), 1 - MIN_PROB)
    r[ci, cj, ] <- pij; r[cj, ci, ] <- 1 - pij
  }
  list(r = r, hyp = hyp)
}

cppFunction('
List wlw_eval_cpp(NumericVector r, IntegerMatrix E, IntegerMatrix pairs,
                  IntegerVector y, int k, double ridge) {
  int nte = y.size(), nG = E.nrow(), m = E.ncol(), NP = pairs.ncol();
  IntegerVector correct(nG); std::vector<int> fg, fs;
  std::vector<double> a(NP), b(NP), c(NP), A(k * k), q(k);
  for (int s = 0; s < nte; ++s) {
    const double* rs = &r[(size_t)s * k * k];
    for (int e = 0; e < NP; ++e) {
      int i = pairs(0, e) - 1, j = pairs(1, e) - 1;
      double rji = rs[j + i * k], rij = rs[i + j * k];
      a[e] = rji * rji; b[e] = rij * rij; c[e] = -rji * rij;
    }
    for (int g = 0; g < nG; ++g) {
      std::fill(A.begin(), A.end(), 0.0);
      for (int t = 0; t < m; ++t) {
        int e = E(g, t) - 1, i = pairs(0, e) - 1, j = pairs(1, e) - 1;
        A[i + i * k] += 2 * a[e]; A[j + j * k] += 2 * b[e];
        A[i + j * k] += 2 * c[e]; A[j + i * k] += 2 * c[e];
      }
      for (int d = 0; d < k; ++d) { A[d + d * k] += ridge; q[d] = 1.0; }
      bool ok = true;
      for (int col = 0; col < k && ok; ++col) {
        int piv = col; double mx = std::fabs(A[col + col * k]);
        for (int row = col + 1; row < k; ++row)
          if (std::fabs(A[row + col * k]) > mx) { mx = std::fabs(A[row + col * k]); piv = row; }
        if (mx == 0.0) { ok = false; break; }
        if (piv != col) { for (int cc = 0; cc < k; ++cc) std::swap(A[col + cc * k], A[piv + cc * k]);
                          std::swap(q[col], q[piv]); }
        for (int row = col + 1; row < k; ++row) {
          double f = A[row + col * k] / A[col + col * k];
          if (f != 0.0) { for (int cc = col; cc < k; ++cc) A[row + cc * k] -= f * A[col + cc * k];
                          q[row] -= f * q[col]; }
        }
      }
      if (ok) for (int row = k - 1; row >= 0; --row) {
        double sum = q[row];
        for (int cc = row + 1; cc < k; ++cc) sum -= A[row + cc * k] * q[cc];
        q[row] = sum / A[row + row * k];
      }
      double sm = 0.0; for (int d = 0; d < k; ++d) sm += q[d];
      if (!ok || !std::isfinite(sm) || sm <= 1e-12) { for (int d = 0; d < k; ++d) q[d] = 1.0 / k; }
      else { for (int d = 0; d < k; ++d) q[d] /= sm; }
      bool neg = false; for (int d = 0; d < k; ++d) if (q[d] < -1e-7) neg = true;
      if (neg) { fg.push_back(g + 1); fs.push_back(s + 1); continue; }
      int best = 0; double bv = std::max(q[0], 0.0);
      for (int d = 1; d < k; ++d) { double v = std::max(q[d], 0.0); if (v > bv) { bv = v; best = d; } }
      if (best + 1 == y[s]) correct[g]++;
    }
  }
  return List::create(_["correct"] = correct, _["flag_g"] = wrap(fg), _["flag_s"] = wrap(fs));
}')

wlw_qp_single <- function(r, eidx, pairs, k, s) {
  A <- matrix(0, k, k)
  for (e in eidx) { i <- pairs[1, e]; j <- pairs[2, e]; rji <- r[j, i, s]; rij <- r[i, j, s]
    A[i, i] <- A[i, i] + 2 * rji^2; A[j, j] <- A[j, j] + 2 * rij^2
    A[i, j] <- A[i, j] - 2 * rji * rij; A[j, i] <- A[j, i] - 2 * rji * rij }
  A <- A + diag(1e-7, k)
  p <- tryCatch(solve.QP(2 * A, rep(0, k), cbind(rep(1, k), diag(k)), c(1, rep(0, k)), meq = 1)$solution,
                error = function(e) {
                  p <- rep(1 / k, k)
                  for (it in 1:300) { pn <- pmax(p - 0.05 * as.numeric(A %*% p), 1e-10); pn <- pn / sum(pn)
                                      if (max(abs(pn - p)) < 1e-9) { p <- pn; break }; p <- pn }
                  p })
  which.max(pmax(p, 0))
}
eval_all_graphs <- function(r, E, pairs, yte, k) {
  out <- wlw_eval_cpp(as.numeric(r), E, pairs, as.integer(yte), k, 1e-7)
  correct <- out$correct
  if (length(out$flag_g)) for (t in seq_along(out$flag_g)) {
    g <- out$flag_g[t]; s <- out$flag_s[t]
    if (wlw_qp_single(r, E[g, ], pairs, k, s) == yte[s]) correct[g] <- correct[g] + 1L
  }
  list(acc = correct / length(yte), n_flag = length(out$flag_g))
}

eval_graph_R_original <- function(r, eidx, yte, k, ALL_PAIRS) {
  nte <- dim(r)[3]; M <- array(0, c(k, k, nte))
  for (ei in eidx) { e <- ALL_PAIRS[[ei]]; i <- e[1]; j <- e[2]; rji <- r[j, i, ]; rij <- r[i, j, ]
    M[i, i, ] <- M[i, i, ] + rji^2; M[j, j, ] <- M[j, j, ] + rij^2
    M[i, j, ] <- M[i, j, ] - rji * rij; M[j, i, ] <- M[j, i, ] - rji * rij }
  Aall <- 2 * M; for (d in seq_len(k)) Aall[d, d, ] <- Aall[d, d, ] + 1e-7
  ones <- rep(1, k); pred <- integer(nte)
  for (s in seq_len(nte)) {
    q <- tryCatch(solve(Aall[, , s], ones), error = function(e) ones / k); sm <- sum(q)
    p <- if (is.finite(sm) && sm > 1e-12) q / sm else ones / k
    pred[s] <- which.max(pmax(p, 0))
  }
  mean(pred == yte)
}

cat("\n===== ENUMERATION OF ALL CONNECTED LABELED GRAPHS =====\n")
CFG <- list()
for (cn in RUN_CONFIGS) {
  k <- CONFIGS[[cn]]$k; m <- CONFIGS[[cn]]$m; t0 <- Sys.time()
  en <- enumerate_connected_types(k, m)
  info <- do.call(rbind, lapply(en$types, function(idx) {
    g <- make_graph(as.vector(en$ed$pairs[, en$S[, idx[1]]]), n = k, directed = FALSE)
    cbind(Labeled = length(idx), type_invariants(g))
  }))
  rownames(info) <- NULL
  stopifnot(all(info$Labeled == factorial(k) / info$Aut))
  ref <- match_reference(cn, info)
  info <- cbind(ref, info)
  ord <- order(info$Labeled, info$Ref_Type)
  info <- info[ord, ]; types <- en$types[ord]
  fams <- list(); id_rows <- list()
  for (ti in seq_len(nrow(info))) {
    fam <- sprintf("%s__ID%02d", cn, info$Ref_ID[ti])
    E <- t(en$S[, types[[ti]], drop = FALSE]); storage.mode(E) <- "integer"
    fams[[fam]] <- E
    id_rows[[fam]] <- data.frame(Family = fam, Config = cn, k = k, m = m, info[ti, ], row.names = NULL)
  }
  id_map <- do.call(rbind, id_rows); rownames(id_map) <- NULL
  write.csv(id_map, file.path(OUTPUT_DIR, sprintf("id_map_%s.csv", cn)), row.names = FALSE)
  cat(sprintf("  (%d,%d): %d connected labeled graphs, %d non-isomorphic types, VT types: %s  [%.1f s]\n",
              k, m, sum(id_map$Labeled), nrow(id_map), paste(id_map$Ref_ID[id_map$VT], collapse = ","),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  CFG[[cn]] <- list(k = k, m = m, ed = en$ed, fams = fams, id_map = id_map)
}
TOTAL_LABELED <- sum(sapply(CFG, function(x) sum(x$id_map$Labeled)))
cat(sprintf("  expected final rows = %d\n", 2L * TOTAL_LABELED))

cat(sprintf("\n===== SVM TUNING + PLATT (tune=%s, %d folds, grid %dx%d, %d cores) =====\n",
            TUNE_MODE, TUNE_FOLDS, length(C_GRID), length(G_GRID), N_CORES))
ks <- sort(unique(sapply(CFG, `[[`, "k")))
jobs <- expand.grid(run = seq_len(N_RUNS), k = ks)
settings_key <- local({
  f <- tempfile(); on.exit(unlink(f))
  writeLines(deparse(list(ks, N_RUNS, KAPPA, N_TRAIN, N_TEST, BASE_SEED, TUNE_MODE, TUNE_FOLDS,
                          PLATT_CV, PLATT_FOLDS, MIN_PROB, C_GRID, G_GRID,
                          lapply(ks, function(k) round(centers_k(k), 10)))), f)
  substr(unname(tools::md5sum(f)), 1, 12)
})
RCACHE_FILE <- file.path(OUTPUT_DIR, sprintf("rcache_%s.rds", settings_key))
if (file.exists(RCACHE_FILE)) {
  RCACHE <- readRDS(RCACHE_FILE); cat("  loaded cached probabilities (same settings):", RCACHE_FILE, "\n")
} else {
  RCACHE <- mclapply(seq_len(nrow(jobs)), function(j) {
    r <- jobs$run[j]; k <- jobs$k[j]; centers <- centers_k(k)
    ed <- make_edge_id(k); ALL_PAIRS <- lapply(seq_len(ed$NP), function(i) ed$pairs[, i])
    tr <- gen_vmf(k, centers, KAPPA, N_TRAIN, BASE_SEED + r)
    te <- gen_vmf(k, centers, KAPPA, N_TEST,  BASE_SEED + r + 1000L)
    t0 <- Sys.time()
    b1 <- build_r(tr$X, tr$y, te$X, "L1", k, ALL_PAIRS, seed = BASE_SEED + r + 11L)
    b2 <- build_r(tr$X, tr$y, te$X, "L2", k, ALL_PAIRS, seed = BASE_SEED + r + 22L)
    message(sprintf("  k=%d run %2d done in %.1f min", k, r, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    list(k = k, run = r, yte = te$y, rL1 = b1$r, rL2 = b2$r, hL1 = b1$hyp, hL2 = b2$hyp)
  }, mc.cores = N_CORES, mc.preschedule = FALSE)
  bad <- vapply(RCACHE, function(x) inherits(x, "try-error") || is.null(x$rL1), TRUE)
  if (any(bad)) stop("Some tuning jobs failed: ", paste(which(bad), collapse = ","))
  saveRDS(RCACHE, RCACHE_FILE)
}
get_r <- function(k, run) RCACHE[[which(jobs$k == k & jobs$run == run)]]

tuning <- do.call(rbind, lapply(RCACHE, function(x) rbind(
  data.frame(k = x$k, Run = x$run, SVM = "L1-SVM", C = x$hL1$C, gamma = x$hL1$gamma,
             log2C = log2(x$hL1$C), log2gamma = log2(x$hL1$gamma), CV_Accuracy = x$hL1$cv_acc),
  data.frame(k = x$k, Run = x$run, SVM = "L2-SVM", C = x$hL2$C, gamma = x$hL2$gamma,
             log2C = log2(x$hL2$C), log2gamma = log2(x$hL2$gamma), CV_Accuracy = x$hL2$cv_acc))))
write.csv(tuning, file.path(OUTPUT_DIR, "tuning_selected_hyperparameters.csv"), row.names = FALSE)

cat("\n")
for (cn in RUN_CONFIGS) local({
  C1 <- CFG[[cn]]; Eall <- do.call(rbind, C1$fams)
  ALL_PAIRS <- lapply(seq_len(C1$ed$NP), function(i) C1$ed$pairs[, i])
  set.seed(42); E <- Eall[sample(nrow(Eall), min(200, nrow(Eall))), , drop = FALSE]
  md <- 0
  for (run in unique(c(1L, N_RUNS))) for (rr in c("rL1", "rL2")) {
    x <- get_r(C1$k, run)
    a_cpp <- eval_all_graphs(x[[rr]], E, C1$ed$pairs, x$yte, C1$k)$acc
    a_R   <- apply(E, 1, function(e) eval_graph_R_original(x[[rr]], e, x$yte, C1$k, ALL_PAIRS))
    md <- max(md, abs(a_cpp - a_R))
  }
  cat(sprintf("  C++ vs original R eval_graph (%s, %d graphs x 2 SVMs x runs): max |diff| = %g\n", cn, nrow(E), md))
  stopifnot(md < 1e-12)
})

cat("\n===== WLW-SUBGRAPH COUPLING ON ALL LABELED GRAPHS =====\n")
ALL_ROWS <- list(); ALL_SUMMARY <- list(); n_flag_total <- 0L
for (cn in RUN_CONFIGS) {
  C1 <- CFG[[cn]]; k <- C1$k; t0 <- Sys.time()
  res <- mclapply(seq_len(N_RUNS), function(r) {
    x <- get_r(k, r)
    lapply(C1$fams, function(E) {
      e1 <- eval_all_graphs(x$rL1, E, C1$ed$pairs, x$yte, k)
      e2 <- eval_all_graphs(x$rL2, E, C1$ed$pairs, x$yte, k)
      list(L1 = e1$acc, L2 = e2$acc, nf = e1$n_flag + e2$n_flag)
    })
  }, mc.cores = N_CORES, mc.preschedule = FALSE)
  n_flag <- sum(unlist(lapply(res, function(rr) sapply(rr, `[[`, "nf"))))
  n_flag_total <- n_flag_total + n_flag
  cat(sprintf("  config %s done in %.1f min (negative-p safeguard used %d times)\n",
              cn, as.numeric(difftime(Sys.time(), t0, units = "mins")), n_flag))

  rows <- list(); raw <- list()
  for (fam in names(C1$fams)) {
    E <- C1$fams[[fam]]; meta <- C1$id_map[C1$id_map$Family == fam, ]
    edges_str <- apply(E, 1, function(e) paste(sprintf("%d-%d", C1$ed$pairs[1, e], C1$ed$pairs[2, e]), collapse = " "))
    for (sv in c("L1", "L2")) {
      A <- sapply(res, function(rr) rr[[fam]][[sv]])
      if (!is.matrix(A)) A <- matrix(A, ncol = N_RUNS)
      colnames(A) <- sprintf("Acc_Run%02d", seq_len(N_RUNS))
      base <- data.frame(Config = cn, k = k, m = C1$m, Family = fam, Ref_ID = meta$Ref_ID,
                         Ref_Type = meta$Ref_Type, Aut = meta$Aut, Labeled = meta$Labeled,
                         Regular = meta$Regular, VT = meta$VT, Triangles = meta$Triangles,
                         Vertex_Orbits = meta$Vertex_Orbits, Edge_Orbits = meta$Edge_Orbits,
                         Lambda2 = meta$Lambda2, Degree_Seq = meta$Degree_Seq, SVM = paste0(sv, "-SVM"),
                         GraphIdx = seq_len(nrow(E)), stringsAsFactors = FALSE)
      rows[[paste(fam, sv)]] <- data.frame(base, Edges = edges_str,
        Accuracy = rowMeans(A), Accuracy_SD = apply(A, 1, sd),
        Accuracy_Min = apply(A, 1, min), Accuracy_Max = apply(A, 1, max), N_Runs = N_RUNS,
        A, stringsAsFactors = FALSE, check.names = FALSE)
      raw[[paste(fam, sv)]] <- data.frame(base[rep(seq_len(nrow(base)), N_RUNS), ],
                                          Run = rep(seq_len(N_RUNS), each = nrow(A)),
                                          Accuracy = as.vector(A), row.names = NULL)
    }
  }
  df_agg <- do.call(rbind, rows); rownames(df_agg) <- NULL
  saveRDS(df_agg, file.path(OUTPUT_DIR, sprintf("df_agg_%s.rds", cn)))
  saveRDS(do.call(rbind, raw), file.path(OUTPUT_DIR, sprintf("df_raw_%s.rds", cn)))
  type_summary <- df_agg %>%
    group_by(Config, Family, Ref_ID, Ref_Type, Aut, Labeled, Regular, VT, Triangles, Vertex_Orbits,
             Edge_Orbits, Lambda2, Degree_Seq, SVM) %>%
    summarise(N_graphs = n(), Mean = mean(Accuracy), Median = median(Accuracy), Max = max(Accuracy),
              Min = min(Accuracy), Range = max(Accuracy) - min(Accuracy),
              SD_between_graphs = sd(Accuracy), .groups = "drop") %>%
    arrange(SVM, desc(Aut), Ref_ID)
  write.csv(type_summary, file.path(OUTPUT_DIR, sprintf("type_summary_%s.csv", cn)), row.names = FALSE)
  ALL_ROWS[[cn]] <- df_agg; ALL_SUMMARY[[cn]] <- type_summary
}

df_agg_all <- do.call(rbind, ALL_ROWS); rownames(df_agg_all) <- NULL
saveRDS(df_agg_all, file.path(OUTPUT_DIR, "df_agg_all_configs.rds"))
write.csv(df_agg_all, file.path(OUTPUT_DIR, "df_agg_all_configs.csv"), row.names = FALSE)
write.csv(do.call(rbind, ALL_SUMMARY), file.path(OUTPUT_DIR, "type_summary_all_configs.csv"), row.names = FALSE)
cat("\nRows:", nrow(df_agg_all), "\n")
stopifnot(nrow(df_agg_all) == 2L * TOTAL_LABELED)
cat(sprintf("Negative-p safeguard used %d times in total.\n", n_flag_total))
cat(sprintf("Total time: %.1f min. Outputs in: %s\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins")), normalizePath(OUTPUT_DIR)))
