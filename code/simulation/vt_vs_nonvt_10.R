suppressPackageStartupMessages({
  library(igraph)
  library(quadprog)
  library(dplyr)
  library(parallel)
  library(Rcpp)
})

RUN_CONFIGS <- strsplit(Sys.getenv("RUN_CONFIGS",
                 "10_10,10_15,10_20,10_25,10_30,10_35,10_40,10_45"), ",")[[1]]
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
N_RAND       <- as.integer(Sys.getenv("N_RAND", "20000"))
ENUM_ALL_MAX <- 50000L
REG_MAX      <- 2000L
SAMPLE_SEED  <- 2024L
N_CORES      <- detectCores()
OUTPUT_DIR   <- Sys.getenv("OUTPUT_DIR", "results/simulation/kappa8/VT_vs_nonVT_10")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
t_start <- Sys.time()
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
perm_matrix <- function(v) {
  if (length(v) == 1L) return(matrix(v, 1, 1))
  do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], perm_matrix(v[-i]))))
}
expand_all_labeled <- function(g, EDGE_ID, expected_n, P) {
  el <- as_edgelist(g, names = FALSE)
  E  <- matrix(EDGE_ID[cbind(as.vector(P[, el[, 1]]), as.vector(P[, el[, 2]]))], nrow(P))
  E  <- t(apply(E, 1, sort))
  E  <- E[!duplicated(E), , drop = FALSE]
  if (nrow(E) != expected_n) stop(sprintf("Expected %d labeled, got %d", expected_n, nrow(E)))
  storage.mode(E) <- "integer"
  E
}

expand_all_labeled <- function(g, EDGE_ID, expected_n, P) {
  el <- as_edgelist(g, names = FALSE); NP <- max(EDGE_ID); mask <- numeric(nrow(P))
  for (t in seq_len(nrow(el))) mask <- mask + 2^(EDGE_ID[cbind(P[, el[t, 1]], P[, el[t, 2]])] - 1)
  u <- unique(mask)
  if (length(u) != expected_n) stop(sprintf("Expected %d labeled, got %d", expected_n, length(u)))
  B <- matrix(FALSE, length(u), NP); x <- u
  for (b in seq_len(NP)) { B[, b] <- (x %% 2) == 1; x <- floor(x / 2) }
  stopifnot(all(rowSums(B) == nrow(el)))
  E <- matrix(((which(t(B)) - 1L) %% NP) + 1L, ncol = nrow(el), byrow = TRUE)
  storage.mode(E) <- "integer"
  E
}

mk <- function(el, n) make_graph(edges = as.vector(t(el)), n = n, directed = FALSE)
g_cube_Q3 <- function() {
  el <- matrix(0L, 0, 2)
  for (a in 0:7) for (b in 0:7)
    if (a < b && sum(as.integer(intToBits(bitwXor(a, b))[1:3])) == 1L)
      el <- rbind(el, c(a + 1L, b + 1L))
  mk(el, 8L)
}
g_mobius_M8 <- function() mk(rbind(cbind(1:8, c(2:8, 1)), cbind(1:4, 5:8)), 8L)
g_K44 <- function() make_full_bipartite_graph(4, 4, directed = FALSE)
g_complement_C8 <- function() complementer(make_ring(8))
g_complement_two_C4 <- function()
  complementer(mk(matrix(c(1,2, 2,3, 3,4, 4,1, 5,6, 6,7, 7,8, 8,5), ncol = 2, byrow = TRUE), 8L))
g_circulant_9 <- function(steps) {
  el <- matrix(0L, 0, 2)
  for (i in 1:9) for (s in steps) el <- rbind(el, c(i, ((i - 1L + s) %% 9L) + 1L))
  simplify(mk(el, 9L))
}
g_rook_3x3 <- function() {
  el <- matrix(0L, 0, 2)
  for (r in 1:3) for (c1 in 1:2) for (c2 in (c1 + 1):3)
    el <- rbind(el, c(3 * (r - 1) + c1, 3 * (r - 1) + c2))
  for (c in 1:3) for (r1 in 1:2) for (r2 in (r1 + 1):3)
    el <- rbind(el, c(3 * (r1 - 1) + c, 3 * (r2 - 1) + c))
  mk(el, 9L)
}
g_complement_C9 <- function() complementer(make_ring(9))
g_complement_three_C3 <- function()
  complementer(mk(matrix(c(1,2, 2,3, 3,1, 4,5, 5,6, 6,4, 7,8, 8,9, 9,7), ncol = 2, byrow = TRUE), 9L))

REG_CAT <- read.csv("data/graph_catalog_k10/regular_types_k10.csv", stringsAsFactors = FALSE)
REG_CAT$VT <- as.logical(REG_CAT$VT)
graph_from_string <- function(s, k) mk(do.call(rbind, lapply(strsplit(strsplit(s, " ")[[1]], "-"), as.integer)), k)
POP <- read.table(header = TRUE, text = "
Config  VT_types VT_labeled NonVT_types NonVT_labeled
10_10   1  181440     656         879926400
10_15   3  393120  112615      288982595880
10_20   3  207900 1032751     3096619826895
10_25   4  208026 1057892     3163861795185
10_30   3  393120  136367      344847554544
10_35   2  199584    2766        3189987342
10_40   1     945      25           1220814
10_45   1       1       0                 0")
POP$NonVT_labeled <- as.numeric(POP$NonVT_labeled)
canon_key <- function(g, EDGE_ID) {
  cg <- permute(g, canonical_permutation(g)$labeling)
  paste(sort(EDGE_ID[as_edgelist(cg, names = FALSE)]), collapse = ",")
}
graph_from_eidx <- function(e, pairs, k) make_graph(as.vector(pairs[, e]), n = k, directed = FALSE)
type_invariants <- function(g) {
  vo <- vertex_orbit_count(g); dg <- degree(g)
  data.frame(Aut = as.numeric(count_automorphisms(g)$group_size), Regular = length(unique(dg)) == 1L,
             VT = vo == 1L, Triangles = n_triangles(g), Vertex_Orbits = vo,
             Edge_Orbits = edge_orbit_count(g), Lambda2 = round(lambda2_norm(g), 6),
             Degree_Seq = paste(sort(dg, decreasing = TRUE), collapse = "."),
             Degree_Var = mean((dg - mean(dg))^2))
}
labelings_of <- function(g, EDGE_ID, n_total, n_max, P) {
  if (n_total <= n_max) return(expand_all_labeled(g, EDGE_ID, n_total, P))
  el <- as_edgelist(g, names = FALSE); k <- vcount(g); seen <- new.env(hash = TRUE); out <- list()
  while (length(out) < n_max) {
    p <- sample.int(k)
    e <- sort(EDGE_ID[cbind(p[el[, 1]], p[el[, 2]])]); key <- paste(e, collapse = ",")
    if (is.null(seen[[key]])) { seen[[key]] <- TRUE; out[[length(out) + 1L]] <- e }
  }
  E <- do.call(rbind, out); storage.mode(E) <- "integer"; E
}

build_config_graphs <- function(cn, P) {
  k <- as.integer(strsplit(cn, "_")[[1]][1]); m <- as.integer(strsplit(cn, "_")[[1]][2])
  d <- 2L * m / k; ed <- make_edge_id(k); set.seed(SAMPLE_SEED + k * 100L + m)
  fams <- list(); log <- character(0)

  vt_keys <- character(0)
  cat_m <- REG_CAT[REG_CAT$m == m, ]
  if (m == k * (k - 1) / 2) cat_m <- data.frame(d = k - 1, m = m, Type = 1, VT = TRUE, Aut = factorial(k),
    Edges = paste(apply(combn(k, 2), 2, paste, collapse = "-"), collapse = " "))
  for (ti in which(cat_m$VT)) {
    tp <- list(name = sprintf("VT_%02d_Aut%d", cat_m$Type[ti], cat_m$Aut[ti]), aut = cat_m$Aut[ti])
    g <- graph_from_string(cat_m$Edges[ti], k); inv <- type_invariants(g)
    stopifnot(vcount(g) == k, ecount(g) == m, is_connected(g), inv$VT, inv$Aut == tp$aut)
    vt_keys <- c(vt_keys, canon_key(g, ed$EDGE_ID))
    E <- expand_all_labeled(g, ed$EDGE_ID, as.integer(round(factorial(k) / tp$aut)), P)
    fams[[paste0("VT__", tp$name)]] <- list(E = E, Group = "VT", meta = cbind(
      Type_Name = tp$name, Labeled_in_type = factorial(k) / inv$Aut, inv)[rep(1, nrow(E)), ])
  }
  stopifnot(length(fams) == POP$VT_types[POP$Config == cn],
            sum(sapply(fams, function(f) nrow(f$E))) == POP$VT_labeled[POP$Config == cn])

  reg <- list()
  for (ti in seq_len(nrow(cat_m))) {
    g <- graph_from_string(cat_m$Edges[ti], k)
    stopifnot(is_connected(g), all(degree(g) == d), as.numeric(count_automorphisms(g)$group_size) == cat_m$Aut[ti],
              (vertex_orbit_count(g) == 1L) == cat_m$VT[ti])
    reg[[canon_key(g, ed$EDGE_ID)]] <- g
  }
  if (length(reg) != nrow(cat_m)) stop("duplicate regular types in catalog for ", cn)
  reg_vt <- names(reg)[vapply(reg, function(g) vertex_orbit_count(g) == 1L, TRUE)]
  if (!setequal(reg_vt, vt_keys)) stop("VT catalog incomplete/incorrect for ", cn)
  ri <- 0L
  for (key in setdiff(names(reg), vt_keys)) {
    g <- reg[[key]]; inv <- type_invariants(g); ri <- ri + 1L; nm <- sprintf("RegNonVT_%02d", ri)
    E <- labelings_of(g, ed$EDGE_ID, as.integer(round(factorial(k) / inv$Aut)), REG_MAX, P)
    fams[[paste0("RG__", nm)]] <- list(E = E, Group = "Regular_nonVT", meta = cbind(
      Type_Name = nm, Labeled_in_type = factorial(k) / inv$Aut, inv)[rep(1, nrow(E)), ])
  }
  log <- c(log, sprintf("%d-regular connected types: %d (VT %d, non-VT %d)", d, length(reg),
                        length(vt_keys), length(reg) - length(vt_keys)))

  pop <- POP$NonVT_labeled[POP$Config == cn]
  if (pop > 0) {
    type_env <- new.env(hash = TRUE); type_list <- list()
    classify <- function(e) {
      g <- graph_from_eidx(e, ed$pairs, k); key <- canon_key(g, ed$EDGE_ID)
      ti <- type_env[[key]]
      if (is.null(ti)) {
        inv <- type_invariants(g)
        if (inv$VT) ti <- 0L else {
          type_list[[length(type_list) + 1L]] <<- inv; ti <- length(type_list) }
        type_env[[key]] <- ti
      }
      ti
    }
    if (pop <= ENUM_ALL_MAX) {
      S <- combn(ed$NP, m); keep <- integer(0); tix <- integer(0)
      for (c in seq_len(ncol(S))) {
        if (!is_connected(graph_from_eidx(S[, c], ed$pairs, k))) next
        ti <- classify(S[, c]); if (ti > 0) { keep <- c(keep, c); tix <- c(tix, ti) }
      }
      E <- t(S[, keep, drop = FALSE]); how <- "full population"
      stopifnot(nrow(E) == pop, length(type_list) == POP$NonVT_types[POP$Config == cn])
    } else {
      seen <- new.env(hash = TRUE); out <- vector("list", N_RAND); tix <- integer(N_RAND); n <- 0L
      while (n < N_RAND) {
        e <- sort(sample.int(ed$NP, m)); key <- paste(e, collapse = ",")
        if (!is.null(seen[[key]])) next
        seen[[key]] <- TRUE
        if (!is_connected(graph_from_eidx(e, ed$pairs, k))) next
        ti <- classify(e); if (ti == 0L) next
        n <- n + 1L; out[[n]] <- e; tix[n] <- ti
      }
      E <- do.call(rbind, out); how <- sprintf("uniform sample of %d", N_RAND)
    }
    storage.mode(E) <- "integer"
    TI <- do.call(rbind, type_list)
    meta <- cbind(Type_Name = sprintf("T%05d", tix), Labeled_in_type = factorial(k) / TI$Aut[tix], TI[tix, ])
    rownames(meta) <- NULL
    fams[["RN__random"]] <- list(E = E, Group = "Random_nonVT", meta = meta)
    log <- c(log, sprintf("random non-VT: %s -> %d graphs covering %d of %s non-VT types",
                          how, nrow(E), length(type_list), format(POP$NonVT_types[POP$Config == cn], big.mark = ",")))
  }
  for (f in names(fams)) rownames(fams[[f]]$meta) <- NULL
  list(k = k, m = m, d = d, ed = ed, fams = fams, log = log)
}
TAMMES_OPT_DEG <- c("10" = 66.1468)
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
CENTERS <- list("10" = tammes_numeric(10L))
centers_k <- function(k) CENTERS[[as.character(k)]]
cat("\n===== TAMMES CHECK =====\n")
local({
  a <- min_angle_deg(centers_k(10L))
  cat(sprintf("  k=10  min angle = %.4f deg | known optimum = %.4f deg\n", a, TAMMES_OPT_DEG["10"]))
  stopifnot(abs(a - TAMMES_OPT_DEG["10"]) < 1e-3)
})
write.csv(data.frame(k = 10, Center = 1:10, centers_k(10L), MinAngleDeg = min_angle_deg(centers_k(10L))),
          file.path(OUTPUT_DIR, "tammes_centers.csv"), row.names = FALSE)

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

cat("\n===== GRAPH SETS =====\n")
PERMS <- list("10" = perm_matrix(1:10))
CFG <- list()
for (cn in RUN_CONFIGS) {
  t0 <- Sys.time(); k <- as.integer(strsplit(cn, "_")[[1]][1])
  CFG[[cn]] <- build_config_graphs(cn, PERMS[[as.character(k)]])
  n_by <- tapply(sapply(CFG[[cn]]$fams, function(f) nrow(f$E)), sapply(CFG[[cn]]$fams, `[[`, "Group"), sum)
  cat(sprintf("  (%s) %s  [%.1f s]\n", sub("_", ",", cn),
              paste(sprintf("%s=%d", names(n_by), n_by), collapse = "  "),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  for (l in CFG[[cn]]$log) cat("        ", l, "\n")
}
rm(PERMS); invisible(gc())
TOTAL_GRAPHS <- sum(sapply(CFG, function(x) sum(sapply(x$fams, function(f) nrow(f$E)))))
cat(sprintf("  total graphs = %d -> expected final rows = %d\n", TOTAL_GRAPHS, 2L * TOTAL_GRAPHS))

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
  C1 <- CFG[[cn]]; Eall <- do.call(rbind, lapply(C1$fams, `[[`, "E"))
  ALL_PAIRS <- lapply(seq_len(C1$ed$NP), function(i) C1$ed$pairs[, i])
  set.seed(42); E <- Eall[sample(nrow(Eall), min(200, nrow(Eall))), , drop = FALSE]
  md <- 0
  for (run in unique(c(1L, N_RUNS))) for (rr in c("rL1", "rL2")) {
    x <- get_r(C1$k, run)
    a_cpp <- eval_all_graphs(x[[rr]], E, C1$ed$pairs, x$yte, C1$k)$acc
    a_R   <- apply(E, 1, function(e) eval_graph_R_original(x[[rr]], e, x$yte, C1$k, ALL_PAIRS))
    md <- max(md, abs(a_cpp - a_R))
  }
  cat(sprintf("  C++ vs original R eval_graph (%s, %d graphs): max |diff| = %g\n", cn, nrow(E), md))
  stopifnot(md < 1e-12)
})

cat("\n===== WLW-SUBGRAPH COUPLING =====\n")
ALL_ROWS <- list(); n_flag_total <- 0L
for (cn in RUN_CONFIGS) {
  C1 <- CFG[[cn]]; k <- C1$k; t0 <- Sys.time()
  res <- mclapply(seq_len(N_RUNS), function(r) {
    x <- get_r(k, r)
    lapply(C1$fams, function(f) {
      e1 <- eval_all_graphs(x$rL1, f$E, C1$ed$pairs, x$yte, k)
      e2 <- eval_all_graphs(x$rL2, f$E, C1$ed$pairs, x$yte, k)
      list(L1 = e1$acc, L2 = e2$acc, nf = e1$n_flag + e2$n_flag)
    })
  }, mc.cores = N_CORES, mc.preschedule = FALSE)
  bad <- vapply(res, function(z) inherits(z, "try-error"), TRUE)
  if (any(bad)) stop("coupling failed for config ", cn)
  n_flag <- sum(unlist(lapply(res, function(rr) sapply(rr, `[[`, "nf"))))
  n_flag_total <- n_flag_total + n_flag
  cat(sprintf("  config %s done in %.1f min (negative-p safeguard used %d times)\n",
              cn, as.numeric(difftime(Sys.time(), t0, units = "mins")), n_flag))

  rows <- list(); raw <- list()
  for (fn in names(C1$fams)) {
    f <- C1$fams[[fn]]; E <- f$E
    edges_str <- apply(E, 1, function(e) paste(sprintf("%d-%d", C1$ed$pairs[1, e], C1$ed$pairs[2, e]), collapse = " "))
    for (sv in c("L1", "L2")) {
      A <- sapply(res, function(rr) rr[[fn]][[sv]])
      if (!is.matrix(A)) A <- matrix(A, ncol = N_RUNS)
      colnames(A) <- sprintf("Acc_Run%02d", seq_len(N_RUNS))
      rows[[paste(fn, sv)]] <- data.frame(Config = cn, k = k, m = C1$m, Degree = C1$d, Group = f$Group,
        Family = fn, f$meta, SVM = paste0(sv, "-SVM"), GraphIdx = seq_len(nrow(E)), Edges = edges_str,
        Accuracy = rowMeans(A), Accuracy_SD = apply(A, 1, sd), Accuracy_Min = apply(A, 1, min),
        Accuracy_Max = apply(A, 1, max), N_Runs = N_RUNS, A, stringsAsFactors = FALSE, check.names = FALSE)
    }
  }
  df_agg <- do.call(rbind, rows); rownames(df_agg) <- NULL
  saveRDS(df_agg, file.path(OUTPUT_DIR, sprintf("df_agg_%s.rds", cn)))
  ALL_ROWS[[cn]] <- df_agg
}

df_agg_all <- do.call(rbind, ALL_ROWS); rownames(df_agg_all) <- NULL
saveRDS(df_agg_all, file.path(OUTPUT_DIR, "df_agg_all_configs.rds"))

group_summary <- df_agg_all %>% group_by(Config, k, m, Group, SVM) %>%
  summarise(N_graphs = n(), N_types = n_distinct(Type_Name), Mean = mean(Accuracy),
            Median = median(Accuracy), Min = min(Accuracy), Max = max(Accuracy), .groups = "drop")
type_summary <- df_agg_all %>%
  group_by(Config, k, m, Group, Type_Name, Aut, Labeled_in_type, Regular, VT, Triangles,
           Vertex_Orbits, Edge_Orbits, Lambda2, Degree_Seq, Degree_Var, SVM) %>%
  summarise(N_graphs = n(), Mean = mean(Accuracy), Median = median(Accuracy), Min = min(Accuracy),
            Max = max(Accuracy), .groups = "drop")
write.csv(group_summary, file.path(OUTPUT_DIR, "group_summary.csv"), row.names = FALSE)
write.csv(type_summary,  file.path(OUTPUT_DIR, "type_summary.csv"),  row.names = FALSE)
options(width = 200)
print(as.data.frame(group_summary %>% filter(SVM == "L2-SVM")), digits = 4, row.names = FALSE)
cat("\nRows:", nrow(df_agg_all), "\n")
stopifnot(nrow(df_agg_all) == 2L * TOTAL_GRAPHS)
cat(sprintf("Negative-p safeguard used %d times in total.\n", n_flag_total))
cat(sprintf("Total time: %.1f min. Outputs in: %s\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins")), normalizePath(OUTPUT_DIR)))
