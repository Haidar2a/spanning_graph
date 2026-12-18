suppressPackageStartupMessages({
  library(igraph)
  library(quadprog)
  library(dplyr)
  library(parallel)
  library(Rcpp)
})

RUN_CONFIGS <- strsplit(Sys.getenv("RUN_CONFIGS",
                 "9_9,9_18,9_27,9_36"), ",")[[1]]
N_RUNS       <- as.integer(Sys.getenv("N_RUNS", "20"))
BASE_SEED    <- 120L
TUNE_MODE    <- "kfold"
TUNE_FOLDS   <- 5L
PLATT_CV     <- TRUE
PLATT_FOLDS  <- 5L
TUNE_METRIC  <- Sys.getenv("TUNE_METRIC", "acc")
PROB_METHOD  <- Sys.getenv("PROB_METHOD", "platt")
PLATT_PRIOR  <- Sys.getenv("PLATT_PRIOR", "laplace")
stopifnot(TUNE_METRIC %in% c("acc", "logloss"), PROB_METHOD %in% c("platt", "link"), PLATT_PRIOR %in% c("laplace", "jeffreys"))
MIN_PROB     <- 1e-7
C_GRID       <- 2^seq(-5, 15, 2)
G_GRID       <- 2^seq(-15, 15, 2)
N_RAND       <- as.integer(Sys.getenv("N_RAND", "20000"))
ENUM_ALL_MAX <- 50000L
REG_MAX      <- 2000L
SAMPLE_SEED  <- 2024L
N_CORES      <- as.integer(Sys.getenv("N_CORES", detectCores()))
DATA_DIR     <- Sys.getenv("DATA_DIR", "data/splits")
DATA_NAME    <- Sys.getenv("DATA_NAME", "catalan")
OUTPUT_DIR   <- Sys.getenv("OUTPUT_DIR", "results/real/catalan")
dir.create(OUTPUT_DIR, showWarnings = FALSE)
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
  if (vcount(g) >= 10L) {
    key <- numeric(nrow(P))
    for (t in seq_len(nrow(el))) key <- key + 2^(EDGE_ID[cbind(P[, el[t, 1]], P[, el[t, 2]])] - 1)
    keep <- which(!duplicated(key))
    E <- matrix(EDGE_ID[cbind(as.vector(P[keep, el[, 1]]), as.vector(P[keep, el[, 2]]))], length(keep))
    E <- t(apply(E, 1, sort))
    if (nrow(E) != expected_n) stop(sprintf("Expected %d labeled, got %d", expected_n, nrow(E)))
    storage.mode(E) <- "integer"
    return(E)
  }
  E  <- matrix(EDGE_ID[cbind(as.vector(P[, el[, 1]]), as.vector(P[, el[, 2]]))], nrow(P))
  E  <- t(apply(E, 1, sort))
  E  <- E[!duplicated(E), , drop = FALSE]
  if (nrow(E) != expected_n) stop(sprintf("Expected %d labeled, got %d", expected_n, nrow(E)))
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

g_C8   <- function() make_ring(8)
g_C9   <- function() make_ring(9)
g_comp_four_K2 <- function() complementer(mk(cbind(c(1, 3, 5, 7), c(2, 4, 6, 8)), 8L))
VT_CATALOG <- list(
  "8_8"  = list(list(name = "C8", aut = 16, build = g_C8)),
  "8_12" = list(list(name = "Cube_Q3", aut = 48, build = g_cube_Q3),
                list(name = "Mobius_M8", aut = 16, build = g_mobius_M8)),
  "8_16" = list(list(name = "K4_4", aut = 1152, build = g_K44),
                list(name = "Comp_Cube_Q3", aut = 48, build = function() complementer(g_cube_Q3())),
                list(name = "Comp_Mobius_M8", aut = 16, build = function() complementer(g_mobius_M8()))),
  "8_20" = list(list(name = "Comp_C8", aut = 16, build = g_complement_C8),
                list(name = "Comp_two_C4", aut = 128, build = g_complement_two_C4)),
  "8_24" = list(list(name = "Comp_four_K2", aut = 384, build = g_comp_four_K2)),
  "8_28" = list(list(name = "K8", aut = 40320, build = function() make_full_graph(8))),
  "9_9"  = list(list(name = "C9", aut = 18, build = g_C9)),
  "9_18" = list(list(name = "Circ_C9_12", aut = 18, build = function() g_circulant_9(c(1, 2))),
                list(name = "Circ_C9_13", aut = 18, build = function() g_circulant_9(c(1, 3))),
                list(name = "Rook_3x3", aut = 72, build = g_rook_3x3)),
  "9_27" = list(list(name = "Comp_C9", aut = 18, build = g_complement_C9),
                list(name = "Comp_three_C3", aut = 1296, build = g_complement_three_C3)),
  "9_36" = list(list(name = "K9", aut = 362880, build = function() make_full_graph(9)))
)
POP <- read.table(header = TRUE, text = "
Config VT_types VT_labeled NonVT_types NonVT_labeled
8_8   1  2520     88    1434048
8_12  2  3360   1167   28040712
8_16  3  3395   1287   30255540
8_20  2  2835    218    3105102
8_24  1   105     10      20370
8_28  1     1      0          0
9_9   1 20160    239   33759180
9_18  3 45360  33363 8956814286
9_27  2 20440    768   94122588
9_36  1     1      0          0")
REG_TYPES_EXPECTED <- c("8_8" = 1, "8_12" = 5, "8_16" = 6, "8_20" = 3, "8_24" = 1, "8_28" = 1,
                        "9_9" = 1, "9_18" = 16, "9_27" = 4, "9_36" = 1)

if (any(startsWith(RUN_CONFIGS, "10_"))) {
  VT10 <- readRDS(file.path(dirname(DATA_DIR), "vt_catalog_10.rds"))
  for (tp in VT10) VT_CATALOG[[sprintf("10_%d", tp$m)]] <- c(VT_CATALOG[[sprintf("10_%d", tp$m)]],
    list(list(name = tp$name, aut = tp$aut, build = local({ e <- tp$edges; function() mk(e, 10L) }))))
  POP <- rbind(POP, do.call(rbind, lapply(seq(10, 45, 5), function(m) {
    v <- Filter(function(t) t$m == m, VT10)
    data.frame(Config = sprintf("10_%d", m), VT_types = length(v), VT_labeled = sum(factorial(10) / sapply(v, `[[`, "aut")),
               NonVT_types = NA, NonVT_labeled = if (m == 45) 0 else Inf)
  })))
  REG_TYPES_EXPECTED <- c(REG_TYPES_EXPECTED, "10_10" = 1, "10_15" = 19, "10_20" = 59, "10_25" = 60,
                          "10_30" = 21, "10_35" = 5, "10_40" = 1, "10_45" = 1)
}
graph6_to_igraph <- function(s, n) {
  v <- utf8ToInt(s)[-1] - 63L
  bits <- as.vector(sapply(v, function(x) bitwAnd(bitwShiftR(x, 5:0), 1L)))
  ij <- do.call(rbind, lapply(2:n, function(j) cbind(seq_len(j - 1L), j)))
  mk(ij[bits[seq_len(nrow(ij))] == 1L, , drop = FALSE], n)
}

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
  for (tp in VT_CATALOG[[cn]]) {
    g <- tp$build(); inv <- type_invariants(g)
    stopifnot(vcount(g) == k, ecount(g) == m, is_connected(g), inv$VT, inv$Aut == tp$aut)
    vt_keys <- c(vt_keys, canon_key(g, ed$EDGE_ID))
    E <- expand_all_labeled(g, ed$EDGE_ID, as.integer(round(factorial(k) / tp$aut)), P)
    fams[[paste0("VT__", tp$name)]] <- list(E = E, Group = "VT", meta = cbind(
      Type_Name = tp$name, Labeled_in_type = factorial(k) / inv$Aut, inv)[rep(1, nrow(E)), ])
  }
  stopifnot(length(fams) == POP$VT_types[POP$Config == cn],
            sum(vapply(fams, function(f) NROW(f$E), 1L)) == POP$VT_labeled[POP$Config == cn])

  reg <- list(); tries <- 0L
  if (k >= 10L) {
    for (s6 in system2("geng", c("-cq", sprintf("-d%d", d), sprintf("-D%d", d), k), stdout = TRUE)) {
      g <- graph6_to_igraph(s6, k); reg[[canon_key(g, ed$EDGE_ID)]] <- g }
  }
  while (length(reg) < REG_TYPES_EXPECTED[cn] && tries < 200000L) {
    tries <- tries + 1L
    g <- sample_k_regular(k, d, directed = FALSE, multiple = FALSE)
    if (!is_connected(g)) next
    key <- canon_key(g, ed$EDGE_ID); if (is.null(reg[[key]])) reg[[key]] <- g
  }
  if (length(reg) != REG_TYPES_EXPECTED[cn]) stop("found ", length(reg), " regular types in ", cn)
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
ALL_GRAPHS <- Sys.getenv("ALL_GRAPHS", "FALSE") == "TRUE"

SAMPLED <- Sys.getenv("SAMPLED", "FALSE") == "TRUE"
N_SYM <- as.integer(Sys.getenv("N_SYM", "20000")); N_REG <- as.integer(Sys.getenv("N_REG", "2000"))
build_config_sampled <- function(cn) {
  k <- as.integer(strsplit(cn, "_")[[1]][1]); m <- as.integer(strsplit(cn, "_")[[1]][2]); d <- (2L * m) %/% k
  ed <- make_edge_id(k); M <- k * (k - 1) / 2
  RNGkind("L'Ecuyer-CMRG"); set.seed(SAMPLE_SEED + k * 100L + m)
  eid <- function(g) { el <- as_edgelist(g, names = FALSE); sort(ed$EDGE_ID[cbind(el[, 1], el[, 2])]) }
  fam <- function(E, grp, meta) { storage.mode(E) <- "integer"; rownames(meta) <- NULL; list(E = E, Group = grp, meta = meta) }
  fams <- list(); log <- character(0)
  if (m == M) {
    g <- make_full_graph(k); inv <- type_invariants(g)
    fams[["VT__complete"]] <- fam(matrix(eid(g), 1), "VT", cbind(Type_Name = sprintf("K%d", k), Labeled_in_type = 1, inv))
    return(list(k = k, m = m, d = d, ed = ed, fams = fams, log = "complete graph"))
  }
  ty <- readRDS(file.path(dirname(DATA_DIR), sprintf("vt_catalog_%d_types_by_degree", k), sprintf("d%02d.rds", d)))
  w <- 1 / sapply(ty, `[[`, "aut"); seen <- new.env(hash = TRUE); out <- vector("list", N_SYM); tix <- integer(N_SYM); n <- 0L
  while (n < N_SYM) {
    t <- sample.int(length(ty), 1L, prob = w); p <- sample.int(k); el <- ty[[t]]$edges
    e <- sort(ed$EDGE_ID[cbind(p[el[, 1]], p[el[, 2]])]); key <- paste(e, collapse = ",")
    if (is.null(seen[[key]])) { seen[[key]] <- TRUE; n <- n + 1L; out[[n]] <- e; tix[n] <- t }
  }
  ut <- sort(unique(tix))
  TIu <- do.call(rbind, mclapply(ut, function(t) type_invariants(make_graph(as.vector(t(ty[[t]]$edges)), n = k, directed = FALSE)),
                                 mc.cores = N_CORES))
  TIv <- TIu[match(tix, ut), ]
  fams[["VT__sample"]] <- fam(do.call(rbind, out), "VT",
    cbind(Type_Name = sprintf("VT_d%d_%05d", d, tix), Labeled_in_type = factorial(k) / TIv$Aut, TIv))
  per <- ceiling(N_REG * 1.2 / N_CORES); ER <- NULL
  if (!(d == 2L || d == k - 2L)) {
    reg <- mclapply(seq_len(N_CORES), function(i) {
      res <- list(); tries <- 0
      while (length(res) < per && tries < 1e6) {
        tries <- tries + 1
        g <- sample_degseq(rep(d, k), method = "vl")
        if (vertex_orbit_count(g) == 1L) next
        res[[length(res) + 1L]] <- eid(g)
      }
      res }, mc.cores = N_CORES, mc.set.seed = TRUE)
    reg <- unlist(reg, recursive = FALSE); reg <- reg[!duplicated(vapply(reg, paste, "", collapse = ","))]
    reg <- reg[seq_len(min(N_REG, length(reg)))]
    if (length(reg)) ER <- do.call(rbind, reg)
  }
  if (!is.null(ER)) {
    TIr <- do.call(rbind, mclapply(seq_len(nrow(ER)), function(i) type_invariants(graph_from_eidx(ER[i, ], ed$pairs, k)), mc.cores = N_CORES))
    fams[["RG__sample"]] <- fam(ER, "Regular_nonVT", cbind(Type_Name = sprintf("RG%05d", seq_len(nrow(ER))), Labeled_in_type = 1, TIr))
  }
  per <- ceiling(N_RAND * 1.05 / N_CORES)
  rnd <- mclapply(seq_len(N_CORES), function(i) {
    res <- list(); tries <- 0
    while (length(res) < per) {
      e <- sort(sample.int(ed$NP, m)); tries <- tries + 1
      g <- graph_from_eidx(e, ed$pairs, k)
      if (!is_connected(g) || vertex_orbit_count(g) == 1L) next
      res[[length(res) + 1L]] <- e
    }
    list(res = res, tries = tries) }, mc.cores = N_CORES, mc.set.seed = TRUE)
  acc_rate <- sum(sapply(rnd, function(z) length(z$res))) / sum(sapply(rnd, `[[`, "tries"))
  rnd <- unlist(lapply(rnd, `[[`, "res"), recursive = FALSE)
  rnd <- rnd[!duplicated(vapply(rnd, paste, "", collapse = ","))][seq_len(N_RAND)]
  EN <- do.call(rbind, rnd)
  TIn <- do.call(rbind, mclapply(seq_len(nrow(EN)), function(i) type_invariants(graph_from_eidx(EN[i, ], ed$pairs, k)), mc.cores = N_CORES))
  fams[["RN__sample"]] <- fam(EN, "Random_nonVT", cbind(Type_Name = sprintf("R%05d", seq_len(nrow(EN))), Labeled_in_type = factorial(k) / TIn$Aut, TIn))
  log <- sprintf("symmetric: %d labelings of %d types; regular non-VT: %d; non-VT: %d (connected acceptance %.4f)",
                 N_SYM, length(ty), if (is.null(ER)) 0L else nrow(ER), nrow(EN), acc_rate)
  list(k = k, m = m, d = d, ed = ed, fams = fams, log = log)
}
build_config_all <- function(cn) {
  k <- as.integer(strsplit(cn, "_")[[1]][1]); m <- as.integer(strsplit(cn, "_")[[1]][2])
  ed <- make_edge_id(k); S <- combn(ed$NP, m)
  chunks <- split(seq_len(ncol(S)), ceiling(seq_len(ncol(S)) / ceiling(ncol(S) / (N_CORES * 4L))))
  keys <- unlist(mclapply(chunks, function(cols) vapply(cols, function(c) {
    g <- graph_from_eidx(S[, c], ed$pairs, k)
    if (is_connected(g)) canon_key(g, ed$EDGE_ID) else NA_character_
  }, ""), mc.cores = N_CORES), use.names = FALSE)
  conn <- which(!is.na(keys)); ukeys <- unique(keys[conn])
  TI <- do.call(rbind, lapply(ukeys, function(key) {
    e <- as.integer(strsplit(key, ",")[[1]]); type_invariants(graph_from_eidx(e, ed$pairs, k)) }))
  tix <- match(keys[conn], ukeys)
  stopifnot(all(tabulate(tix, length(ukeys)) == round(factorial(k) / TI$Aut)))
  E <- t(S[, conn, drop = FALSE]); storage.mode(E) <- "integer"
  names_ <- sprintf("T%04d", seq_along(ukeys))
  meta <- cbind(Type_Name = names_[tix], Labeled_in_type = factorial(k) / TI$Aut[tix], TI[tix, ]); rownames(meta) <- NULL
  fams <- list()
  add <- function(nm, grp, rows) if (length(rows)) fams[[nm]] <<- list(E = E[rows, , drop = FALSE], Group = grp,
                                                                      meta = meta[rows, , drop = FALSE])
  vt <- TI$VT[tix]; rg <- TI$Regular[tix] & !vt
  vt_name <- function(key) {
    g <- graph_from_eidx(as.integer(strsplit(key, ",")[[1]]), ed$pairs, k)
    known <- list(make_ring(k), make_full_graph(k))
    nm <- c(sprintf("C%d", k), sprintf("K%d", k))
    if (k == 6L) { known <- c(known, list(make_full_bipartite_graph(3, 3), complementer(make_ring(6)), complementer(make_graph(~1-2, 3-4, 5-6))))
                   nm <- c(nm, "K3_3", "Prism", "Octahedron") }
    hit <- which(sapply(known, function(h) ecount(h) == ecount(g) && isomorphic(g, h)))
    if (length(hit)) nm[hit[1]] else sprintf("VT_m%d_aut%g", ecount(g), as.numeric(count_automorphisms(g)$group_size))
  }
  if (any(vt)) { vk <- unique(tix[vt]); lut <- setNames(sapply(ukeys[vk], vt_name), vk)
                 meta$Type_Name[vt] <- lut[as.character(tix[vt])] }
  add("VT__all", "VT", which(vt)); add("RG__all", "Regular_nonVT", which(rg)); add("RN__all", "Random_nonVT", which(!vt))
  for (f in names(fams)) rownames(fams[[f]]$meta) <- NULL
  log <- sprintf("all %d connected labeled graphs (of %d edge sets): %d types (VT %d, regular non-VT %d, other %d); VT graphs %d",
                 length(conn), ncol(S), length(ukeys), sum(TI$VT), sum(TI$Regular & !TI$VT), sum(!TI$Regular),
                 sum(vt))
  list(k = k, m = m, d = 2 * m / k, ed = ed, fams = fams, log = log)
}

read_libsvm <- function(path, p) {
  lines <- readLines(path); X <- matrix(0, length(lines), p); y <- integer(length(lines))
  for (t in seq_along(lines)) {
    s <- strsplit(lines[t], " ", fixed = TRUE)[[1]]; y[t] <- as.integer(s[1])
    if (length(s) > 1) { kv <- do.call(rbind, strsplit(s[-1], ":", fixed = TRUE))
      X[t, as.integer(kv[, 1])] <- as.numeric(kv[, 2]) }
  }
  list(X = X, y = y)
}
data_files <- function(r) file.path(DATA_DIR, c("train", "test"), sprintf(c("%s.scale-%d", "%s.scale.t-%d"), DATA_NAME, r - 1L))
N_FEAT <- max(sapply(seq_len(N_RUNS), function(r) max(sapply(readLines(data_files(r)[1]), function(l)
  max(as.integer(sub(":.*", "", strsplit(l, " ", fixed = TRUE)[[1]][-1])))))))
local({
  d1 <- read_libsvm(data_files(1)[1], N_FEAT); d2 <- read_libsvm(data_files(1)[2], N_FEAT)
  cat(sprintf("\n===== DATA =====\n  %s: %d runs, train %d x %d, test %d x %d, classes %s, range [%.3f, %.3f]\n",
              DATA_NAME, N_RUNS, nrow(d1$X), N_FEAT, nrow(d2$X), N_FEAT,
              paste(sort(unique(d1$y)), collapse = ","), min(d1$X, d2$X), max(d1$X, d2$X)))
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
  if (PLATT_PRIOR == "jeffreys") { tp <- (2 * np + 1)/(2 * np + 2); tn <- 1/(2 * nn + 2) } else {
    tp <- (np + 1)/(np + 2); tn <- 1/(nn + 2) }
  tt <- ifelse(y == 1, tp, tn)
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
          if (TUNE_METRIC == "acc") {
            acc[ci, gi, pi_] <- if (is.null(fit)) mean(yv == maj) else
              mean(ifelse(svm_score(fit, X[iva, , drop = FALSE]) > 0, pr[1], pr[2]) == yv)
          } else {
            p <- if (is.null(fit)) rep(mean(ym == 1), length(iva)) else {
              fv <- svm_score(fit, X[iva, , drop = FALSE])
              if (PROB_METHOD == "link") (1 + fv) / 2 else platt_prob(fv, platt_fit(svm_score(fit, X[itr, , drop = FALSE]), ym))
            }
            p <- pmin(pmax(p, MIN_PROB), 1 - MIN_PROB)
            acc[ci, gi, pi_] <- mean(ifelse(yv == pr[1], log(p), log(1 - p)))
          }
        }
      }
    }
    S <- S + apply(acc, c(1, 2), mean, na.rm = TRUE)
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
    if (PROB_METHOD == "link") {
      pij <- pmin(pmax((1 + svm_score(fit, Xte)) / 2, MIN_PROB), 1 - MIN_PROB)
    } else {
      fv_cal <- if (PLATT_CV) cv_decision_values(Xp, ym, hyp$gamma, hyp$C, type) else svm_score(fit, Xp)
      AB <- platt_fit(fv_cal, ym)
      pij <- pmin(pmax(platt_prob(svm_score(fit, Xte), AB), MIN_PROB), 1 - MIN_PROB)
    }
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
PERMS <- if (ALL_GRAPHS || SAMPLED) list() else lapply(setNames(nm = unique(sub("_.*", "", RUN_CONFIGS))), function(k) perm_matrix(seq_len(as.integer(k))))
CFG <- list()
for (cn in RUN_CONFIGS) {
  t0 <- Sys.time(); k <- as.integer(strsplit(cn, "_")[[1]][1])
  CFG[[cn]] <- if (SAMPLED) { x <- build_config_sampled(cn); invisible(gc()); x } else if (ALL_GRAPHS) build_config_all(cn) else build_config_graphs(cn, PERMS[[as.character(k)]])
  n_by <- tapply(sapply(CFG[[cn]]$fams, function(f) NROW(f$E)), sapply(CFG[[cn]]$fams, `[[`, "Group"), sum)
  cat(sprintf("  (%s) %s  [%.1f s]\n", sub("_", ",", cn),
              paste(sprintf("%s=%d", names(n_by), n_by), collapse = "  "),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  for (l in CFG[[cn]]$log) cat("        ", l, "\n")
}
rm(PERMS); invisible(gc())
TOTAL_GRAPHS <- sum(sapply(CFG, function(x) sum(sapply(x$fams, function(f) NROW(f$E)))))
if (ALL_GRAPHS) {
  A001187 <- c("3" = 4, "4" = 38, "5" = 728, "6" = 26704, "7" = 1866256)
  for (kk in unique(sapply(CFG, `[[`, "k"))) {
    n_conn <- sum(sapply(Filter(function(x) x$k == kk, CFG), function(x)
      sum(sapply(x$fams[names(x$fams) != "RG__all"], function(f) NROW(f$E)))))
    cat(sprintf("  k=%d: %d connected labeled graphs over all m (OEIS A001187: %s)\n", kk, n_conn, A001187[as.character(kk)]))
    if (length(CFG) == kk * (kk - 1) / 2 - kk + 2) stopifnot(n_conn == A001187[as.character(kk)])
  }
}
cat(sprintf("  total graphs = %d -> expected final rows = %d\n", TOTAL_GRAPHS, 2L * TOTAL_GRAPHS))

cat(sprintf("\n===== SVM TUNING + PLATT (tune=%s, %d folds, grid %dx%d, %d cores) =====\n",
            TUNE_MODE, TUNE_FOLDS, length(C_GRID), length(G_GRID), N_CORES))
ks <- sort(unique(sapply(CFG, `[[`, "k")))
jobs <- expand.grid(run = seq_len(N_RUNS), k = ks)
settings_key <- local({
  f <- tempfile(); on.exit(unlink(f))
  writeLines(deparse(list(ks, N_RUNS, BASE_SEED, TUNE_MODE, TUNE_FOLDS, TUNE_METRIC, PROB_METHOD, PLATT_PRIOR,
                          PLATT_CV, PLATT_FOLDS, MIN_PROB, C_GRID, G_GRID,
                          unname(tools::md5sum(unlist(lapply(seq_len(N_RUNS), data_files)))))), f)
  substr(unname(tools::md5sum(f)), 1, 12)
})
RCACHE_FILE <- file.path(OUTPUT_DIR, sprintf("rcache_%s.rds", settings_key))
if (file.exists(RCACHE_FILE)) {
  RCACHE <- readRDS(RCACHE_FILE); cat("  loaded cached probabilities (same settings):", RCACHE_FILE, "\n")
} else {
  RCACHE <- mclapply(seq_len(nrow(jobs)), function(j) {
    r <- jobs$run[j]; k <- jobs$k[j]
    ed <- make_edge_id(k); ALL_PAIRS <- lapply(seq_len(ed$NP), function(i) ed$pairs[, i])
    fl <- data_files(r); tr <- read_libsvm(fl[1], N_FEAT); te <- read_libsvm(fl[2], N_FEAT)
    if (min(tr$y, te$y) == 0L) { tr$y <- tr$y + 1L; te$y <- te$y + 1L }
    stopifnot(setequal(unique(tr$y), seq_len(k)), all(te$y %in% seq_len(k)))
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
    edges_str <- if (SAMPLED) NA_character_ else
      apply(E, 1, function(e) paste(sprintf("%d-%d", C1$ed$pairs[1, e], C1$ed$pairs[2, e]), collapse = " "))
    for (sv in c("L1", "L2")) {
      A <- sapply(res, function(rr) rr[[fn]][[sv]])
      if (!is.matrix(A)) A <- matrix(A, ncol = N_RUNS)
      colnames(A) <- sprintf("Acc_Run%02d", seq_len(N_RUNS))
      rows[[paste(fn, sv)]] <- data.frame(Config = cn, k = k, m = C1$m, Degree = C1$d, Group = f$Group,
        Family = fn, f$meta, SVM = paste0(sv, "-SVM"), GraphIdx = seq_len(nrow(E)), Edges = edges_str,
        Accuracy = rowMeans(A), Accuracy_SD = apply(A, 1, sd), Accuracy_Min = apply(A, 1, min),
        Accuracy_Max = apply(A, 1, max), N_Runs = N_RUNS, A, stringsAsFactors = FALSE, check.names = FALSE)
      raw[[paste(fn, sv)]] <- data.frame(Config = cn, Group = f$Group, Family = fn,
        Type_Name = rep(f$meta$Type_Name, N_RUNS), SVM = paste0(sv, "-SVM"),
        GraphIdx = rep(seq_len(nrow(E)), N_RUNS), Run = rep(seq_len(N_RUNS), each = nrow(E)),
        Accuracy = as.vector(A), stringsAsFactors = FALSE)
    }
  }
  df_agg <- do.call(rbind, rows); rownames(df_agg) <- NULL
  saveRDS(df_agg, file.path(OUTPUT_DIR, sprintf("df_agg_%s.rds", cn)))
  saveRDS(do.call(rbind, raw), file.path(OUTPUT_DIR, sprintf("df_raw_%s.rds", cn)))
  ALL_ROWS[[cn]] <- df_agg
}

df_agg_all <- do.call(rbind, ALL_ROWS); rownames(df_agg_all) <- NULL
saveRDS(df_agg_all, file.path(OUTPUT_DIR, "df_agg_all_configs.rds"))
if (Sys.getenv("WRITE_CSV", "TRUE") == "TRUE")
  write.csv(df_agg_all, file.path(OUTPUT_DIR, "df_agg_all_configs.csv"), row.names = FALSE)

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
