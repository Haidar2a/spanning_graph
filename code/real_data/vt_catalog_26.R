suppressPackageStartupMessages({ library(igraph); library(parallel) })
k <- 26L; NC <- detectCores()
canon <- function(g) paste(sort(apply(as_edgelist(permute(g, canonical_permutation(g)$labeling)), 1, paste, collapse = "-")),
                           collapse = ",")
graph_from_S <- function(mult, S) {
  el <- do.call(rbind, lapply(seq_len(k), function(a) cbind(a, vapply(S, function(s) mult(a, s), 1L))))
  el <- el[el[, 1] < el[, 2], , drop = FALSE]
  simplify(make_graph(as.vector(t(el)), n = k, directed = FALSE))
}
z_mult <- function(a, s) as.integer(((a - 1L + s) %% 26L) + 1L)
z_cls <- c(lapply(1:12, function(i) c(i, 26L - i)), list(13L))
d_mult <- function(a, s) { f1 <- (a - 1L) %/% 13L; r1 <- (a - 1L) %% 13L
  as.integer(((f1 + s[1]) %% 2L) * 13L + ((if (s[1] == 1L) -r1 else r1) + s[2]) %% 13L + 1L) }
d_cls <- c(lapply(1:6, function(i) list(c(0L, i), c(0L, 13L - i))), lapply(0:12, function(j) list(c(1L, j))))

enumerate <- function(mult, cls, nbits, flatten) {
  chunks <- split(0:(2^nbits - 1), cut(0:(2^nbits - 1), NC * 8, labels = FALSE))
  res <- mclapply(chunks, function(bits_vec) {
    out <- list()
    for (bits in bits_vec) {
      sel <- cls[as.logical(bitwAnd(bits, 2^(0:(nbits - 1))))]
      if (!length(sel)) next
      S <- flatten(sel); g <- graph_from_S(mult, S)
      d <- unique(degree(g)); if (length(d) != 1 || d < 2 || d > 24 || !is_connected(g)) next
      key <- canon(g); if (is.null(out[[key]])) out[[key]] <- g
    }
    out
  }, mc.cores = NC)
  res <- unlist(res, recursive = FALSE); res[!duplicated(names(res))]
}
t0 <- Sys.time()
gz <- enumerate(z_mult, z_cls, 13L, function(sel) unlist(sel))
gd <- enumerate(d_mult, d_cls, 19L, function(sel) unlist(sel, recursive = FALSE))
all <- c(gz, gd); all <- all[!duplicated(names(all))]
cat(sprintf("Z26 types %d, D13 types %d, union %d  [%.1f min]\n", length(gz), length(gd), length(all),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
vo <- function(g) { par <- seq_len(vcount(g)); f <- function(x) { while (par[x] != x) x <- par[x]; x }
  for (p in automorphism_group(g)) { p <- as.integer(p); for (v in seq_along(p)) { a <- f(v); b <- f(p[v]); if (a != b) par[a] <- b } }
  length(unique(vapply(seq_along(par), f, 1L))) }
cat_list <- mclapply(all, function(g) list(d = degree(g)[1], m = ecount(g), aut = as.numeric(count_automorphisms(g)$group_size),
                                           vt = vo(g) == 1L, edges = as_edgelist(g, names = FALSE)), mc.cores = NC)
stopifnot(all(sapply(cat_list, `[[`, "vt")))
cat_list <- cat_list[order(sapply(cat_list, `[[`, "d"), -sapply(cat_list, `[[`, "aut"))]
names(cat_list) <- NULL
saveRDS(cat_list, "data/vt_catalog_26.rds")
tab <- table(sapply(cat_list, `[[`, "d")); print(tab)
cat("total symmetric types:", length(cat_list), "\n")
