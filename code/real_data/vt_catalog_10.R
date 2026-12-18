suppressPackageStartupMessages(library(igraph))
k <- 10L
canon <- function(g) paste(sort(apply(as_edgelist(permute(g, canonical_permutation(g)$labeling)), 1, paste, collapse = "-")),
                           collapse = ",")
from_adj <- function(A) graph_from_adjacency_matrix(A, mode = "undirected")
cayley <- function(mult, S) {
  A <- matrix(0L, k, k)
  for (a in 1:k) for (s in S) { b <- mult(a, s); A[a, b] <- A[b, a] <- 1L }
  from_adj(A)
}
gs <- list()
z_mult <- function(a, s) ((a - 1L + s) %% 10L) + 1L
z_cls <- list(c(1, 9), c(2, 8), c(3, 7), c(4, 6), 5)
for (bits in 0:31) gs[[length(gs) + 1]] <- cayley(z_mult, unlist(z_cls[as.logical(bitwAnd(bits, 2^(0:4)))]))
d_mult <- function(a, s) {
  f1 <- (a - 1L) %/% 5L; r1 <- (a - 1L) %% 5L
  ((f1 + s[1]) %% 2L) * 5L + ((if (s[1] == 1L) -r1 else r1) + s[2]) %% 5L + 1L
}
d_cls <- list(list(c(0, 1), c(0, 4)), list(c(0, 2), c(0, 3)), list(c(1, 0)), list(c(1, 1)), list(c(1, 2)), list(c(1, 3)), list(c(1, 4)))
for (bits in 0:127) gs[[length(gs) + 1]] <- cayley(d_mult, unlist(d_cls[as.logical(bitwAnd(bits, 2^(0:6)))], recursive = FALSE))
P <- make_graph("Petersen"); gs <- c(gs, list(P, complementer(P)))

u <- gs[!duplicated(sapply(gs, canon))]
vertex_orbits <- function(g) {
  par <- seq_len(vcount(g)); f <- function(x) { while (par[x] != x) x <- par[x]; x }
  for (p in automorphism_group(g)) { p <- as.integer(p)
    for (v in seq_along(p)) { a <- f(v); b <- f(p[v]); if (a != b) par[a] <- b } }
  length(unique(vapply(seq_along(par), f, 1L)))
}
stopifnot(length(u) == 22L, all(sapply(u, vertex_orbits) == 1L))

iso <- function(g, h) vcount(g) == vcount(h) && ecount(g) == ecount(h) && isomorphic(g, h)
KNOWN <- list(C10 = make_ring(10), Petersen = P, Comp_Petersen = complementer(P),
              Prism_C5xK2 = make_graph(~1-2-3-4-5-1, 6-7-8-9-10-6, 1-6, 2-7, 3-8, 4-9, 5-10),
              Mobius_M10 = make_graph(~1-2-3-4-5-6-7-8-9-10-1, 1-6, 2-7, 3-8, 4-9, 5-10),
              K5_5 = make_full_bipartite_graph(5, 5), Comp_C10 = complementer(make_ring(10)),
              Comp_two_C5 = complementer(make_graph(~1-2-3-4-5-1, 6-7-8-9-10-6)),
              Comp_five_K2 = complementer(make_graph(~1-2, 3-4, 5-6, 7-8, 9-10)), K10 = make_full_graph(10))
KNOWN$Comp_Prism <- complementer(KNOWN$Prism_C5xK2); KNOWN$Comp_Mobius <- complementer(KNOWN$Mobius_M10)

con <- u[sapply(u, is_connected)]
cat_list <- lapply(con, function(g) {
  aut <- as.numeric(count_automorphisms(g)$group_size)
  nm <- names(KNOWN)[sapply(KNOWN, iso, g = g)]
  if (!length(nm)) nm <- sprintf("VT10_m%d_aut%g", ecount(g), aut)
  list(name = nm[1], m = ecount(g), aut = aut, edges = as_edgelist(g, names = FALSE))
})
cat_list <- cat_list[order(sapply(cat_list, `[[`, "m"), -sapply(cat_list, `[[`, "aut"))]
saveRDS(cat_list, "data/vt_catalog_10.rds")
tab <- data.frame(m = sapply(cat_list, `[[`, "m"), name = sapply(cat_list, `[[`, "name"),
                  aut = sapply(cat_list, `[[`, "aut"), labeled = factorial(10) / sapply(cat_list, `[[`, "aut"))
print(tab, row.names = FALSE)
