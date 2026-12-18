library(dplyr)
library(tidyr)
library(ARTool)

dir.create("results/simulation/summary", showWarnings = FALSE)

DIRS <- list(
  "4"  = c(small = "results/simulation/kappa4/all_graphs_k4_7",  mid = "results/simulation/kappa4/all_connected_6_9_7_14",  big = "results/simulation/kappa4/VT_vs_nonVT_8_9"),
  "8"  = c(small = "results/simulation/kappa8/all_graphs_k4_7",         mid = "results/simulation/kappa8/all_connected_6_9_7_14",         big = "results/simulation/kappa8/VT_vs_nonVT_8_9"),
  "16" = c(small = "results/simulation/kappa16/all_graphs_k4_7", mid = "results/simulation/kappa16/all_connected_6_9_7_14", big = "results/simulation/kappa16/VT_vs_nonVT_8_9"))

to_long <- function(d, keep) {
  rc <- grep("^Acc_Run", names(d), value = TRUE)
  d %>% select(all_of(keep), all_of(rc)) %>% pivot_longer(all_of(rc), names_to = "Run", values_to = "Acc")
}

out <- list()
for (kp in names(DIRS)) {
  a <- bind_rows(readRDS(file.path(DIRS[[kp]]["small"], "df_agg_all_configs.rds")),
                 readRDS(file.path(DIRS[[kp]]["mid"], "df_agg_all_configs.rds")))
  al <- to_long(a, c("Config", "k", "m", "SVM", "VT", "Regular"))
  fam <- function(x, name) x %>% group_by(Config, k, m, SVM, Run) %>%
    summarise(Acc = mean(Acc), n = n(), .groups = "drop") %>% mutate(Group = name)
  small <- bind_rows(fam(al %>% filter(VT), "Symmetric"),
                     fam(al %>% filter(!VT, Regular), "Regular non-symmetric"),
                     fam(al %>% filter(!VT), "Non-symmetric"),
                     fam(al %>% filter(!VT, !Regular), "Non-regular non-symmetric"))

  b <- readRDS(file.path(DIRS[[kp]]["big"], "df_agg_all_configs.rds"))
  bt <- to_long(b, c("Config", "k", "m", "SVM", "Group", "Type_Name", "Labeled_in_type")) %>%
    group_by(Config, k, m, SVM, Group, Type_Name, Labeled_in_type, Run) %>% summarise(Acc = mean(Acc), n = n(), .groups = "drop")
  big <- bind_rows(
    bt %>% filter(Group == "VT") %>% group_by(Config, k, m, SVM, Run) %>%
      summarise(Acc = sum(Acc * n) / sum(n), n = sum(n), .groups = "drop") %>% mutate(Group = "Symmetric"),
    bt %>% filter(Group == "Regular_nonVT") %>% group_by(Config, k, m, SVM, Run) %>%
      summarise(Acc = weighted.mean(Acc, Labeled_in_type), n = sum(n), .groups = "drop") %>% mutate(Group = "Regular non-symmetric"),
    bt %>% filter(Group == "Random_nonVT") %>% group_by(Config, k, m, SVM, Run) %>%
      summarise(Acc = sum(Acc * n) / sum(n), n = sum(n), .groups = "drop") %>% mutate(Group = "Non-symmetric"))

  out[[kp]] <- bind_rows(small, big) %>% mutate(kappa = as.integer(kp))
}
g <- bind_rows(out) %>% select(Config, k, m, kappa, SVM, Run, Group, Acc, n)
stopifnot(!anyNA(g$Acc), all(table(g$Config, g$Group, g$kappa, g$SVM)[table(g$Config, g$Group, g$kappa, g$SVM) > 0] == 20))
write.csv(g, "results/simulation/summary/run_level_group_means_k4_9.csv", row.names = FALSE)

M <- function(k) k * (k - 1) / 2
tests <- list()
for (kp in unique(g$kappa)) for (sv in unique(g$SVM)) for (cfg in unique(g$Config[g$m < M(g$k)])) {
  x <- g %>% filter(kappa == kp, SVM == sv, Config == cfg)
  k <- x$k[1]; m <- x$m[1]
  has_reg <- "Regular non-symmetric" %in% x$Group
  non <- if (has_reg && "Non-regular non-symmetric" %in% x$Group) "Non-regular non-symmetric" else "Non-symmetric"
  fams <- c("Symmetric", if (has_reg) "Regular non-symmetric", non)
  x <- x %>% filter(Group %in% fams) %>% mutate(Group = factor(Group, fams), Run = factor(Run))
  mod <- art(Acc ~ Group + (1 | Run), data = x)
  pc <- as.data.frame(art.con(mod, "Group", adjust = "holm"))
  w <- x %>% select(Run, Group, Acc) %>% pivot_wider(names_from = Group, values_from = Acc)
  pr <- lapply(as.character(pc$contrast), function(cc) gsub("[()]", "", trimws(strsplit(cc, " - ")[[1]])))
  kfull <- g %>% filter(kappa == kp, SVM == sv, k == !!k, m == M(k)) %>% pull(Acc) %>% mean()
  tests[[paste(kp, sv, cfg)]] <- data.frame(kappa = kp, SVM = sv, Config = cfg, k = k, m = m, pct_edges = round(100 * m / M(k)),
    contrast = pc$contrast, mean_first = sapply(pr, function(z) mean(w[[z[1]]])),
    mean_second = sapply(pr, function(z) mean(w[[z[2]]])), diff = sapply(pr, function(z) mean(w[[z[1]]] - w[[z[2]]])),
    runs_first_better = sapply(pr, function(z) sum(w[[z[1]]] > w[[z[2]]])), p_holm = pc$p.value,
    complete_graph = kfull, art_p = as.data.frame(anova(mod))$`Pr(>F)`)
}
tt <- do.call(rbind, tests); rownames(tt) <- NULL
write.csv(tt, "results/simulation/summary/art_tests_k4_9.csv", row.names = FALSE)
cat("Rows:", nrow(g), " configurations:", length(unique(g$Config)), "\n")
