library(dplyr)
library(tidyr)
library(ARTool)

DIRS <- c("4" = "results/simulation/kappa4/VT_vs_nonVT_10", "8" = "results/simulation/kappa8/VT_vs_nonVT_10", "16" = "results/simulation/kappa16/VT_vs_nonVT_10")

out <- list()
for (kp in names(DIRS)) {
  b <- readRDS(file.path(DIRS[[kp]], "df_agg_all_configs.rds"))
  rc <- grep("^Acc_Run", names(b), value = TRUE)
  bt <- b %>% select(Config, k, m, SVM, Group, Type_Name, Labeled_in_type, all_of(rc)) %>%
    pivot_longer(all_of(rc), names_to = "Run", values_to = "Acc") %>%
    group_by(Config, k, m, SVM, Group, Type_Name, Labeled_in_type, Run) %>% summarise(Acc = mean(Acc), n = n(), .groups = "drop")
  out[[kp]] <- bind_rows(
    bt %>% filter(Group == "VT") %>% group_by(Config, k, m, SVM, Run) %>%
      summarise(Acc = sum(Acc * n) / sum(n), n = sum(n), .groups = "drop") %>% mutate(Group = "Symmetric"),
    bt %>% filter(Group == "Regular_nonVT") %>% group_by(Config, k, m, SVM, Run) %>%
      summarise(Acc = weighted.mean(Acc, Labeled_in_type), n = sum(n), .groups = "drop") %>% mutate(Group = "Regular non-symmetric"),
    bt %>% filter(Group == "Random_nonVT") %>% group_by(Config, k, m, SVM, Run) %>%
      summarise(Acc = sum(Acc * n) / sum(n), n = sum(n), .groups = "drop") %>% mutate(Group = "Non-symmetric")) %>%
    mutate(kappa = as.integer(kp))
}
g <- bind_rows(out) %>% select(Config, k, m, kappa, SVM, Run, Group, Acc, n)
stopifnot(!anyNA(g$Acc), all(table(g$Config, g$Group, g$kappa, g$SVM)[table(g$Config, g$Group, g$kappa, g$SVM) > 0] == 20))
write.csv(g, "results/simulation/summary/run_level_group_means_k10.csv", row.names = FALSE)

M <- function(k) k * (k - 1) / 2
tests <- list()
for (kp in unique(g$kappa)) for (sv in unique(g$SVM)) for (cfg in unique(g$Config[g$m < M(g$k)])) {
  x <- g %>% filter(kappa == kp, SVM == sv, Config == cfg); k <- x$k[1]; m <- x$m[1]
  fams <- intersect(c("Symmetric", "Regular non-symmetric", "Non-symmetric"), unique(x$Group))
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
write.csv(tt, "results/simulation/summary/art_tests_k10.csv", row.names = FALSE)
options(width = 200)
print(tt %>% filter(grepl("Symmetric - ", contrast)) %>%
        transmute(kappa, SVM, Config, contrast, diff_pp = round(100 * diff, 3), runs_first_better, p_holm = signif(p_holm, 3)), row.names = FALSE)
