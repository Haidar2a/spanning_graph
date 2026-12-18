suppressMessages(library(dplyr))
old <- read.csv("results/real/summary/real6_by_config.csv") %>% filter(Dataset != "Wine")
g <- read.csv("results/real/letter/stats/run_level_group_means.csv")
M <- 325
mm <- g %>% group_by(SVM, m, Group) %>% summarise(a = mean(Acc), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Group, values_from = a)
K <- mm %>% filter(m == M) %>% transmute(SVM, K = VT)
a <- read.csv("results/real/letter/stats/ART_three_groups_pairwise.csv")
pSN <- a %>% filter(contrast == "Symmetric - NonSym") %>% transmute(Config, SVM, p_SN = p_holm, wins = Runs_first_better)
pSR <- a %>% filter(contrast == "Symmetric - RegNonSym") %>% transmute(Config, SVM, d_SR = 100 * Mean_diff, p_SR = p_holm)
e <- read.csv("results/real/letter/stats/equivalence_vs_K9.csv") %>% filter(Group == "VT") %>% transmute(Config, SVM, eq_sym = Equivalent)
let <- mm %>% filter(m < M) %>% left_join(K, by = "SVM") %>%
  transmute(Dataset = "Letter", k = 26L, Config = paste0("26_", m), m, deg = 2 * m / 26, pct = round(100 * m / M),
            SVM, Sym = VT, Reg = Regular_nonVT, Non = Random_nonVT, K, gain = 100 * (VT - Random_nonVT)) %>%
  left_join(pSN, by = c("Config", "SVM")) %>% left_join(pSR, by = c("Config", "SVM")) %>%
  mutate(loss_sym = 100 * (K - Sym), loss_non = 100 * (K - Non)) %>% left_join(e, by = c("Config", "SVM"))
out <- bind_rows(old, let[, names(old)])
write.csv(out, "results/real/summary/real_v2_by_config.csv", row.names = FALSE)
print(table(out$Dataset, out$SVM))
