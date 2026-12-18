suppressPackageStartupMessages({ library(ARTool); library(dplyr); library(tidyr) })
IN_DIR  <- Sys.getenv("IN_DIR", "results/real/catalan")
SIM_DIR <- "results/simulation/kappa8/VT_vs_nonVT_8_9"
DATA_LABEL <- Sys.getenv("DATA_LABEL", "Catalan, 10 speakers")
NONSYM_WORD <- if (Sys.getenv("ALL_GRAPHS", "FALSE") == "TRUE") "all graphs" else "random sample"
OUT <- file.path(IN_DIR, "stats"); dir.create(OUT, showWarnings = FALSE)
d <- readRDS(file.path(IN_DIR, "df_agg_all_configs.rds"))
CFGS <- unique(d$Config[order(d$m)]); KK <- d$k[1]
COMPLETE <- sprintf("%d_%d", KK, KK * (KK - 1) / 2)
rc <- grep("^Acc_Run", names(d), value = TRUE)

cat("===== GRAPH SETS vs SIMULATION =====\n")
for (cfg in CFGS) {
  if (!file.exists(file.path(SIM_DIR, sprintf("df_agg_%s.rds", cfg)))) { cat(sprintf("  (%s) no simulation run to compare\n", sub("_", ",", cfg))); next }
  s <- readRDS(file.path(SIM_DIR, sprintf("df_agg_%s.rds", cfg))) %>% filter(SVM == "L2-SVM")
  r <- d %>% filter(Config == cfg, SVM == "L2-SVM")
  same <- sapply(c("VT", "Regular_nonVT", "Random_nonVT"), function(g)
    identical(s$Edges[s$Group == g], r$Edges[r$Group == g]))
  cat(sprintf("  (%s) identical edge lists: %s\n", sub("_", ",", cfg),
              paste(sprintf("%s=%s", names(same), same), collapse = "  ")))
}

type_run <- d %>% select(Config, k, m, Group, Type_Name, Labeled_in_type, SVM, all_of(rc)) %>%
  pivot_longer(all_of(rc), names_to = "Run", values_to = "Acc") %>%
  group_by(Config, k, m, Group, Type_Name, Labeled_in_type, SVM, Run) %>%
  summarise(Acc = mean(Acc), n = n(), .groups = "drop")
grp_run <- bind_rows(
  type_run %>% filter(Group == "VT") %>% group_by(Config, k, m, Group, SVM, Run) %>%
    summarise(Acc = sum(Acc * n) / sum(n), n = sum(n), .groups = "drop"),
  type_run %>% filter(Group == "Regular_nonVT") %>% group_by(Config, k, m, Group, SVM, Run) %>%
    summarise(Acc = sum(Acc * Labeled_in_type) / sum(Labeled_in_type), n = sum(n), .groups = "drop"),
  type_run %>% filter(Group == "Random_nonVT") %>% group_by(Config, k, m, Group, SVM, Run) %>%
    summarise(Acc = sum(Acc * n) / sum(n), n = sum(n), .groups = "drop"))
write.csv(grp_run, file.path(OUT, "run_level_group_means.csv"), row.names = FALSE)

overview <- grp_run %>% group_by(Config, k, m, Group, SVM) %>%
  summarise(N_graphs = first(n), Mean = mean(Acc), SD = sd(Acc), Median = median(Acc),
            Min = min(Acc), Max = max(Acc), .groups = "drop") %>%
  mutate(Config = factor(Config, CFGS)) %>% arrange(SVM, Config, Group)
write.csv(overview, file.path(OUT, "overview_group_means.csv"), row.names = FALSE)

LAB3 <- c(VT = "Symmetric", Regular_nonVT = "RegNonSym", Random_nonVT = "NonSym")
run_art <- function(x, fac) {
  x$Box <- droplevels(x[[fac]]); x$Run <- factor(x$Run)
  if (nlevels(x$Box) < 2) return(NULL)
  w <- x %>% select(Run, Box, Acc) %>% pivot_wider(names_from = Box, values_from = Acc)
  fit <- tryCatch({
    m <- art(Acc ~ Box + (1 | Run), data = x)
    list(a = as.data.frame(anova(m)), pc = as.data.frame(art.con(m, "Box", adjust = "holm")))
  }, error = function(e) NULL)
  if (is.null(fit)) {
    prs <- combn(levels(x$Box), 2)
    return(data.frame(ART_F = NA, ART_p = NA, contrast = paste(prs[1, ], "-", prs[2, ]),
                      Mean_diff = apply(prs, 2, function(g) mean(w[[g[1]]] - w[[g[2]]])),
                      Runs_first_better = apply(prs, 2, function(g) sum(w[[g[1]]] > w[[g[2]]])),
                      Ties = apply(prs, 2, function(g) sum(w[[g[1]]] == w[[g[2]]])), p_holm = NA,
                      note = "ART not computable (no variation)"))
  }
  pr <- lapply(as.character(fit$pc$contrast), function(cc) trimws(strsplit(cc, " - ")[[1]]))
  data.frame(ART_F = fit$a$F, ART_p = fit$a$`Pr(>F)`, contrast = fit$pc$contrast,
             Mean_diff = sapply(pr, function(g) mean(w[[g[1]]] - w[[g[2]]])),
             Runs_first_better = sapply(pr, function(g) sum(w[[g[1]]] > w[[g[2]]])),
             Ties = sapply(pr, function(g) sum(w[[g[1]]] == w[[g[2]]])),
             p_holm = fit$pc$p.value, note = "")
}
fmt_p <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
draw_box <- function(x, grp, lab, col, pc, main, file) {
  pr <- lapply(as.character(pc$contrast), function(cc) trimws(strsplit(cc, " - ")[[1]]))
  npair <- nrow(pc); yr <- range(x$Acc); h <- max(diff(yr), 1e-3); step <- 0.14
  png(file, width = 380 + 300 * length(grp), height = 900 + 45 * npair, res = 160)
  par(mar = c(6.5, 6.2, 4, 1))
  boxplot(Acc ~ Box, data = x, names = rep("", length(grp)), col = adjustcolor(col, 0.35), border = col,
          outline = FALSE, lwd = 1.5, las = 1, ylim = c(yr[1] - 0.05 * h, yr[2] + h * (0.1 + step * npair + 0.05)),
          ylab = "", xlab = "", main = main)
  title(ylab = "accuracy (mean over graphs, per run)", line = 4.8)
  axis(1, at = seq_along(grp), labels = lab, tick = FALSE, padj = 0.6, cex.axis = 0.78)
  grid(nx = NA, ny = NULL, col = "grey88", lty = 1)
  set.seed(1); for (i in seq_along(grp)) { y <- x$Acc[x$Box == grp[i]]
    points(jitter(rep(i, length(y)), amount = 0.12), y, pch = 19, cex = 0.65, col = adjustcolor(col[i], 0.9)) }
  span <- sapply(pr, function(g) abs(diff(match(g, grp)))); ord <- order(span, sapply(pr, function(g) min(match(g, grp))))
  for (b in seq_along(ord)) {
    g <- pr[[ord[b]]]; i <- sort(match(g, grp)); yb <- yr[2] + h * (0.08 + step * (b - 1))
    segments(i[1], yb, i[2], yb); segments(i, yb, i, yb - h * 0.025)
    text(mean(i), yb + h * 0.045, fmt_p(pc$p_holm[ord[b]]), cex = 0.75, font = 2)
  }
  mtext("dots = 20 train/test splits; ART, run as block, Holm-adjusted", side = 1, line = 5.3, cex = 0.65, col = "grey30")
  invisible(dev.off())
}

NICE <- c(C9 = "C9", Circ_C9_12 = "C9(1,2)", Circ_C9_13 = "C9(1,3)", Rook_3x3 = "Rook 3x3",
          Comp_C9 = "Comp. C9", Comp_three_C3 = "Comp. 3C3", K9 = "K9",
          C8 = "C8", Cube_Q3 = "Cube Q3", Mobius_M8 = "Mobius M8", K4_4 = "K4,4", Comp_Cube_Q3 = "Comp. cube",
          Comp_Mobius_M8 = "Comp. Mobius", Comp_C8 = "Comp. C8", Comp_two_C4 = "Comp. 2C4", Comp_four_K2 = "Comp. 4K2", K8 = "K8")
BLUES <- c("#08519c", "#3182bd", "#6baed6"); C_SYM <- "#1f77b4"; C_REG <- "#2ca02c"; C_NON <- "#d62728"
res3 <- list(); resT <- list()
for (sv in c("L1-SVM", "L2-SVM")) for (cfg in setdiff(CFGS, COMPLETE)) {
  tag <- sub("-SVM", "", sv)
  x <- grp_run %>% filter(Config == cfg, SVM == sv) %>%
    mutate(Box = factor(LAB3[Group], levels = LAB3[LAB3 %in% LAB3[Group]]))
  if (n_distinct(x$Box) < 2) next
  grp <- levels(x$Box); a <- run_art(x, "Box")
  res3[[paste(sv, cfg)]] <- data.frame(Config = cfg, SVM = sv, a)
  nn <- setNames(format(x$n[match(grp, x$Box)], big.mark = ","), grp)
  lab <- c(Symmetric = sprintf("Symmetric\n(all %s graphs)", nn["Symmetric"]),
           RegNonSym = sprintf("Regular\nnon-symmetric\n(%s graphs)", nn["RegNonSym"]),
           NonSym = sprintf("Non-symmetric\n%s\n(%s graphs)", NONSYM_WORD, nn["NonSym"]))[grp]
  draw_box(x, grp, lab, c(Symmetric = C_SYM, RegNonSym = C_REG, NonSym = C_NON)[grp], a,
           sprintf("(%s)  %s, %s", sub("_", ",", cfg), sv, DATA_LABEL),
           file.path(OUT, sprintf("box_three_groups_%s_%s.png", cfg, tag)))

  z <- type_run %>% filter(Config == cfg, SVM == sv)
  vt <- z %>% filter(Group == "VT") %>% transmute(Box = Type_Name, Run, Acc, n)
  vt_types <- vt %>% group_by(Box) %>% summarise(mm = mean(Acc), .groups = "drop") %>% arrange(desc(mm)) %>% pull(Box)
  xt <- bind_rows(vt, x %>% filter(Box != "Symmetric") %>% transmute(Box = as.character(Box), Run, Acc, n))
  grpT <- c(vt_types, intersect(c("RegNonSym", "NonSym"), xt$Box))
  if (length(vt_types) > 1 && length(vt_types) <= 10) {
    xt <- xt %>% mutate(Box = factor(Box, levels = grpT))
    aT <- run_art(xt, "Box"); resT[[paste(sv, cfg)]] <- data.frame(Config = cfg, SVM = sv, aT)
    nT <- xt %>% group_by(Box) %>% summarise(n = first(n), .groups = "drop")
    labT <- sapply(grpT, function(g) { k <- format(nT$n[nT$Box == g], big.mark = ",")
      if (g == "RegNonSym") sprintf("Regular\nnon-symmetric\n(%s graphs)", k)
      else if (g == "NonSym") sprintf("Non-symmetric\n%s\n(%s graphs)", NONSYM_WORD, k)
      else sprintf("Symmetric\n%s\n(%s graphs)", NICE[g], k) })
    colT <- c(setNames(BLUES[seq_along(vt_types)], vt_types), RegNonSym = C_REG, NonSym = C_NON)[grpT]
    draw_box(xt, grpT, labT, colT, aT, sprintf("(%s)  %s, %s", sub("_", ",", cfg), sv, DATA_LABEL),
             file.path(OUT, sprintf("box_all_types_%s_%s.png", cfg, tag)))
  }
}
art3 <- do.call(rbind, res3); rownames(art3) <- NULL
artT <- do.call(rbind, resT); rownames(artT) <- NULL
write.csv(art3, file.path(OUT, "ART_three_groups_pairwise.csv"), row.names = FALSE)
write.csv(artT, file.path(OUT, "ART_all_types_pairwise.csv"), row.names = FALSE)

ov <- overview %>% select(Config, m, Group, SVM, Mean) %>% pivot_wider(names_from = Group, values_from = Mean)
png(file.path(OUT, "accuracy_vs_edges.png"), width = 1500, height = 650, res = 140)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
for (sv in c("L1-SVM", "L2-SVM")) {
  o <- ov %>% filter(SVM == sv) %>% arrange(m)
  yl <- range(c(o$VT, o$Random_nonVT, o$Regular_nonVT), na.rm = TRUE); yl <- yl + c(-1, 1) * max(diff(yl), 1e-3) * 0.1
  plot(o$m, o$VT, type = "b", pch = 19, col = C_SYM, lwd = 2, ylim = yl, xaxt = "n",
       xlab = "edges m", ylab = "mean accuracy (20 splits)", main = sprintf("%s, %s", DATA_LABEL, sv))
  axis(1, at = o$m)
  ok <- !is.na(o$Random_nonVT); lines(o$m[ok], o$Random_nonVT[ok], type = "b", pch = 17, col = C_NON, lwd = 2)
  ok <- !is.na(o$Regular_nonVT); lines(o$m[ok], o$Regular_nonVT[ok], type = "b", pch = 15, col = C_REG, lwd = 2, lty = 2)
  legend("bottomright", c("symmetric", "regular non-symmetric", "non-symmetric"),
         col = c(C_SYM, C_REG, C_NON), pch = c(19, 15, 17), lty = c(1, 2, 1), lwd = 2, bty = "n")
}
invisible(dev.off())

options(width = 220)
cat("\n===== GROUP MEANS OVER 20 SPLITS =====\n"); print(as.data.frame(overview), digits = 5, row.names = FALSE)
cat("\n===== ART, THREE GROUPS (pairwise, Holm) =====\n"); print(art3, digits = 3, row.names = FALSE)
cat("\n===== ART, SYMMETRIC TYPES SEPARATE (pairwise, Holm) =====\n"); print(artT, digits = 3, row.names = FALSE)
