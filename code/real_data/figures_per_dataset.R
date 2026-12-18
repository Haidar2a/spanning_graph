suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(ARTool); library(scales)
})
args <- commandArgs(TRUE)
DIR <- if (length(args)) args[1] else "results/real/catalan"
LABEL <- if (length(args) > 1) args[2] else basename(DIR)
OUT <- file.path(DIR, "figures"); dir.create(OUT, showWarnings = FALSE)
MARGIN <- 0.01

GRP_LAB <- c(VT = "Symmetric", Regular_nonVT = "Regular non-symmetric", Random_nonVT = "Non-symmetric")
COL <- c("Symmetric" = "#2a78d6", "Non-symmetric" = "#eb6834", "Regular non-symmetric" = "#1baf7a")
XORD <- c("Symmetric", "Regular non-symmetric", "Non-symmetric")
XLAB <- function(x) { x <- sub("^Regular non-symmetric$", "Regular\nnon-sym.", x); x <- sub("^Non-symmetric$", "Non-\nsymmetric", x)
  sub("^Comp\\. ", "Comp.\n", x) }
SHP <- c("Symmetric" = 16, "Non-symmetric" = 17, "Regular non-symmetric" = 15)
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e1"
theme_pub <- function(base = 11) theme_minimal(base_size = base) %+replace% theme(
  text = element_text(colour = INK), axis.text = element_text(colour = INK2),
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = GRID, linewidth = 0.4),
  axis.line.x = element_line(colour = INK2, linewidth = 0.4), axis.ticks.x = element_line(colour = INK2, linewidth = 0.4),
  strip.text = element_text(face = "bold", size = base, hjust = 0, margin = margin(b = 6)),
  plot.title = element_text(face = "bold", size = base + 2, hjust = 0, margin = margin(b = 4)),
  plot.subtitle = element_text(colour = INK2, hjust = 0, margin = margin(b = 10)),
  plot.caption = element_text(colour = INK2, size = base - 2, hjust = 0, margin = margin(t = 8)),
  legend.position = "top", legend.justification = "left", legend.title = element_blank(),
  panel.spacing = unit(1.2, "lines"), plot.background = element_rect(fill = "white", colour = NA),
  plot.margin = margin(12, 14, 10, 12))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white", device = ragg::agg_png)
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, bg = "white", device = grDevices::pdf)
}
fmt_p <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
cfg_lab <- function(cfg, M) ifelse(as.integer(sub(".*_", "", cfg)) == M,
  sprintf("(%s, %s)  |  complete", sub("_.*", "", cfg), sub(".*_", "", cfg)),
  sprintf("(%s, %s)  |  %d%% edges", sub("_.*", "", cfg), sub(".*_", "", cfg), round(100 * as.integer(sub(".*_", "", cfg)) / M)))

g <- read.csv(file.path(DIR, "stats", "run_level_group_means.csv"))
KK <- g$k[1]; M <- KK * (KK - 1) / 2; COMPLETE <- sprintf("%d_%d", KK, M); KNAME <- sprintf("K%d", KK)
g <- g %>% mutate(GroupL = GRP_LAB[Group])
cfgs <- g %>% distinct(Config, m) %>% arrange(m)
sub_cfgs <- cfgs %>% filter(Config != COMPLETE, Config %in% g$Config[g$Group == "VT"])
complete <- g %>% filter(Config == COMPLETE) %>% select(SVM, Run, Kc = Acc)
SUB <- sprintf("%s  |  20 train/test splits (300 / 500)  |  k = %d classes", LABEL, KK)

f1 <- g %>% filter(Config != COMPLETE) %>% group_by(m, GroupL, SVM) %>%
  summarise(mean = mean(Acc), se = sd(Acc) / sqrt(n()), n = n(), .groups = "drop") %>%
  mutate(lo = mean - qt(.975, n - 1) * se, hi = mean + qt(.975, n - 1) * se, pct = 100 * m / M)
kc <- complete %>% group_by(SVM) %>% summarise(mean = mean(Kc), .groups = "drop")
dodge <- c("Symmetric" = 0, "Regular non-symmetric" = 1.2, "Non-symmetric" = -1.2)
f1 <- f1 %>% mutate(x = pct + dodge[GroupL])
lab1 <- f1 %>% group_by(GroupL, SVM) %>% filter(m == min(m)) %>% ungroup()
p1 <- ggplot(f1, aes(x, mean, colour = GroupL, shape = GroupL)) +
  geom_hline(data = kc, aes(yintercept = mean), colour = INK2, linetype = "22", linewidth = 0.5) +
  geom_text(data = kc, aes(x = min(f1$x) - 3, y = mean, label = sprintf("complete graph %s", KNAME)), inherit.aes = FALSE,
            hjust = 0, vjust = -0.6, size = 3.2, colour = INK2) +
  geom_line(linewidth = 0.7) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.6) +
  geom_point(size = 2.8, stroke = 0) +
  facet_wrap(~SVM, nrow = 1) +
  scale_colour_manual(values = COL, breaks = names(COL)) + scale_shape_manual(values = SHP, breaks = names(COL)) +
  scale_x_continuous(breaks = round(100 * sub_cfgs$m / M), labels = function(x) paste0(x, "%"), limits = c(min(f1$x) - 4, max(f1$x) + 3)) +
  scale_y_continuous(labels = label_percent(accuracy = 0.1)) +
  labs(title = "Accuracy rises with edge density; symmetric graphs lead at every density",
       subtitle = SUB, x = "edges (% of complete graph)", y = "test accuracy (mean +/- 95% CI)",
       caption = "Symmetric = all labeled vertex-transitive graphs; regular non-symmetric = same degree but not vertex-transitive;\nnon-symmetric = 20,000 random connected graphs. Dashed line: complete graph (all pairwise classifiers).") +
  theme_pub()
save_fig(p1, "fig1_accuracy_vs_edges", 9.5, 4.8)

f2 <- g %>% filter(Config != COMPLETE) %>% inner_join(complete, by = c("SVM", "Run")) %>%
  mutate(loss = 100 * (Kc - Acc)) %>% group_by(m, GroupL, SVM) %>%
  summarise(mean = mean(loss), se = sd(loss) / sqrt(n()), n = n(), .groups = "drop") %>%
  mutate(lo = mean - qt(.95, n - 1) * se, hi = mean + qt(.95, n - 1) * se,
         equiv = hi < 100 * MARGIN & lo > -100 * MARGIN, pct = 100 * m / M, x = pct + dodge[GroupL])
p2 <- ggplot(f2, aes(x, mean, colour = GroupL, shape = GroupL)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -100 * MARGIN, ymax = 100 * MARGIN, fill = "#2a78d6", alpha = 0.07) +
  annotate("text", x = -Inf, y = -100 * MARGIN, label = "equivalence band: +/-1 pt of complete graph", hjust = -0.03, vjust = -0.6,
           size = 3.1, colour = INK2) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = 0.4) +
  geom_line(linewidth = 0.7) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.6) +
  geom_point(aes(fill = GroupL), size = 2.8, stroke = 0) +
  facet_wrap(~SVM, nrow = 1) +
  scale_colour_manual(values = COL, breaks = names(COL)) + scale_shape_manual(values = SHP, breaks = names(COL)) +
  guides(fill = "none") +
  scale_x_continuous(breaks = round(100 * sub_cfgs$m / M), labels = function(x) paste0(x, "%")) +
  labs(title = sprintf("Loss relative to the complete graph %s", KNAME), subtitle = SUB,
       x = "edges (% of complete graph)", y = sprintf("accuracy lost vs %s (points, 90%% CI)", KNAME),
       caption = "Shaded band: pre-set equivalence margin of +/-1 accuracy point; a CI fully inside the band = equivalent (TOST, alpha = 0.05).") +
  theme_pub()
save_fig(p2, "fig2_loss_vs_complete", 9.5, 4.8)

art_pairs <- function(x) {
  x <- x %>% mutate(Box = droplevels(factor(Box)), Run = factor(Run))
  lv <- levels(x$Box); x$Code <- factor(paste0("G", as.integer(x$Box)), levels = paste0("G", seq_along(lv)))
  pc <- tryCatch(as.data.frame(art.con(art(Acc ~ Code + (1 | Run), data = x), "Code", adjust = "holm")),
                 error = function(e) { message("ART failed: ", conditionMessage(e)); NULL })
  if (is.null(pc)) return(NULL)
  pr <- do.call(rbind, strsplit(as.character(pc$contrast), " - "))
  data.frame(a = lv[as.integer(sub("G", "", trimws(pr[, 1])))], b = lv[as.integer(sub("G", "", trimws(pr[, 2])))], p = pc$p.value)
}
brackets <- function(st, levels_, yr, step = 0.13) {
  st <- st %>% mutate(i = match(a, levels_), j = match(b, levels_), lo = pmin(i, j), hi = pmax(i, j)) %>%
    arrange(hi - lo, lo) %>% mutate(level = row_number(), y = yr[2] + diff(yr) * (0.06 + step * (level - 1)),
                                    label = fmt_p(p))
  st
}

draw_groups <- function(sv) {
  ps <- lapply(sub_cfgs$Config, function(cfg) {
    x <- g %>% filter(Config == cfg, SVM == sv) %>% mutate(Box = factor(GroupL, levels = intersect(XORD, GroupL)))
    lv <- levels(x$Box); st <- art_pairs(x); yr <- range(x$Acc) * 100
    pd <- x %>% mutate(xi = as.integer(Box), y = 100 * Acc)
    p <- ggplot(pd, aes(xi, y)) +
      geom_line(aes(group = Run), colour = "#c9c8c2", linewidth = 0.35) +
      geom_boxplot(aes(group = Box, colour = Box), fill = NA, width = 0.42, outlier.shape = NA, linewidth = 0.55) +
      geom_point(aes(colour = Box, shape = Box), size = 1.9, stroke = 0) +
      scale_colour_manual(values = COL, drop = TRUE) + scale_shape_manual(values = SHP, drop = TRUE) +
      scale_y_continuous(breaks = breaks_pretty(5), labels = label_number(accuracy = 0.5)) +
      scale_x_continuous(breaks = seq_along(lv), labels = XLAB(lv), expand = expansion(add = 0.5)) +
      labs(subtitle = cfg_lab(cfg, M), x = NULL, y = if (cfg == sub_cfgs$Config[1]) "test accuracy (%) per split" else NULL) +
      theme_pub(10) + theme(legend.position = "none", plot.subtitle = element_text(face = "bold", colour = INK),
                           axis.text.x = element_text(size = 8.5, lineheight = 0.9))
    if (!is.null(st) && nrow(st)) {
      b <- brackets(st, lv, yr)
      tk <- diff(yr) * 0.025
      p <- p + geom_segment(data = b, aes(x = lo, xend = hi, y = y, yend = y), inherit.aes = FALSE, colour = INK2, linewidth = 0.35) +
        geom_segment(data = b, aes(x = lo, xend = lo, y = y, yend = y - tk), inherit.aes = FALSE, colour = INK2, linewidth = 0.35) +
        geom_segment(data = b, aes(x = hi, xend = hi, y = y, yend = y - tk), inherit.aes = FALSE, colour = INK2, linewidth = 0.35) +
        geom_text(data = b, aes(x = (lo + hi) / 2, y = y, label = label), inherit.aes = FALSE, vjust = -0.45, size = 2.9,
                  colour = INK, fontface = ifelse(b$p < 0.05, "bold", "plain"))
    }
    p
  })
  wrap_plots(ps, ncol = min(4, length(ps))) + plot_annotation(
    title = sprintf("Per-split accuracy by graph group  |  %s", sv), subtitle = SUB,
    caption = "Each grey line joins the same train/test split across groups. Brackets: pairwise ART contrasts, run as block, Holm-adjusted.",
    theme = theme_pub())
}
for (sv in c("L1-SVM", "L2-SVM"))
  save_fig(draw_groups(sv), sprintf("fig3_three_groups_%s", sub("-SVM", "", sv)),
           3.1 * min(4, nrow(sub_cfgs)) + 0.6, 4.8 * ceiling(nrow(sub_cfgs) / 4) + 0.6)

NICE <- c(C9 = "C9", Circ_C9_12 = "C9(1,2)", Circ_C9_13 = "C9(1,3)", Rook_3x3 = "Rook 3x3", Comp_C9 = "Comp. C9",
          Comp_three_C3 = "Comp. 3C3", C8 = "C8", Cube_Q3 = "Cube Q3", Mobius_M8 = "Mobius M8", K4_4 = "K4,4",
          Comp_Cube_Q3 = "Comp. cube", Comp_Mobius_M8 = "Comp. Mobius", Comp_C8 = "Comp. C8", Comp_two_C4 = "Comp. 2C4",
          Comp_four_K2 = "Comp. 4K2", C10 = "C10", Petersen = "Petersen", Mobius_M10 = "Mobius M10",
          Prism_C5xK2 = "Prism C5xK2", K5_5 = "K5,5", Comp_Petersen = "Comp. Petersen", Comp_Prism = "Comp. prism",
          Comp_Mobius = "Comp. Mobius", Comp_two_C5 = "Comp. 2C5", Comp_C10 = "Comp. C10", Comp_five_K2 = "Comp. 5K2", K3_3 = "K3,3", Prism = "Prism", Octahedron = "Octahedron",
          C4 = "C4", C5 = "C5", C6 = "C6", C7 = "C7", K4 = "K4", K5 = "K5", K6 = "K6", K7 = "K7")
d <- readRDS(file.path(DIR, "df_agg_all_configs.rds"))
rc <- grep("^Acc_Run", names(d), value = TRUE)
types <- d %>% filter(Group == "VT") %>% select(Config, Type_Name, SVM, all_of(rc)) %>%
  pivot_longer(all_of(rc), names_to = "RunC", values_to = "Acc") %>%
  mutate(Run = RunC) %>% group_by(Config, Type_Name, SVM, Run) %>%
  summarise(Acc = mean(Acc), .groups = "drop")
multi <- types %>% distinct(Config, Type_Name) %>% count(Config) %>% filter(n >= 2, n <= 10) %>% pull(Config)
if (length(multi)) {
  draw_types <- function(sv) {
    ps <- lapply(intersect(sub_cfgs$Config, multi), function(cfg) {
      tv <- types %>% filter(Config == cfg, SVM == sv) %>%
        mutate(Box = ifelse(is.na(NICE[Type_Name]), sub("VT10_m[0-9]+_aut", "VT, |Aut|\n", Type_Name), NICE[Type_Name]), kind = "Symmetric")
      ot <- g %>% filter(Config == cfg, SVM == sv, Group != "VT") %>% mutate(Box = GroupL, kind = GroupL)
      x <- bind_rows(tv %>% select(Box, kind, Run, Acc), ot %>% select(Box, kind, Run, Acc))
      ordT <- tv %>% group_by(Box) %>% summarise(mm = mean(Acc)) %>% arrange(desc(mm)) %>% pull(Box)
      lv <- c(ordT, intersect(c("Regular non-symmetric", "Non-symmetric"), x$Box))
      x <- x %>% mutate(Box = factor(Box, levels = lv), xi = as.integer(Box), y = 100 * Acc)
      st <- art_pairs(x %>% select(Box, Run, Acc)); yr <- range(x$y)
      p <- ggplot(x, aes(xi, y)) + geom_line(aes(group = Run), colour = "#c9c8c2", linewidth = 0.3) +
        geom_boxplot(aes(group = Box, colour = kind), fill = NA, width = 0.42, outlier.shape = NA, linewidth = 0.55) +
        geom_point(aes(colour = kind, shape = kind), size = 1.7, stroke = 0) +
        scale_colour_manual(values = COL) + scale_shape_manual(values = SHP) +
        scale_x_continuous(breaks = seq_along(lv), labels = XLAB(lv), expand = expansion(add = 0.5)) +
        labs(subtitle = cfg_lab(cfg, M), x = NULL, y = "test accuracy (%) per split") +
        theme_pub(10) + theme(legend.position = "none", plot.subtitle = element_text(face = "bold", colour = INK),
                           axis.text.x = element_text(size = 8.5, lineheight = 0.9))
      if (!is.null(st)) {
        b <- brackets(st %>% filter(p < 0.05), lv, yr, step = 0.09); tk <- diff(yr) * 0.02
        if (nrow(b)) p <- p +
          geom_segment(data = b, aes(x = lo, xend = hi, y = y, yend = y), inherit.aes = FALSE, colour = INK2, linewidth = 0.3) +
          geom_segment(data = b, aes(x = lo, xend = lo, y = y, yend = y - tk), inherit.aes = FALSE, colour = INK2, linewidth = 0.3) +
          geom_segment(data = b, aes(x = hi, xend = hi, y = y, yend = y - tk), inherit.aes = FALSE, colour = INK2, linewidth = 0.3) +
          geom_text(data = b, aes(x = (lo + hi) / 2, y = y, label = label), inherit.aes = FALSE, vjust = -0.4, size = 2.6, colour = INK)
      }
      p
    })
    wrap_plots(ps, ncol = min(3, length(ps))) + plot_annotation(
      title = sprintf("Each symmetric graph type separately  |  %s", sv), subtitle = SUB,
      caption = "Blue boxes: individual vertex-transitive types (all their labelings). Only significant ART contrasts (Holm, p < 0.05) are drawn.",
      theme = theme_pub())
  }
  nb <- max(sapply(intersect(sub_cfgs$Config, multi), function(cfg)
    n_distinct(types$Type_Name[types$Config == cfg]) + sum(g$Config == cfg & g$Group != "VT" & g$SVM == "L1-SVM" & g$Run == 1)))
  for (sv in c("L1-SVM", "L2-SVM"))
    save_fig(draw_types(sv), sprintf("fig4_symmetric_types_%s", sub("-SVM", "", sv)),
             1.3 * nb * min(3, length(intersect(sub_cfgs$Config, multi))) + 1.5,
             5.4 * ceiling(length(intersect(sub_cfgs$Config, multi)) / 3) + 0.6)
}

f5 <- g %>% select(Config, m, GroupL, SVM, Run, Acc) %>% pivot_wider(names_from = SVM, values_from = Acc) %>%
  mutate(diff = 100 * (`L2-SVM` - `L1-SVM`), GroupL = ifelse(Config == COMPLETE, KNAME, GroupL),
         GroupL = factor(GroupL, levels = c(XORD, KNAME)))
artp <- bind_rows(lapply(cfgs$Config, function(cfg) {
  z <- g %>% filter(Config == cfg) %>% mutate(SVM = factor(SVM), Group = factor(Group), Run = factor(Run)) %>% droplevels()
  f <- if (nlevels(z$Group) > 1) Acc ~ SVM * Group + (1 | Run) else Acc ~ SVM + (1 | Run)
  a <- as.data.frame(anova(art(f, data = z))); data.frame(Config = cfg, p = a$`Pr(>F)`[a$Term == "SVM"])
})) %>% mutate(p_holm = p.adjust(p, "holm"))
write.csv(artp, file.path(OUT, "ART_L1_vs_L2_by_config.csv"), row.names = FALSE)
f5s <- f5 %>% group_by(Config, m, GroupL) %>% summarise(mean = mean(diff), se = sd(diff) / sqrt(n()), n = n(), .groups = "drop") %>%
  mutate(lo = mean - qt(.975, n - 1) * se, hi = mean + qt(.975, n - 1) * se)
f5 <- f5 %>% mutate(cfg = factor(cfg_lab(Config, M), levels = cfg_lab(cfgs$Config, M)))
f5s <- f5s %>% mutate(cfg = factor(cfg_lab(Config, M), levels = cfg_lab(cfgs$Config, M)))
artp <- artp %>% mutate(cfg = factor(cfg_lab(Config, M), levels = cfg_lab(cfgs$Config, M)),
                        label = paste0("ART, Holm: ", fmt_p(p_holm)))
yl <- range(f5$diff); pos <- position_dodge(width = 0.6)
p5 <- ggplot(f5, aes(GroupL, diff, colour = GroupL, shape = GroupL)) +
  geom_hline(yintercept = 0, colour = INK2, linewidth = 0.4) +
  geom_jitter(width = 0.12, height = 0, size = 1.4, alpha = 0.45, stroke = 0) +
  geom_errorbar(data = f5s, aes(y = mean, ymin = lo, ymax = hi), width = 0, linewidth = 0.8) +
  geom_point(data = f5s, aes(y = mean), size = 3.2, stroke = 0) +
  geom_text(data = artp, aes(x = 0.6, y = yl[2] + 0.12 * diff(yl), label = sub("ART, Holm: ", "ART: ", label)), inherit.aes = FALSE,
            hjust = 0, size = 3, colour = INK, fontface = ifelse(artp$p_holm < 0.05, "bold", "plain")) +
  facet_grid(~cfg, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = c(COL, setNames(INK2, KNAME)), breaks = names(COL)) +
  scale_shape_manual(values = c(SHP, setNames(18, KNAME)), breaks = names(COL)) +
  scale_x_discrete(labels = XLAB) +
  labs(title = "L2-SVM minus L1-SVM, paired by split", subtitle = SUB, x = NULL,
       y = "accuracy difference L2 - L1 (points)",
       caption = "Small dots: 20 splits; large dot: mean +/- 95% CI; above zero = L2 better. ART: Acc ~ SVM x Group + (1 | Run), SVM effect, Holm over configs.") +
  theme_pub() + theme(axis.text.x = element_text(size = 8.5, lineheight = 0.9), strip.text = element_text(size = 10, face = "bold", hjust = 0))
ncfg5 <- nlevels(droplevels(f5$cfg))
if (ncfg5 <= 8) {
  save_fig(p5, "fig5_L2_minus_L1", 1.25 * nrow(distinct(f5, Config, GroupL)) + 2.5, 5)
} else {
  p5 <- p5 + facet_wrap(~cfg, ncol = 6, scales = "free_x")
  save_fig(p5, "fig5_L2_minus_L1", 18, 3.2 * ceiling(ncfg5 / 6) + 1.5)
}
cat("figures written to", normalizePath(OUT), "\n")
