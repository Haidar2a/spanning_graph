library(ggplot2)
library(dplyr)
library(patchwork)

SVM_USE <- "L2-SVM"; KAPPA <- 8

COL <- c("Symmetric" = "#2a78d6", "Regular non-symmetric" = "#1baf7a", "Non-symmetric" = "#eb6834")
# Hatching drawn as real vector lines (PDF fill patterns render unreliably).
hatchGrob <- function(x, y, w, h, type) grid::gTree(cl = "hatch", type = type,
  vp = grid::viewport(x = x, y = y, width = w, height = h, just = c("left", "bottom"), clip = "on"))
makeContent.hatch <- function(x) {
  W <- grid::convertWidth(grid::unit(1, "npc"), "pt", TRUE)
  H <- grid::convertHeight(grid::unit(1, "npc"), "pt", TRUE)
  gp <- grid::gpar(col = "#000000", lwd = 0.8)
  lines <- if (x$type == "diagonal") {
    o <- seq(-H, W, by = 4.5)
    grid::segmentsGrob(o, 0, o + H, H, default.units = "pt", gp = gp)
  } else {
    o <- seq(2.5, max(H, 2.5), by = 4)
    grid::segmentsGrob(0, o, W, o, default.units = "pt", gp = gp)
  }
  grid::setChildren(x, grid::gList(lines))
}
registerS3method("makeContent", "hatch", makeContent.hatch, envir = asNamespace("grid"))
PATTERN <- c("#1baf7a" = "diagonal", "#eb6834" = "horizontal")  # by fill colour
GeomHatchCol <- ggproto("GeomHatchCol", GeomCol,
  draw_panel = function(self, data, panel_params, coord, ...) {
    base <- ggproto_parent(GeomCol, self)$draw_panel(data, panel_params, coord, ...)
    d <- coord$transform(data[data$fill %in% names(PATTERN), ], panel_params)
    d$ymin <- pmax(d$ymin, 0); d$ymax <- pmin(d$ymax, 1)
    grid::gList(base, do.call(grid::gList, lapply(seq_len(nrow(d)), function(i)
      hatchGrob(d$xmin[i], d$ymin[i], d$xmax[i] - d$xmin[i], d$ymax[i] - d$ymin[i], PATTERN[[d$fill[i]]])))) |>
      (\(g) grid::gTree(children = g))()
  },
  draw_key = function(data, params, size) {
    key <- draw_key_polygon(data, params, size)
    if (!data$fill %in% names(PATTERN)) return(key)
    grid::grobTree(key, hatchGrob(0.05, 0.05, 0.9, 0.9, PATTERN[[data$fill]]))
  })
OFFSET <- c("Symmetric" = -0.25, "Regular non-symmetric" = 0, "Non-symmetric" = 0.25)
bars <- function() list(
  ggproto(NULL, geom_col(width = 0.22, colour = NA), geom = GeomHatchCol),
  scale_fill_manual(values = COL, drop = FALSE))
INK <- "#000000"; GRID <- "#e6e5e1"
# Font sizes before reduction to one paper column.
AXIS_TICK_PT <- 18; AXIS_TITLE_PT <- 19; PANEL_TITLE_PT <- 18; LEGEND_PT <- 19
theme_pub <- function(base = 11) theme_minimal(base_size = base) %+replace% theme(
  text = element_text(colour = INK, family = "Helvetica", face = "plain"),
  axis.text = element_text(colour = INK, size = AXIS_TICK_PT),
  axis.title = element_text(colour = INK, size = AXIS_TITLE_PT),
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = GRID, linewidth = 0.4),
  axis.line.x = element_line(colour = INK, linewidth = 0.45), axis.ticks.x = element_line(colour = INK, linewidth = 0.45),
  legend.title = element_blank(), panel.spacing = unit(1.4, "lines"),
  plot.title = element_text(face = "plain", colour = INK, size = PANEL_TITLE_PT, hjust = 0, margin = margin(b = 6)),
  plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(10, 12, 8, 10))

M <- function(k) k * (k - 1) / 2
g <- bind_rows(read.csv("results/simulation/summary/run_level_group_means_k4_9.csv"),
               read.csv("results/simulation/summary/run_level_group_means_k10.csv")) %>%
  filter(k %in% 6:10, SVM == SVM_USE, kappa == KAPPA, Group %in% names(COL))
s <- g %>% filter(m < M(k)) %>% group_by(k, m, Group) %>% summarise(mean = mean(Acc), .groups = "drop") %>%
  mutate(deg = 2 * m / k,
         x = deg + c("Symmetric" = 0, "Regular non-symmetric" = 0.06, "Non-symmetric" = -0.06)[Group],
         Group = factor(Group, names(COL)))
kc <- g %>% filter(m == M(k)) %>% group_by(k) %>% summarise(mean = mean(Acc), .groups = "drop")

one <- function(kk) {
  sk <- s %>% filter(k == kk); ck <- kc %>% filter(k == kk)
  tk <- sk %>% distinct(deg, m) %>% arrange(deg)
  xlim <- c(min(tk$deg) - 0.3, max(tk$deg) + 0.3)
  ggplot(sk, aes(deg + OFFSET[as.character(Group)], mean, fill = Group)) +
    geom_hline(yintercept = ck$mean, colour = INK, linetype = "22", linewidth = 0.6) +
    bars() +
    coord_cartesian(xlim = range(sk$deg) + c(-0.6, 0.6), expand = FALSE,
      ylim = range(c(sk$mean, ck$mean)) + c(-0.05, 0.12) * diff(range(c(sk$mean, ck$mean)))) +
    scale_y_continuous(expand = expansion(0), labels = function(v) sprintf("%.2f", v)) +
    scale_x_continuous(breaks = tk$deg, labels = sprintf("%g", tk$deg)) +
    labs(title = sprintf("k = %d", kk), x = "Average degree",
         y = if (kk %in% c(6, 8)) "Test accuracy" else NULL) +
        guides(fill = if (kk == 10) "legend" else "none") +
    theme_pub()
}
p <- (one(6) + one(7) + one(9) + one(8) + one(10)) +
  plot_layout(design = "AABBCC\nDDDEEE", guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = LEGEND_PT, colour = INK),
        legend.key.width = unit(28, "pt"), legend.key.height = unit(21, "pt"),
        plot.background = element_rect(fill = "white", colour = NA))
ggsave("paper/fig3sim.pdf", p, width = 11, height = 7.2)
