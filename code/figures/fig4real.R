library(ggplot2)
library(dplyr)
library(patchwork)

SVM_USE <- "L2-SVM"
DS <- c("Dry Bean" = "dry_bean", "Satimage" = "satimage",
        "Segment" = "segment", "MNIST" = "mnist", "Catalan" = "catalan", "Letter" = "letter")

COL <- c("Symmetric" = "#2a78d6", "Regular non-symmetric" = "#1baf7a", "Non-symmetric" = "#eb6834")
GRP <- c(VT = "Symmetric", Regular_nonVT = "Regular non-symmetric", Random_nonVT = "Non-symmetric")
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
dec <- function(v) sprintf("%.2f", v)
dec_for <- function(r) if (diff(range(r)) < 0.05) function(v) sprintf("%.3f", v) else dec

g <- bind_rows(lapply(names(DS), function(nm)
  read.csv(file.path("results/real", DS[[nm]], "stats", "run_level_group_means.csv")) %>% mutate(Dataset = nm))) %>%
  filter(SVM == SVM_USE)
s <- g %>% group_by(Dataset, k, m, Group) %>% summarise(mean = mean(Acc), .groups = "drop") %>%
  mutate(M = k * (k - 1) / 2, deg = 2 * m / k, Group = factor(GRP[Group], names(COL)),
         x = deg + c("Symmetric" = 0, "Regular non-symmetric" = 0, "Non-symmetric" = 0)[as.character(Group)])
panel <- function(n) {
  vt_m <- s %>% filter(Dataset == n, Group == "Symmetric") %>% pull(m)
  sk <- s %>% filter(Dataset == n, m < M, m %in% vt_m); kk <- sk$k[1]
  dense <- n_distinct(sk$deg) > 10
  ck <- s %>% filter(Dataset == n, m == M) %>% summarise(mean = mean(mean))
  br <- seq(ceiling(min(sk$deg)), floor(max(sk$deg)))
  ggplot(sk, aes(deg + OFFSET[as.character(Group)], mean, fill = Group)) +
    geom_hline(yintercept = ck$mean, colour = INK, linetype = "22", linewidth = 0.6) +
    bars() +
    coord_cartesian(xlim = range(sk$deg) + c(-0.6, 0.6), expand = FALSE,
      ylim = range(c(sk$mean, ck$mean)) + c(-0.05, 0.12) * diff(range(c(sk$mean, ck$mean)))) +
    scale_y_continuous(expand = expansion(0), labels = dec_for(c(sk$mean, ck$mean))) +
    scale_x_continuous(breaks = br) +
    labs(title = sprintf("%s (k = %d)", n, kk), x = "Average degree",
         y = if (n %in% c("Dry Bean", "MNIST", "Letter")) "Test accuracy" else NULL) +
    guides(fill = if (n == "MNIST") "legend" else "none") +
    theme_pub()
}
p4 <- panel("Dry Bean") + panel("Satimage") + panel("Segment") + panel("MNIST") + panel("Catalan") + panel("Letter") +
  plot_layout(design = "AABBCC\nDDDEEE\nFFFFFF", heights = c(1, 1, 1.6), guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = LEGEND_PT, colour = INK),
        legend.key.width = unit(28, "pt"), legend.key.height = unit(21, "pt"),
        plot.background = element_rect(fill = "white", colour = NA))
ggsave("paper/fig4real.pdf", p4, width = 11, height = 11.5)
