# ============================================================================
# METADATA
# ============================================================================
#
# Author: Chaoyang Lin, MD
# Contact: chaoyanglint@163.com
# Environment: Windows; R 4.6.1
#
# Goal:
#   Generate Figure 3 and Supplementary Figure S3.
# ============================================================================


# ============================================================================
# SETUP
# ============================================================================

library(tidyverse)
library(scales)
library(grid)

dest <- "./figures"
dir.create(dest, showWarnings = FALSE)
network_table <- function(file) file.path("./work/network", file)
phewas_palette <- c(
  "circulatory system" = "#B84E4B",
  "dermatologic" = "#00D700",
  "digestive" = "#0051FF",
  "endocrine/metabolic" = "#35CADF",
  "genitourinary" = "#D28EFF",
  "hematopoietic" = "#2D6D41",
  "infectious diseases" = "#E7A200",
  "injuries & poisonings" = "#9A0CAA",
  "mental disorders" = "#FF1CBA",
  "musculoskeletal" = "#8E6900",
  "neoplasms" = "#007D96",
  "neurological" = "#EB96A6",
  "Other" = "#719AFB",
  "respiratory" = "#69AE82",
  "sense organs" = "#71659E",
  "symptoms" = "#FF6100"
)
group_colors <- c(
  "LL" = "transparent",
  "HL" = "#7EC3B0",
  "LH" = "#F2B179",
  "HH" = "#C83E43"
)

panel <- tolower(commandArgs(trailingOnly = TRUE))
views <- list(
  fig3b = list(name = "Oblique overview", az = 40, el = 26),
  figs3a = list(name = "Front view", az = 90, el = 0),
  figs3b = list(name = "Side view", az = 0, el = 0),
  figs3c = list(name = "Top view", az = 90, el = 90)
)
choices <- c("fig3a", "fig3a_legend", "fig3b_legend", "fig3c", "fig3d", names(views))
if (length(panel) != 1L || !panel %in% choices) stop("Choose one panel from ", paste(choices, collapse = ", "))
output <- file.path(dest, paste0(panel, ".pdf"))


# ============================================================================
# FIGURE 3A. ADJUSTED HAZARD RATIOS BY BPV GROUP
# ============================================================================

if (panel == "fig3a") {
  group_hr <- read_csv("./work/bpv_group_hr.csv", col_types = cols(phecode = col_character())) |>
    mutate(
      category = coalesce(na_if(category, "NULL"), "Other"),
      group = factor(sub(" vs LL$", "", comparison), levels = c("LL", "HL", "LH", "HH"))
    )

  categories <- str_sort(unique(group_hr$category), locale = "en")
  y_limits <- c(min(0.76, min(group_hr$hr) / 1.02),
                max(2.15, max(group_hr$hr) * 1.02))
  cat_gap <- 5L
  group_axis <- group_hr |>
    distinct(phecode, category) |>
    mutate(cat_f = factor(category, levels = categories)) |>
    arrange(cat_f, as.numeric(phecode)) |>
    mutate(
      cat_idx = as.integer(cat_f),
      plot_x = row_number() + (cat_idx - 1L) * cat_gap
    )

  group_centres <- group_axis |>
    summarise(x = mean(plot_x), .by = c(category, cat_f)) |>
    arrange(cat_f)

  group_plot_df <- group_hr |>
    left_join(group_axis |> select(phecode, plot_x), by = "phecode", relationship = "many-to-one") |>
    arrange(group)

  group_hr_plot <- ggplot(group_plot_df, aes(x = plot_x, y = hr, colour = group)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "black", linewidth = 0.55) +
    geom_point(size = 2.6, alpha = 0.72, stroke = 0, na.rm = TRUE) +
    scale_colour_manual(values = group_colors, guide = "none") +
    scale_x_continuous(
      breaks = group_centres$x,
      labels = str_to_title(group_centres$category),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    scale_y_log10(
      breaks = c(0.8, 1, 1.25, 1.5, 2),
      labels = c("0.8", "1", "1.25", "1.5", "2"),
      limits = y_limits,
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = "Hazard ratio"
    ) +
    theme_classic(base_size = 13, base_family = "Arial") +
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.55),
      axis.ticks = element_line(colour = "black", linewidth = 0.55),
      axis.ticks.length = unit(4, "pt"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12, colour = "black", family = "Arial"),
      axis.text.y = element_text(size = 12, colour = "black", family = "Arial"),
      axis.title.y = element_text(size = 13.5, colour = "black", family = "Arial", margin = margin(r = 10)),
      plot.margin = margin(14, 14, 10, 12)
    )

  ggsave(
    output,
    group_hr_plot, width = 10.2, height = 5.4, device = cairo_pdf
  )
}

# Render the standalone BPV-group legend panel for Figure 3a.
draw_four_group_legend <- function(path) {
  cairo_pdf(path, width = 90 / 72, height = 108 / 72)
  on.exit(dev.off())
  grid.newpage()
  grid.text("BPV group", unit(10, "bigpts"), unit(94, "bigpts"),
    just = "left", gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 12, col = "black"))
  entries <- tibble(
    label = c("LL", "HL", "LH", "HH"),
    col = unname(group_colors[c("LL", "HL", "LH", "HH")]),
    y = c(74, 54, 34, 14)
  )
  for (i in seq_len(nrow(entries))) {
    if (entries$col[i] == "transparent") {
      grid.text("Ref", unit(18, "bigpts"), unit(entries$y[i], "bigpts"),
        just = "center", gp = gpar(fontfamily = "Arial", fontsize = 11, col = "black"))
    } else {
      grid.points(
        unit(18, "bigpts"), unit(entries$y[i], "bigpts"),
        pch = 16, size = unit(10.5, "bigpts"),
        gp = gpar(col = alpha(entries$col[i], 0.85), fill = alpha(entries$col[i], 0.85))
      )
    }
    grid.text(entries$label[i], unit(34, "bigpts"), unit(entries$y[i], "bigpts"),
      just = "left", gp = gpar(fontfamily = "Arial", fontsize = 11, col = "black"))
  }
}
if (panel == "fig3a_legend") draw_four_group_legend(output)


# ============================================================================
# FIGURE 3B AND FIGURE S3. ORTHOGRAPHIC VIEWS
# ============================================================================

# Project saved 3D network geometry into four orthographic views (Fig 3b, S3a–c) and a shared legend.
run_3d <- function() {

  # Approximate a shaded 3D sphere using concentric offset polygons.
  draw_sphere <- function(cx, cy, radius, base_color) {
    rgb_v <- as.numeric(col2rgb(base_color)) / 255
    ang <- seq(0, 2 * pi, length.out = 36L)
    ca <- cos(ang); sa <- sin(ang)
    ts <- seq(0, 1 - 1 / 25, length.out = 25L)
    for (t in ts) {
      ox <- cx + radius * t * (-0.31)
      oy <- cy + radius * t * (0.38)
      shade <- rgb_v * (0.69 + 0.31 * min(1, t / 0.42))
      shade <- shade + (1 - shade) * (0.40 * max(0, (t - 0.42) / 0.58)^1.5)
      col_hex <- rgb(shade[1], shade[2], shade[3])
      r_cur <- radius * (1 - t)
      polygon(ox + r_cur * ca, oy + r_cur * sa, col = col_hex, border = NA)
    }
  }

  # Draw one 3D view, splitting edges into 16 segments for depth sorting.
  render_view <- function(path, view, points, radii, colors, segments, anchor) {
    az <- view$az
    el <- view$el
    a <- az * pi / 180
    e <- el * pi / 180
    basis <- matrix(c(
      -sin(a),          cos(a),         0,
      -cos(a) * sin(e), -sin(a) * sin(e), cos(e),
       cos(e) * cos(a),  cos(e) * sin(a), sin(e)
    ), nrow = 3, byrow = TRUE)

    xy <- points %*% t(basis)
    n_seg <- dim(segments)[1]
    p1 <- segments[, 1, ] %*% t(basis)
    p2 <- segments[, 2, ] %*% t(basis)

    n_frag <- 16L
    fracs <- seq(0, 1, length.out = n_frag + 1L)
    frag_x0 <- numeric(n_seg * n_frag)
    frag_y0 <- numeric(n_seg * n_frag)
    frag_x1 <- numeric(n_seg * n_frag)
    frag_y1 <- numeric(n_seg * n_frag)
    frag_z  <- numeric(n_seg * n_frag)
    for (k in seq_len(n_frag)) {
      idx <- ((k - 1L) * n_seg + 1L):(k * n_seg)
      f0 <- fracs[k]; f1 <- fracs[k + 1L]
      frag_x0[idx] <- p1[, 1] + f0 * (p2[, 1] - p1[, 1])
      frag_y0[idx] <- p1[, 2] + f0 * (p2[, 2] - p1[, 2])
      frag_x1[idx] <- p1[, 1] + f1 * (p2[, 1] - p1[, 1])
      frag_y1[idx] <- p1[, 2] + f1 * (p2[, 2] - p1[, 2])
      frag_z[idx]  <- 0.5 * ((p1[, 3] + f0 * (p2[, 3] - p1[, 3])) + (p1[, 3] + f1 * (p2[, 3] - p1[, 3])))
    }

    ord_pts <- order(xy[, 3])
    z_sorted <- xy[ord_pts, 3]
    layer <- findInterval(frag_z, z_sorted)
    pos_anchor <- as.numeric(anchor %*% t(basis))

    all_x <- c(xy[, 1] - radii * sphere_scale, xy[, 1] + radii * sphere_scale, pos_anchor[1])
    all_y <- c(xy[, 2] - radii * sphere_scale, xy[, 2] + radii * sphere_scale, pos_anchor[2])
    rx <- range(all_x); ry <- range(all_y)
    # Fit the PDF page to each projection and reserve a narrow band for its title.
    units_to_inches <- min(9.2 / diff(rx), 6.3 / diff(ry))
    margins <- c(0.16, 0.16, 0.45, 0.16)
    cairo_pdf(path, width = diff(rx) * units_to_inches + sum(margins[c(2, 4)]),
                        height = diff(ry) * units_to_inches + sum(margins[c(1, 3)]),
                        family = "Arial", bg = "white")
    on.exit(dev.off(), add = TRUE)
    par(mai = margins, xaxs = "i", yaxs = "i", bg = "white")
    plot.new()
    plot.window(xlim = rx, ylim = ry, asp = 1)
    title(main = if (view$name == "Oblique overview") "3D disease network" else view$name, line = 0.55, cex.main = 1.35, col.main = "#202124")

    edge_col <- adjustcolor("#697584", alpha.f = 0.42)
    for (rk in seq_along(ord_pts)) {
      sel <- which(layer == (rk - 1L))
      if (length(sel)) segments(frag_x0[sel], frag_y0[sel], frag_x1[sel], frag_y1[sel], col = edge_col, lwd = 0.55)
      i <- ord_pts[rk]
      draw_sphere(xy[i, 1], xy[i, 2], radii[i] * sphere_scale, colors[i])
    }
    sel_top <- which(layer == length(ord_pts))
    if (length(sel_top)) segments(frag_x0[sel_top], frag_y0[sel_top], frag_x1[sel_top], frag_y1[sel_top], col = edge_col, lwd = 0.55)
    points(pos_anchor[1], pos_anchor[2], pch = 18, col = "#525A64", cex = 3.25, xpd = TRUE)
  }

  layout <- jsonlite::read_json(network_table("network_layout.json"), simplifyVector = TRUE)
  nodes <- layout$nodes
  points_mat <- do.call(rbind, nodes$centre)
  radii_vec <- nodes$radius
  sphere_scale <- 1.50
  systems <- ifelse(nodes$system == "others", "Other", nodes$system)
  colors_vec <- unname(phewas_palette[systems])
  systems_map <- setNames(nodes$label, systems)
  segments_arr <- array(0, dim = c(nrow(layout$segments), 2, 3))
  segments_arr[, 1, ] <- layout$segments[, 1:3]
  segments_arr[, 2, ] <- layout$segments[, 4:6]
  anchor_pt <- layout$anchor

  if (panel %in% names(views)) {
    render_view(output, views[[panel]], points_mat, radii_vec, colors_vec, segments_arr, anchor_pt)
    return(invisible(NULL))
  }

  # Separate legend PDF
  present_keys <- names(phewas_palette)[names(phewas_palette) %in% names(systems_map)]
  leg_labels <- c("High BPV (HH)", "Trajectory link", unname(systems_map[present_keys]))
  leg_cols <- c("#525A64", "#697584", unname(phewas_palette[present_keys]))
  leg_pch <- c(18, NA, rep(16, length(present_keys)))
  leg_lty <- c(NA, 1, rep(NA, length(present_keys)))
  cairo_pdf(output, width = 2.95, height = 5.04,
                      family = "Arial", bg = "white")
  par(mai = c(0.12, 0.12, 0.42, 0.12))
  plot.new()
  title(main = "Legend", line = 0.48, cex.main = 1.25, col.main = "#202124")
  legend("center", legend = leg_labels, col = leg_cols, pch = leg_pch, lty = leg_lty,
         pt.cex = c(2.65, rep(1.63, length(leg_labels) - 1L)),
         lwd = 1.4, bty = "n", cex = 0.95, y.intersp = 1.22)
  dev.off()
}
if (panel %in% c(names(views), "fig3b_legend")) run_3d()


# ============================================================================
# FIGURE 3C. WEIGHTED MODULARITY
# ============================================================================

# Plot weighted modularity Q across 100 Louvain seeds and highlight the selected partition.
run_modularity_by_seed <- function() {
  runs <- read.csv(network_table("louvain_100_seeds.csv"))
  runs$modules <- factor(runs$n_modules, levels = sort(unique(runs$n_modules)))
  labels <- sprintf("%s modules", levels(runs$modules))
  best <- runs[which.max(runs$Q), ]

  plot <- ggplot(runs, aes(seed, Q)) +
    geom_point(aes(colour = modules, shape = modules), size = 2.5, alpha = 0.85) +
    scale_colour_manual(values = rep(c("#999D9F", "#6586A1", "#AD715C", "#65816B", "#927CAF"), length.out = nlevels(runs$modules)), labels = labels) +
    scale_shape_manual(values = rep(c(16, 15, 17, 18, 8), length.out = nlevels(runs$modules)), labels = labels) +
    annotate("segment", x = best$seed, xend = best$seed, y = best$Q + 0.00045,
                      yend = best$Q + 0.00105, linewidth = 0.4, colour = "#374151") +
    annotate("text", x = best$seed, y = best$Q + 0.0018,
                      label = sprintf("Seed %d   Q = %.3f", best$seed, best$Q),
                      hjust = if (best$seed > 75) 1 else if (best$seed < 25) 0 else .5,
                      family = "Arial", size = 6.0, colour = "#202124") +
    scale_x_continuous(breaks = c(0, 20, 40, 60, 80, 99)) +
    scale_y_continuous(breaks = breaks_pretty(n = 5), limits = c(min(runs$Q) - .001, max(runs$Q) + .003),
                                expand = expansion(mult = 0), labels = label_number(accuracy = 0.001)) +
    labs(x = "Random seed", y = "Weighted modularity (Q)", colour = NULL, shape = NULL) +
    theme_classic(base_family = "Arial") +
    theme(
      axis.title = element_text(size = 19),
      axis.text = element_text(size = 16, colour = "black"),
      panel.grid.major.y = element_line(colour = "#E4E9EE", linewidth = 0.45),
      legend.direction = "vertical",
      legend.position = "right",
      legend.text = element_text(size = 16),
      legend.key.height = unit(23, "pt"),
      plot.margin = margin(12, 10, 8, 8)
    )
  ggsave(output, plot,
                  width = 8.1, height = 4.7, device = cairo_pdf)
}
if (panel == "fig3c") run_modularity_by_seed()


# ============================================================================
# FIGURE 3D. MODULE STABILITY
# ============================================================================

# Plot median Jaccard stability index per module across 100 Louvain runs.
run_module_stability <- function() {
  summary <- read.csv(network_table("module_jaccard.csv")) |>
    summarise(median = median(best_overlap_jaccard), .by = module)
  summary <- summary[order(summary$module), ]

  plot <- ggplot(summary, aes(module, median)) +
    geom_hline(yintercept = 0.75, linetype = "dashed", colour = "grey55", linewidth = 0.55) +
    geom_line(colour = "#245585", linewidth = 0.85) +
    geom_point(colour = "#245585", size = 3.5) +
    scale_x_continuous(breaks = summary$module) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = .2)) +
    labs(x = "Module", y = "Median Jaccard index") +
    theme_classic(base_family = "Arial", base_size = 12) +
    theme(
      axis.title = element_text(size = 21),
      axis.title.x = element_text(margin = margin(t = 5)),
      axis.title.y = element_text(margin = margin(r = 5)),
      axis.text = element_text(size = 21, colour = "black")
    )
  ggsave(output, plot,
                  width = 7.4, height = 4.7, device = cairo_pdf)
}
if (panel == "fig3d") run_module_stability()
