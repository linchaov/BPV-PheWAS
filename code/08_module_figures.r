# ============================================================================
# METADATA
# ============================================================================
#
# Author: Chaoyang Lin, MD
# Contact: chaoyanglint@163.com
# Environment: Windows; R 4.6.1
#
# Goal:
#   Generate Figures 4–7 and Supplementary Figures S4–S8.
# ============================================================================


# ============================================================================
# SETUP
# ============================================================================

library(igraph)
library(xml2)
library(survival)
library(tidyverse)
library(grid)
library(patchwork)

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

# Map the seven modules to their panels in the main text and supplement.
comorbidity_files <- c("figs6a", "fig4a", "fig5a", "fig6a", "fig7a", "fig7c", "figs8a")
trajectory_files <- c("figs7", "fig4b", "fig5b", "fig6b", "fig7b", "fig7d", "figs8b")
risk_files <- c("figs6b", "fig4c", "fig5c", "fig6c", "figs4", "figs5", "figs8c")

risk_plots <- tribble(
  ~module, ~phecode, ~title,
  1, "427", "Cardiac dysrhythmias",
  1, "433", "Cerebrovascular disease",
  1, "292", "Neurological disorders",
  1, "290", "Delirium, dementia & cognitive disorders",
  2, "411", "Ischemic heart disease",
  2, "411.2", "Myocardial infarction",
  2, "428", "Heart failure",
  2, "426.9", "Cardiac pacemaker/device in situ",
  3, "327.3", "Sleep apnea",
  3, "496", "Chronic airway obstruction",
  3, "480", "Pneumonia",
  3, "509", "Respiratory failure",
  4, "401.2", "Hypertensive heart and/or renal disease",
  4, "585.3", "Chronic kidney disease",
  4, "274.1", "Gout",
  4, "276.6", "Fluid overload",
  5, "443", "Peripheral vascular disease",
  5, "681", "Superficial cellulitis and abscess",
  5, "707", "Chronic ulcer of skin",
  5, "854", "Cardiac/vascular device complications",
  6, "433.2", "Occlusion of cerebral arteries",
  6, "459", "Other circulatory system disorders",
  6, "342", "Hemiplegia",
  6, "433.8", "Late effects of cerebrovascular disease",
  7, "585.1", "Acute renal failure",
  7, "276.1", "Electrolyte imbalance",
  7, "276.5", "Hypovolemia",
  7, "038", "Septicemia"
)

panel <- tolower(commandArgs(trailingOnly = TRUE))
choices <- c(comorbidity_files, trajectory_files, risk_files)
if (length(panel) != 1L || !panel %in% choices) stop("Choose one panel from ", paste(choices, collapse = ", "))
output <- file.path(dest, paste0(panel, ".pdf"))

if (!panel %in% risk_files) {
  layouts <- readRDS("./network_layouts.rds")
  members <- read.csv(network_table("module_membership.csv"), colClasses = c(phecode = "character"))
  members$system[members$system == "others"] <- "Other"
}

# Align node coordinates by Phecode.
layout_index <- function(ids, saved) {
  if (anyDuplicated(ids) || anyDuplicated(saved$ids) || !setequal(ids, saved$ids))
    stop("The nodes in ", panel, " differ from the published layout.")
  match(ids, saved$ids)
}

# ============================================================================
# WITHIN-MODULE COMORBIDITY NETWORKS
# ============================================================================

# Render within-module undirected comorbidity network for one module.
run_comorbidity <- function(m) {
  # Load saved 2D coordinates for each disease.
  bpv_module_positions <- function(x, module) {
    nodes <- filter(x$nodes, .data$module == .env$module)
    saved <- layouts$comorbidity[[module]]
    xy <- saved$xy[layout_index(nodes$phecode, saved), , drop = FALSE]
    mutate(nodes, x = xy[, 1], y = xy[, 2], central = strength == max(strength, na.rm = TRUE))
  }

  bpv_edge_coordinates <- function(edges, positions) {
    edges |>
      left_join(select(positions, from = phecode, x, y), by = "from") |>
      left_join(select(positions, to = phecode, xend = x, yend = y), by = "to")
  }

  # Assemble a single module comorbidity graph with OR-scaled edges and category-colored nodes.
  bpv_module_comorbidity_plot <- function(x, module) {
    nodes <- bpv_module_positions(x, module)
    centre <- filter(nodes, central) |> slice_head(n = 1)
    limits <- summarise(nodes, xmin = min(x), xmax = max(x), ymin = min(y), ymax = max(y))
    side <- which.min(c(
      centre$x - limits$xmin, limits$xmax - centre$x,
      centre$y - limits$ymin, limits$ymax - centre$y
    ))
    centre <- centre |>
      mutate(
        label_x = c(limits$xmin - 0.32, limits$xmax + 0.32, x, x)[side],
        label_y = c(y, y, limits$ymin - 0.25, limits$ymax + 0.25)[side]
      )
    edges <- x$comorbidity |>
      filter(from %in% nodes$phecode, to %in% nodes$phecode) |>
      bpv_edge_coordinates(nodes)
    cap <- x$or_limits[2]
    edges$edge_strength <- log1p(pmin(edges$or,cap))
    width_scale <- scale_linewidth_continuous(name="Comorbidity OR",range=c(.242,1.8634),
      limits=log1p(x$or_limits),breaks=log1p(c(2,5,cap)),labels=c("2","5",paste0("≥",format(cap,trim=TRUE))))
    fills <- setNames(rgb(t(round(0.25 * col2rgb(x$colors) + 0.75 * 255)), maxColorValue = 255), names(x$colors))
    node_layers <- list(
      geom_point(data = nodes, aes(x, y, fill = category, colour = category),
                 shape = 21, size = if (module == 1L) 13.8 else 17.85, stroke = 1.2),
      geom_text(data = nodes, aes(x, y, label = phecode), colour = "#202124",
                size = if (module == 1L) 3.48 else 4.37, fontface = "bold"),
      scale_colour_manual(values = x$colors, name = "Phecode category", labels = str_to_title)
    )

    # Keep the same plot extent across modules.
    centre_layers <- geom_blank(data = centre, aes(label_x, label_y))
    ggplot() +
      geom_segment(
        data = edges,
        aes(x, y, xend = xend, yend = yend, linewidth = edge_strength),
        colour = "#7B8490", alpha = if (module == 1L) 0.35 else 0.38, lineend = "round"
      ) +
      node_layers +
      centre_layers +
      scale_fill_manual(values = fills, name = "Phecode category", labels = str_to_title) +
      width_scale +
      coord_equal(clip = "off") +
      theme_void(base_size = 11) +
      theme(
        legend.position = "bottom",
        plot.margin = margin(15, 25, 15, 25)
      )
  }
  com <- read.csv(network_table("comorbidity.csv"), colClasses = c(phecode_d1 = "character", phecode_d2 = "character")) |>
   filter(tolower(comorbidity_p_significance)=="true",comorbidity_beta>0) |>
   transmute(from=phecode_d1,to=phecode_d2,or=exp(comorbidity_beta))
  nodes <- members |> filter(!is.na(module)) |> mutate(category=system)
  membership <- setNames(nodes$module,nodes$phecode)
  within <- com |> filter(membership[from] == membership[to])
  or_limits <- c(min(within$or),10)
  data_for_plot <- list(nodes=nodes,comorbidity=within,colors=phewas_palette,or_limits=or_limits)
  plot <- bpv_module_comorbidity_plot(data_for_plot, m)
  # Category keys fill each column top-to-bottom, with at most three per column.
  plot <- plot +
    guides(fill=guide_legend(order=1,nrow=3,byrow=FALSE,
                            override.aes=list(size=if (m==1L) 5 else 6)),
           colour=guide_legend(order=1,nrow=3,byrow=FALSE),
           linewidth=guide_legend(order=2,ncol=1,byrow=TRUE,
                                  theme=theme(legend.key.width=unit(12,"mm")),
                                  override.aes=list(colour="#7B8490",alpha=.48))) +
    theme(legend.title=element_text(size=if (m==1L) 11 else 13.2,face="bold",hjust=0),
          legend.text=element_text(size=if (m==1L) 10 else 12.1),
          legend.box="horizontal",legend.direction="vertical",legend.title.position="top",
          legend.box.just="top",legend.spacing.x=unit(4,"mm"),
          legend.spacing.y=unit(1.2,"mm"),
          legend.margin=margin(1,3,1,3),legend.key.spacing.y=unit(1.5,"mm"),
          legend.key.height=unit(if (m==1L) 6 else 7.2,"mm"))
  ggsave(output,plot,width=9.5,height=9.5,device=cairo_pdf,bg="white")
}


# ============================================================================
# DIRECTED TRAJECTORIES AND MATCHED ODDS RATIOS
# ============================================================================

# Render directed disease trajectory diagrams with matched OR edge labels for one module.
run_trajectories <- function(m) {
  # Linearly rescale numeric edge weights into a target line-width range.
  bpv_rescale <- function(x, to = c(1, 5)) {
    z <- range(x, finite = TRUE)
    if (diff(z) == 0) return(rep(mean(to), length(x)))
    to[1] + (x - z[1]) / diff(z) * diff(to)
  }

  # Map values onto a color gradient.
  bpv_color_scale <- function(x, limits, colors) {
    position <- pmax(0, pmin(1, (x - limits[1]) / diff(limits)))
    rgb(colorRamp(colors)(position), maxColorValue = 255)
  }

  # Assign left-to-right columns by topological order (collapsing cycles first).
  bpv_temporal_levels <- function(edges, nodes = unique(c(edges$from, edges$to))) {
    graph <- graph_from_data_frame(edges, directed = TRUE, vertices = tibble(name = nodes)) |>
      igraph::simplify()
    component <- components(graph, mode = "strong")$membership
    links <- tibble(
      from = component[ends(graph, E(graph))[, 1]],
      to = component[ends(graph, E(graph))[, 2]]
    ) |>
      filter(from != to) |>
      distinct()
    level <- setNames(rep(0L, max(component)), as.character(seq_len(max(component))))
    if (nrow(links)) {
      dag <- graph_from_data_frame(links, directed = TRUE, vertices = tibble(name = names(level)))
      for (node in as_ids(topo_sort(dag))) {
        next_nodes <- as_ids(neighbors(dag, node, mode = "out"))
        level[next_nodes] <- pmax(level[next_nodes], level[node] + 1L)
      }
    }
    tibble(phecode = names(component), level = unname(level[as.character(component)]))
  }

  # SVG path and bounding-box helpers for label placement.
  parse_svg_coords <- function(d_str) {
    nums <- as.numeric(regmatches(d_str, gregexpr("-?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)", d_str, perl = TRUE))[[1]])
    matrix(nums, ncol = 2, byrow = TRUE)
  }

  rect_point_dist <- function(px, py, r) {
    dx <- max(r[1] - px, 0, px - r[3])
    dy <- max(r[2] - py, 0, py - r[4])
    sqrt(dx * dx + dy * dy)
  }

  rects_intersect <- function(a, b, pad = 0) {
    !(a[3] + pad < b[1] || b[3] + pad < a[1] || a[4] + pad < b[2] || b[4] + pad < a[2])
  }

  # Apply saved node positions, route arrows, and place OR labels.
  annotate_svg <- function(svg_text, edge_or_map, module, curve_map = NULL) {
    doc <- read_xml(svg_text)
    svg_root <- xml_root(doc)
    group <- xml_find_first(doc, "./*[local-name()='g']")
    node_gs <- xml_find_all(group, "./*[local-name()='g' and @class='node']")
    edge_gs <- xml_find_all(group, "./*[local-name()='g' and @class='edge']")

    ids <- vapply(node_gs, function(g) xml_text(xml_find_first(g, "./*[local-name()='title']")), character(1))
    n_nodes <- length(ids)
    lows <- matrix(0, n_nodes, 2)
    highs <- matrix(0, n_nodes, 2)
    for (i in seq_len(n_nodes)) {
      pts <- parse_svg_coords(xml_attr(xml_find_first(node_gs[[i]], "./*[local-name()='path']"), "d"))
      lows[i, ] <- apply(pts, 2, min)
      highs[i, ] <- apply(pts, 2, max)
    }
    mid <- (lows + highs) / 2
    half <- (highs - lows) / 2
    x0 <- mid[, 1]
    y_orig <- mid[, 2]
    edge_titles <- vapply(edge_gs, function(g) xml_text(xml_find_first(g, "./*[local-name()='title']")), character(1))
    edge_parts <- strsplit(edge_titles, "->", fixed = TRUE)
    link_i <- match(vapply(edge_parts, `[[`, "", 1L), ids)
    link_j <- match(vapply(edge_parts, `[[`, "", 2L), ids)
    n_edges <- length(link_i)
    saved <- layouts$trajectory[[module]]
    idx <- layout_index(ids, saved)
    if (!setequal(edge_titles, saved$edges)) stop("Trajectory edges differ from the layout for ", panel)
    x <- saved$x[idx]
    y <- saved$y[idx]
    for (i in seq_len(n_nodes)) {
      xml_set_attr(node_gs[[i]], "transform", sprintf("translate(%.4f %.4f)", x[i] - x0[i], y[i] - y_orig[i]))
    }
    mid <- cbind(x, y)

    # Find where an arrow meets the rounded box border.
    boundary_pt <- function(i, d) {
      radius <- min(9, min(half[i, ]) / 2)
      lo <- 0
      hi <- sqrt(sum(half[i, ]^2)) + 2
      for (it in 1:22) {
        r <- (lo + hi) / 2
        q <- abs(d * r) - half[i, ] + radius
        if (sqrt(sum(pmax(q, 0)^2)) + min(max(q), 0) <= radius) lo <- r else hi <- r
      }
      mid[i, ] + d * (lo + 0.5)
    }

    # Helpers for curved arrows (point and direction along a Bezier curve).
    fmt_xy <- function(pt) sprintf("%.4f,%.4f", pt[1], pt[2])
    quad_pt <- function(p0, p1, p2, t) (1 - t)^2 * p0 + 2 * (1 - t) * t * p1 + t^2 * p2
    quad_tan <- function(p0, p1, p2, t) {
      v <- 2 * (1 - t) * (p1 - p0) + 2 * t * (p2 - p1)
      v / sqrt(sum(v^2))
    }
    seg_start <- matrix(0, n_edges, 2)
    seg_end <- matrix(0, n_edges, 2)
    edge_curves <- vector("list", n_edges)

    for (e_idx in seq_len(n_edges)) {
      i <- link_i[e_idx]; j <- link_j[e_idx]
      bow <- if (edge_titles[e_idx] %in% names(curve_map)) unname(curve_map[edge_titles[e_idx]]) else 0
      dir_v <- mid[j, ] - mid[i, ]
      dir_v <- dir_v / sqrt(sum(dir_v^2))
      if (abs(bow) > 1e-6) {
        nrm_bow <- c(-dir_v[2], dir_v[1])
        ctrl0 <- (mid[i, ] + mid[j, ]) / 2 + bow * nrm_bow
        d_st <- ctrl0 - mid[i, ]; d_st <- d_st / sqrt(sum(d_st^2))
        d_en <- mid[j, ] - ctrl0; d_en <- d_en / sqrt(sum(d_en^2))
        st <- boundary_pt(i, d_st)
        tip <- boundary_pt(j, -d_en)
        ctrl <- (st + tip) / 2 + bow * nrm_bow
        arr_dir <- quad_tan(st, ctrl, tip, 0.99)
        rear <- tip - 5.3 * arr_dir
        nrm <- 1.85 * c(-arr_dir[2], arr_dir[1])
        c1 <- st + (2 / 3) * (ctrl - st)
        c2 <- rear + (2 / 3) * (ctrl - rear)
        edge_curves[[e_idx]] <- list(p0 = st, p1 = ctrl, p2 = rear, curved = TRUE)
        xml_set_attr(xml_find_first(edge_gs[[e_idx]], "./*[local-name()='path']"), "d",
                     sprintf("M%sC%s %s %s", fmt_xy(st), fmt_xy(c1), fmt_xy(c2), fmt_xy(rear)))
      } else {
        st <- boundary_pt(i, dir_v)
        tip <- boundary_pt(j, -dir_v)
        rear <- tip - 5.3 * dir_v
        nrm <- 1.85 * c(-dir_v[2], dir_v[1])
        edge_curves[[e_idx]] <- list(p0 = st, p1 = (st + rear) / 2, p2 = rear, curved = FALSE)
        xml_set_attr(xml_find_first(edge_gs[[e_idx]], "./*[local-name()='path']"), "d",
                     sprintf("M%sC%s %s %s", fmt_xy(st), fmt_xy(st), fmt_xy(rear), fmt_xy(rear)))
      }
      seg_start[e_idx, ] <- st
      seg_end[e_idx, ] <- rear
      poly_pts <- paste(fmt_xy(rear + nrm), fmt_xy(tip), fmt_xy(rear - nrm), fmt_xy(rear + nrm))
      xml_set_attr(xml_find_first(edge_gs[[e_idx]], "./*[local-name()='polygon']"), "points", poly_pts)
    }

    # Remove background polygon and set padded viewBox
    bg_poly <- xml_find_first(group, "./*[local-name()='polygon']")
    if (!inherits(bg_poly, "xml_missing")) xml_remove(bg_poly)
    all_bb_pts <- rbind(mid - half, mid + half)
    for (cv in edge_curves) {
      if (!cv$curved) next
      for (tt in seq(0, 1, length.out = 11)) all_bb_pts <- rbind(all_bb_pts, quad_pt(cv$p0, cv$p1, cv$p2, tt))
    }
    low_bb <- apply(all_bb_pts, 2, min) - 18
    high_bb <- apply(all_bb_pts, 2, max) + 18
    wh <- high_bb - low_bb
    xml_set_attr(svg_root, "width", sprintf("%.4fpt", wh[1]))
    xml_set_attr(svg_root, "height", sprintf("%.4fpt", wh[2]))
    xml_set_attr(svg_root, "viewBox", sprintf("0 0 %.4f %.4f", wh[1], wh[2]))
    xml_set_attr(group, "transform", sprintf("translate(%.4f %.4f)", -low_bb[1], -low_bb[2]))

    # Place OR labels directly on SVG edges
    node_boxes <- lapply(seq_len(n_nodes), function(i) c(mid[i, 1] - half[i, 1], mid[i, 2] - half[i, 2],
                                                         mid[i, 1] + half[i, 1], mid[i, 2] + half[i, 2]))
    delta <- seg_end - seg_start
    seg_len2 <- rowSums(delta^2)
    curve_samples <- lapply(edge_curves, function(cv) {
      if (cv$curved) {
        t(vapply(seq(0.05, 0.95, length.out = 35), function(tt) quad_pt(cv$p0, cv$p1, cv$p2, tt), numeric(2)))
      }
    })
    t_grid <- seq(0.14, 0.86, length.out = 39)

    options_list <- list()
    for (e_idx in seq_len(n_edges)) {
      src <- edge_parts[[e_idx]][1]
      if (src == "HH") next
      or_val <- edge_or_map[[edge_titles[e_idx]]]
      label <- sprintf("%.2f", or_val)
      w_box <- nchar(label) * 4.6 + 3.2
      h_half <- 4.7
      cv <- edge_curves[[e_idx]]
      cands <- list()
      for (t_val in t_grid) {
        pt <- if (cv$curved) quad_pt(cv$p0, cv$p1, cv$p2, t_val) else seg_start[e_idx, ] + delta[e_idx, ] * t_val
        rc <- c(pt[1] - w_box / 2, pt[2] - h_half, pt[1] + w_box / 2, pt[2] + h_half)
        if (any(vapply(node_boxes, function(b) rects_intersect(rc, b, pad = 2), logical(1)))) next
        near_pen <- 0
        for (j in seq_len(n_edges)) {
          if (j == e_idx) next
          if (edge_curves[[j]]$curved) {
            pts_j <- curve_samples[[j]]
            dmin <- min(apply(pts_j, 1, function(p) rect_point_dist(p[1], p[2], rc)))
            if (dmin < 10) near_pen <- near_pen + (10 - dmin)
          } else {
            eb <- c(min(seg_start[j, 1], seg_end[j, 1]), min(seg_start[j, 2], seg_end[j, 2]),
                    max(seg_start[j, 1], seg_end[j, 1]), max(seg_start[j, 2], seg_end[j, 2]))
            if (rects_intersect(eb, rc, pad = 4.1)) {
              u_proj <- max(0, min(1, sum((pt - seg_start[j, ]) * delta[j, ]) / seg_len2[j]))
              closest <- seg_start[j, ] + u_proj * delta[j, ]
              near_pen <- near_pen + max(0, 10 - rect_point_dist(closest[1], closest[2], rc))
            }
          }
        }
        cands[[length(cands) + 1L]] <- list(score = near_pen * 5 + abs(t_val - 0.52) * 7,
                                            rect = rc, label = label, x = pt[1], y = pt[2])
      }
      if (!length(cands)) stop("No valid OR label position for edge ", edge_titles[e_idx])
      ord <- order(vapply(cands, `[[`, numeric(1), "score"))
      options_list[[as.character(e_idx)]] <- cands[ord]
    }

    # Place labels on the most constrained edges first to avoid overlap.
    keys_ord <- names(options_list)[order(
      vapply(options_list, function(cs) sum(vapply(cs, `[[`, numeric(1), "score") < 4), integer(1)),
      vapply(options_list, length, integer(1))
    )]
    placed <- list()
    for (k in keys_ord) {
      cands <- options_list[[k]]
      chosen <- NULL
      for (c_item in cands) {
        if (!any(vapply(placed, function(r) rects_intersect(c_item$rect, r, pad = 2), logical(1)))) {
          chosen <- c_item
          break
        }
      }
      if (is.null(chosen)) chosen <- cands[[1L]]
      placed[[length(placed) + 1L]] <- chosen$rect
      rc <- chosen$rect
      xml_add_child(group, "rect",
                    x = sprintf("%.3f", rc[1]), y = sprintf("%.3f", rc[2]),
                    width = sprintf("%.3f", rc[3] - rc[1]), height = sprintf("%.3f", rc[4] - rc[2]),
                    fill = "#FFFFFF", stroke = "none")
      xml_add_child(group, "text", chosen$label,
                    x = sprintf("%.3f", chosen$x), y = sprintf("%.3f", chosen$y + 2.6),
                    `text-anchor` = "middle", `font-family` = "Arial",
                    `font-size` = "8", fill = "#2E3D4F")
    }

    as.character(doc)
  }

  traj <- read.csv(network_table("trajectory.csv"), colClasses = c(phecode_d1 = "character", phecode_d2 = "character")) |>
    filter(trajectory_beta > 0, tolower(trajectory_p_significance) == "true")

  tint <- function(col) rgb(t(round(0.25 * col2rgb(col) + 0.75 * 255)), maxColorValue = 255)
  esc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s, fixed = TRUE), fixed = TRUE), fixed = TRUE)

  mod_nodes <- filter(members, module == m)
  mod_edges <- filter(traj, phecode_d1 %in% .env$mod_nodes$phecode, phecode_d2 %in% .env$mod_nodes$phecode)
  mod_nodes <- filter(mod_nodes, phecode %in% union(mod_edges$phecode_d1, mod_edges$phecode_d2))
  node_cols <- setNames(unname(phewas_palette[mod_nodes$system]), mod_nodes$phecode)
  wrap_w <- if (m == 2L) 30L else if (m == 3L) 22L else 18L
  node_defs <- vapply(seq_len(nrow(mod_nodes)), function(i) {
    code <- mod_nodes$phecode[i]
    label <- paste(esc(strwrap(mod_nodes$phenotype[i], width = wrap_w)), collapse = "<BR/>")
    sprintf('"%s" [color="%s",fillcolor="%s",label=<%s<BR/>%s>];', code, node_cols[code], tint(node_cols[code]), code, label)
  }, character(1))
  start <- setdiff(mod_edges$phecode_d1, mod_edges$phecode_d2)
  edge_color <- bpv_color_scale(log(mod_edges$OR), range(log(traj$OR)), c("#BCCFDF", "#245585"))
  width <- bpv_rescale(log1p(mod_edges$OR), c(0.8, 3.2))
  connections <- sprintf('"%s" -> "%s" [color="%s",penwidth=%.2f];', mod_edges$phecode_d1, mod_edges$phecode_d2, edge_color, width)
  levels <- bpv_temporal_levels(data.frame(from = mod_edges$phecode_d1, to = mod_edges$phecode_d2))
  ranks <- vapply(split(levels$phecode, levels$level), function(ids)
    paste0("{rank=same; ", paste(sprintf('"%s"', ids), collapse = "; "), ";}"), character(1))
  gap <- c(c(0.25, 0.18, 0.16, 0.42, 0.50, 0.55, 0.38)[m],
           c(1.04, 0.80, 0.58, 1.18, 0.99, 0.68, 0.82)[m])
  node_margin <- if (m == 2L) "0.06,0.025" else if (m == 3L) "0.05,0.025" else "0.05,0.035"
  hh_node <- 'HH [label="High BPV (HH)",color="#566371",fillcolor="#F0F1F3",fontsize=11,margin="0.055,0.039",penwidth=1.03];'
  dot <- paste(c(
    sprintf('digraph G {graph [rankdir=LR,outputorder=edgesfirst,splines=false,nodesep=%.2f,ranksep=%.2f,pad=0.16,bgcolor=white];', gap[1], gap[2]),
    sprintf('node [shape=box,style="rounded,filled",fontname="Arial",fontsize=10,fontcolor="#202124",width=0,height=0,margin="%s",penwidth=0.935]; edge [arrowsize=0.53];', node_margin),
    hh_node, node_defs,
    sprintf('HH -> "%s" [color="#7A8490",penwidth=0.9];', start), connections, ranks, '}'
  ), collapse = "\n")

  svg_raw <- DiagrammeRsvg::export_svg(DiagrammeR::grViz(dot))
  edge_or_map <- setNames(mod_edges$OR, paste(mod_edges$phecode_d1, mod_edges$phecode_d2, sep = "->"))
  m_curve_map <- if (m == 3L) c("306->480" = 34, "306->509" = 26, "496->480" = -26) else if (m == 1L) c("418->563" = 18, "292->290" = 54) else NULL
  svg_final <- annotate_svg(svg_raw, edge_or_map, m, m_curve_map)
  rsvg::rsvg_pdf(charToRaw(svg_final), output)
}


# ============================================================================
# FIFTEEN-YEAR CUMULATIVE RISK BY BPV GROUP
# ============================================================================

# Plot a 15-year Kaplan-Meier cumulative risk curve across BPV groups with log-rank P value.
make_km_panel <- function(phecode, title, cohort, followup) {
  group_levels <- c("LL", "LH", "HL", "HH")
  group_cols <- c(
    "HH" = "#C84648",
    "HL" = "#E09A52",
    "LH" = "#5B95C9",
    "LL" = "#5A626A"
  )
  t_max <- 15
  x_breaks <- c(0, 5, 10, 15)

  format_p <- function(p) {
    if (p < 0.001) "'Log-rank '*italic(P)*' < 0.001'" else sprintf("'Log-rank '*italic(P)*' = %.3f'", p)
  }

  k <- match(phecode, colnames(followup$eligible))
  rows <- which(followup$eligible[, k])
  df <- tibble(
    time  = followup$time_days[rows, k] / 365.25,
    event = as.integer(followup$event[rows, k]),
    group = factor(as.character(cohort$BPV_group[rows]), levels = group_levels)
  )
  # Restrict both displayed KM and log-rank comparison to 15 years.
  df$event <- as.integer(df$event == 1 & df$time <= t_max)
  df$time <- pmin(df$time, t_max)
  fit <- survfit(Surv(time, event) ~ group, data = df)
  sd_test <- survdiff(Surv(time, event) ~ group, data = df)
  p_val <- pchisq(sd_test$chisq, df = length(sd_test$n) - 1L, lower.tail = FALSE)
  p_label <- format_p(p_val)

  surv_sum <- summary(fit, censored = TRUE)
  curve_df <- tibble(
    time  = surv_sum$time,
    risk  = (1 - surv_sum$surv) * 100,
    group = factor(sub("^group=", "", as.character(surv_sum$strata)), levels = group_levels)
  )

  curve_df <- bind_rows(
    tibble(time = 0, risk = 0, group = factor(group_levels, levels = group_levels)),
    curve_df
  ) |> arrange(group, time)

  ymax_raw <- max(curve_df$risk, na.rm = TRUE)
  step_y <- if (ymax_raw <= 3.5) 1 else if (ymax_raw <= 8) 2 else if (ymax_raw <= 14) 3 else 5
  ymax <- ceiling(ymax_raw / step_y) * step_y
  if (ymax - ymax_raw < step_y * 0.15) ymax <- ymax + step_y
  y_breaks <- seq(0, ymax, by = step_y)

  ggplot(curve_df, aes(x = time, y = risk, colour = group)) +
    geom_step(linewidth = 1.15, direction = "hv") +
    annotate("text", x = 0.4, y = ymax * 0.56, label = p_label, parse = TRUE,
             hjust = 0, vjust = 1, family = "Arial", fontface = "plain", size = 4.56, colour = "black") +
    scale_colour_manual(values = group_cols, breaks = group_levels, name = NULL) +
    scale_x_continuous(breaks = x_breaks, expand = expansion(mult = c(0.02, 0.04))) +
    scale_y_continuous(breaks = y_breaks,
                       labels = function(z) paste0(z, "%"),
                       expand = expansion(mult = c(0.02, 0.04))) +
    coord_cartesian(xlim = c(0, t_max), ylim = c(0, ymax), clip = "off") +
    labs(title = title, x = "Years", y = "Cumulative risk (%)") +
    theme_classic(base_size = 14.4, base_family = "Arial") +
    theme(
      plot.title = element_text(size = 16.2, face = "plain", hjust = 0.5, colour = "black", margin = margin(b = 8)),
      axis.line = element_line(colour = "black", linewidth = 0.65),
      axis.ticks = element_line(colour = "black", linewidth = 0.65),
      axis.ticks.length = unit(4, "pt"),
      axis.text = element_text(size = 13.8, colour = "black"),
      axis.title.x = element_text(size = 14.4, colour = "black", margin = margin(t = 5)),
      axis.title.y = element_text(size = 14.4, colour = "black", margin = margin(r = 6)),
      legend.position = "inside",
      legend.position.inside = c(0.04, 0.97),
      legend.justification = c(0, 1),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.key = element_rect(fill = "transparent", colour = NA),
      legend.key.width = unit(18, "pt"),
      legend.key.height = unit(14, "pt"),
      legend.text = element_text(size = 13.2, face = "plain", colour = "black"),
      plot.margin = margin(8, 24, 10, 10)
    )
}

if (panel %in% comorbidity_files) {
  run_comorbidity(match(panel, comorbidity_files))
} else if (panel %in% trajectory_files) {
  run_trajectories(match(panel, trajectory_files))
} else {
  cohort <- readRDS("./work/analysis_cohort.rds")
  followup <- readRDS("./work/disease_followup.rds")
  stopifnot(identical(cohort$ID, followup$ID))

  m <- match(panel, risk_files)
  diseases <- filter(risk_plots, module == m)
  plots <- Map(function(code, title) make_km_panel(code, title, cohort, followup),
               diseases$phecode, diseases$title)

  # Stack S6b vertically and arrange S8c in a single row.
  cols <- switch(panel, figs6b = 1L, figs8c = 4L, 2L)
  width <- switch(panel, figs6b = 4.861111, figs8c = 18.511944, 9.8)
  height <- switch(panel, figs6b = 13.111111, figs8c = 3.277778, 6.7)
  ggsave(output, wrap_plots(plots, ncol = cols),
         width = width, height = height, device = cairo_pdf, bg = "white")
}
