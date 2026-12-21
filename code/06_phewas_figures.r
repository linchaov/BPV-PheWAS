# ============================================================================
# METADATA
# ============================================================================
#
# Author: Chaoyang Lin, MD
# Contact: chaoyanglint@163.com
# Environment: Windows; R 4.6.1
#
# Goal:
#   Generate Figures 1–2 and Supplementary Figure S2.
# ============================================================================


# ============================================================================
# SETUP
# ============================================================================

library(ggforce)
library(tidyverse)
library(scales)
library(fst)
library(grid)

dest <- "./figures"
dir.create(dest, showWarnings = FALSE)
bp_colors <- c(SBPV = "#DFA66E", DBPV = "#82ACD0", Shared = "#B2A0C8")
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

panel <- tolower(commandArgs(trailingOnly = TRUE))
choices <- c("fig1a", "fig1b", "fig2a", "fig2b", "fig2c", "figs2")
if (length(panel) != 1L || !panel %in% choices) stop("Choose one panel from ", paste(choices, collapse = ", "))
output <- file.path(dest, paste0(panel, ".pdf"))

if (panel %in% c("fig1a", "fig1b", "fig2a", "fig2b", "fig2c")) {
  vim <- read_fst("./work/phewas_vim.fst") |>
    mutate(category = coalesce(na_if(category, "NULL"), "Other"))
  categories <- str_sort(unique(vim$category[vim$phecode != "401.1"]), locale = "en")
}


# ============================================================================
# FIGURE 1. PHENOME-WIDE ASSOCIATIONS
# ============================================================================

if (panel %in% c("fig1a", "fig1b")) {
  plot_setting <- list(base_size = 12, title_size = 19, axis_size = 13.5,
                       label_size = 14 / ggplot2::.pt)

  phewas_fdr_lines <- vim |>
    filter(p_fdr < .01) |>
    summarise(threshold = -log10(max(p)), .by = exposure)
  display_df <- vim |>
    filter(phecode != "401.1") # Omit 401.1 from Manhattan plot (redundant with 401)

  phewas_axis <- display_df |>
    distinct(phecode, category) |>
    arrange(factor(category, categories), as.numeric(phecode)) |>
    mutate(plot_x = row_number())

  display_df <- left_join(display_df, phewas_axis, by = c("phecode", "category"))
  phewas_centres <- phewas_axis |> summarise(x = mean(plot_x), .by = category)

  # Manual label positions (x = plot_x, y = -log10 P).
  manhattan_layouts <- list(
    SBPV_VIM = tribble(
      ~phecode, ~label,                                                      ~lx,  ~ly,  ~leader,
      "428",    "Congestive heart failure;\nnonhypertensive",                 92, 22.0,  FALSE,
      "411.8",  "Other chronic ischemic\nheart disease",                     145, 17.6,  TRUE,
      "458",    "Hypotension",                                                66, 13.8,  TRUE,
      "707",    "Chronic ulcer of skin",                                     182, 13.1,  FALSE,
      "563",    "Constipation",                                              218,  5.2,  FALSE,
      "276",    "Disorders of fluid,\nelectrolyte, and acid-base\nbalance",  284, 10.1,  FALSE,
      "585.1",  "Acute renal failure",                                       402, 21.8,  FALSE,
      "585.3",  "Chronic renal failure\n[CKD]",                              358, 17.0,  FALSE,
      "285",    "Other anemias",                                             415, 11.5,  FALSE,
      "041",    "Bacterial infection NOS",                                   436,  8.3,  TRUE,
      "854",    "Cardiovascular device\ncomplications",                      492, 14.3,  TRUE,
      "306",    "Other mental disorder",                                     545, 10.8,  FALSE,
      "743.1",  "Osteoporosis",                                              575,  7.5,  FALSE,
      "165.1",  "Cancer of\nbronchus; lung",                                 612,  5.0,  FALSE,
      "350.2",  "Abnormality of gait",                                       642,  8.5,  FALSE,
      "1019",   "Ill-defined morbidity or\nmortality",                       645, 14.3,  TRUE,
      "480",    "Pneumonia",                                                 762, 16.0,  FALSE,
      "507",    "Pleurisy; pleural\neffusion",                               786, 12.6,  FALSE,
      "386.9",  "Dizziness and\ngiddiness",                                  792,  7.6,  FALSE,
      "791",    "Gangrene",                                                  840,  9.8,  TRUE
    ),
    DBPV_VIM = tribble(
      ~phecode, ~label,                                                      ~lx,  ~ly,  ~leader,
      "401",    "Hypertension",                                               56, 22.0,  FALSE,
      "411.2",  "Myocardial infarction",                                      88, 18.7,  TRUE,
      "428",    "Congestive heart failure;\nnonhypertensive",                152, 15.3,  FALSE,
      "707",    "Chronic ulcer of skin",                                     162, 10.6,  FALSE,
      "563",    "Constipation",                                              225,  6.5,  FALSE,
      "276",    "Disorders of fluid,\nelectrolyte, and acid-base\nbalance",  294, 12.1,  FALSE,
      "585.1",  "Acute renal failure",                                       298, 15.9,  FALSE,
      "585.3",  "Chronic renal failure\n[CKD]",                              392, 20.8,  FALSE,
      "285",    "Other anemias",                                             405,  8.0,  FALSE,
      "041",    "Bacterial infection NOS",                                   422, 10.6,  FALSE,
      "854",    "Cardiovascular device\ncomplications",                      475, 15.1,  TRUE,
      "306",    "Other mental disorder",                                     562, 11.7,  FALSE,
      "743.1",  "Osteoporosis",                                              582,  5.2,  FALSE,
      "350.2",  "Abnormality of gait",                                       642,  7.2,  FALSE,
      "1019",   "Ill-defined morbidity or\nmortality",                       636, 14.2,  TRUE,
      "480",    "Pneumonia",                                                 762, 16.2,  FALSE,
      "386.9",  "Dizziness and\ngiddiness",                                  798,  6.3,  FALSE,
      "791",    "Gangrene",                                                  840,  9.0,  TRUE
    )
  )

  # Plot a PheWAS Manhattan panel for one BPV exposure.
  plot_phewas <- \(exposure) {
    dat <- filter(display_df, .data$exposure == .env$exposure) |>
      mutate(display_category = if_else(p >= .05, "Not nominally significant", category),
             display_alpha = if_else(p_fdr < .01, 1, .55))
    lay <- manhattan_layouts[[exposure]]
    labels <- inner_join(
      filter(dat, cross_supported),
      lay, by = "phecode"
    )

    # Shorten leader lines so they stop at the edge of each label box.
    leaders <- filter(labels, leader) |>
      rowwise() |>
      mutate(
        y_pt = -log10(p),
        dx = lx - plot_x,
        dy = ly - y_pt,
        lines = list(strsplit(label, "\n", fixed = TRUE)[[1]]),
        half_w = max(nchar(lines)) * 3.1 + 8,
        half_h = length(lines) * 0.62 + 0.35,
        # Distance ratio where the line exits the label box.
        tx = if (abs(dx) > 1e-6) half_w / abs(dx) else Inf,
        ty = if (abs(dy) > 1e-6) half_h / abs(dy) else Inf,
        t_box = min(tx, ty, 0.85),
        x_end = lx - dx * t_box,
        y_end = ly - dy * t_box,
        dist_n = sqrt((dx / 856)^2 + (dy / 24)^2),
        t_pt = min(0.012 / max(dist_n, 1e-6), 0.25),
        x_start = plot_x + dx * t_pt,
        y_start = y_pt + dy * t_pt
      ) |>
      ungroup()

    ggplot(dat, aes(plot_x, -log10(p), colour = display_category, fill = display_category, shape = hr >= 1, alpha = display_alpha)) +
      geom_hline(yintercept = -log10(0.05), colour = "#4A4A4A", linetype = 2, linewidth = 0.65) +
      geom_hline(data = filter(phewas_fdr_lines, .data$exposure == .env$exposure),
                 aes(yintercept = threshold), colour = "#164A73", linetype = 2, linewidth = 0.75) +
      geom_point(size = 1.8) +
      geom_segment(
        data = leaders,
        aes(x = x_start, y = y_start, xend = x_end, yend = y_end, colour = display_category),
        inherit.aes = FALSE, alpha = 0.35, linewidth = 0.45, show.legend = FALSE
      ) +
      geom_text(
        data = labels,
        aes(x = lx, y = ly, label = label, colour = display_category),
        inherit.aes = FALSE, family = "Arial", fontface = "bold",
        size = plot_setting$label_size, lineheight = 1.08, show.legend = FALSE
      ) +
      scale_colour_manual(values = c(phewas_palette, "Not nominally significant" = "#BDBDBD"), guide = "none") +
      scale_fill_manual(values = c(phewas_palette, "Not nominally significant" = "#BDBDBD"), guide = "none") +
      scale_shape_manual(values = c(`TRUE` = 24, `FALSE` = 25), guide = "none") +
      scale_alpha_identity(guide = "none") +
      scale_x_continuous(breaks = phewas_centres$x, labels = str_to_title(phewas_centres$category),
        expand = expansion(mult = c(0.01, 0.025))) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.14))) +
      labs(title = sub("_", "-", exposure), x = NULL, y = expression(-log[10](italic(P)))) +
      theme_classic(base_size = plot_setting$base_size, base_family = "Arial") +
      theme(axis.text.x = element_text(size = plot_setting$axis_size, angle = 55, hjust = 1),
        axis.text.y = element_text(size = plot_setting$axis_size),
        axis.title.y = element_text(size = plot_setting$base_size + 2),
        plot.title = element_text(size = plot_setting$title_size, face = "bold", hjust = 0.5))
  }

  bpv <- if (panel == "fig1a") "SBPV_VIM" else "DBPV_VIM"
  ggsave(output, plot_phewas(bpv), width = 14, height = 7, device = cairo_pdf)
}


# ============================================================================
# FIGURE 2. OVERLAP AND EFFECTS BY DISEASE SYSTEM
# ============================================================================

if (panel %in% c("fig2a", "fig2b")) {
  # Classify supported diseases into SBPV-only, DBPV-only, and shared.
  signal_df <- vim |>
    select(phecode, category, exposure, cross_supported) |>
    pivot_wider(
      names_from = exposure, values_from = cross_supported,
      names_prefix = "sig_", values_fill = FALSE
    ) |>
    mutate(signal = case_when(
      sig_SBPV_VIM & sig_DBPV_VIM ~ "Shared",
      sig_SBPV_VIM ~ "SBPV only",
      sig_DBPV_VIM ~ "DBPV only",
      TRUE ~ "Neither"
    ))

  signal_colors <- c("SBPV only" = bp_colors[["SBPV"]], "Shared" = bp_colors[["Shared"]], "DBPV only" = bp_colors[["DBPV"]])
  signal_levels <- names(signal_colors)
}

if (panel == "fig2a") {
  overall_counts <- signal_df |>
    filter(signal != "Neither") |>
    count(signal) |>
    complete(signal = signal_levels, fill = list(n = 0L)) |>
    deframe()

  venn_panel <- ggplot() +
    geom_circle(
      data = tibble(exposure = c("SBPV-VIM", "DBPV-VIM"), x0 = c(-0.78, 0.78), y0 = 0, r = 1.42),
      aes(x0 = x0, y0 = y0, r = r, fill = exposure, colour = exposure),
      linewidth = 1, alpha = 0.65
    ) +
    annotate(
      "text", x = c(-1.32, 0, 1.32), y = 0,
      label = unname(overall_counts[c("SBPV only", "Shared", "DBPV only")]),
      fontface = "bold", size = 12
    ) +
    annotate(
      "text", x = c(-1.08, 1.08), y = 1.94,
      label = c(
        paste0("SBPV-VIM\n(n = ", overall_counts["SBPV only"] + overall_counts["Shared"], ")"),
        paste0("DBPV-VIM\n(n = ", overall_counts["DBPV only"] + overall_counts["Shared"], ")")
      ),
      fontface = "bold", size = 9.2, lineheight = 1.02
    ) +
    scale_fill_manual(values = c("SBPV-VIM" = signal_colors[["SBPV only"]], "DBPV-VIM" = signal_colors[["DBPV only"]]), guide = "none") +
    scale_colour_manual(values = c("SBPV-VIM" = signal_colors[["SBPV only"]], "DBPV-VIM" = signal_colors[["DBPV only"]]), guide = "none") +
    coord_fixed(xlim = c(-2.25, 2.25), ylim = c(-1.48, 2.48), clip = "off") +
    theme_void()

  ggsave(output,
         venn_panel, width = 6.5, height = 5, device = cairo_pdf)
}

if (panel == "fig2b") {
  category_counts <- signal_df |>
    summarise(
      `SBPV only` = sum(signal == "SBPV only"),
      Shared = sum(signal == "Shared"),
      `DBPV only` = sum(signal == "DBPV only"),
      .by = category
    ) |>
    complete(category = categories, fill = list(`SBPV only` = 0L, Shared = 0L, `DBPV only` = 0L)) |>
    mutate(category = factor(category, levels = rev(categories)))

  cat_counts_long <- category_counts |>
    pivot_longer(all_of(signal_levels), names_to = "signal", values_to = "n") |>
    mutate(signal = factor(signal, levels = rev(signal_levels)))

  category_panel <- ggplot(cat_counts_long, aes(n, category, fill = signal)) +
    geom_col(width = 0.68) +
    geom_text(
      aes(label = if_else(n > 0, as.character(n), "")),
      position = position_stack(vjust = 0.5), colour = "#111111", fontface = "bold", family = "Arial", size = 6.5
    ) +
    scale_fill_manual(
      values = signal_colors,
      breaks = signal_levels,
      labels = c("SBPV only" = "SBPV-VIM only", "Shared" = "Shared", "DBPV only" = "DBPV-VIM only"),
      name = NULL
    ) +
    scale_y_discrete(
      labels = setNames(
        str_to_title(as.character(category_counts$category)),
        as.character(category_counts$category)
      ),
      drop = FALSE
    ) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Number of supported diseases", y = NULL) +
    theme_classic(base_size = 19, base_family = "Arial") +
    theme(
      axis.line.y = element_blank(), axis.ticks.y = element_blank(),
      axis.text.y = element_text(size = 18.5, colour = "black", family = "Arial"),
      axis.text.x = element_text(size = 17.5, colour = "black", family = "Arial"),
      axis.title.x = element_text(size = 19.5, colour = "black", family = "Arial", margin = margin(t = 10)),
      legend.text = element_text(size = 17.5, colour = "black", family = "Arial"),
      legend.key.size = unit(20, "pt"),
      legend.key.height = unit(26, "pt"),
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.05),
      legend.justification = c(1, 0),
      legend.direction = "vertical",
      legend.background = element_rect(fill = "white", colour = "grey85", linewidth = 0.45),
      legend.key = element_rect(fill = "white", colour = NA),
      legend.margin = margin(8, 12, 8, 10)
    )

  ggsave(output,
         category_panel, width = 9.2, height = 11.2, device = cairo_pdf)
}

if (panel == "fig2c") {
  shared_hr <- vim |>
    select(phecode, category, exposure, hr, cross_supported) |>
    pivot_wider(names_from = exposure, values_from = c(hr, cross_supported)) |>
    filter(
      cross_supported_SBPV_VIM,
      cross_supported_DBPV_VIM
    ) |>
    summarise(
      n_diseases = n(),
      SBPV_VIM = median(hr_SBPV_VIM),
      DBPV_VIM = median(hr_DBPV_VIM),
      .by = category
    ) |>
    arrange(factor(category, levels = categories)) |>
    mutate(y = n():1)

  shared_long <- shared_hr |>
    pivot_longer(c(SBPV_VIM, DBPV_VIM), names_to = "exposure", values_to = "median_hr") |>
    mutate(exposure = factor(exposure, c("SBPV_VIM", "DBPV_VIM"), c("SBPV-VIM", "DBPV-VIM")))

  category_median_plot <- ggplot() +
    geom_rect(
      data = shared_hr,
      aes(ymin = y - 0.45, ymax = y + 0.45),
      xmin = -Inf, xmax = Inf,
      fill = rep(c("grey94", "white"), length.out = nrow(shared_hr)),
      colour = NA
    ) +
    geom_vline(xintercept = 1, colour = "grey35", linetype = 2, linewidth = 0.65) +
    geom_point(
      data = shared_long,
      aes(median_hr, y, colour = exposure, shape = exposure),
      size = 3.8, stroke = 0.8
    ) +
    scale_colour_manual(values = c("SBPV-VIM" = bp_colors[["SBPV"]], "DBPV-VIM" = bp_colors[["DBPV"]]), name = NULL) +
    scale_shape_manual(values = c("SBPV-VIM" = 16, "DBPV-VIM" = 17), name = NULL) +
    scale_y_continuous(
      breaks = shared_hr$y,
      labels = paste0(str_to_title(shared_hr$category), " (", shared_hr$n_diseases, ")"),
      expand = expansion(add = 0.6)
    ) +
    scale_x_continuous(
      breaks = breaks_pretty(n = 5),
      expand = expansion(mult = c(0.03, 0.08))
    ) +
    labs(
      x = "Median within-category hazard ratio",
      y = NULL
    ) +
    theme_classic(base_size = 16, base_family = "Arial") +
    theme(
      axis.line.y = element_blank(), axis.ticks.y = element_blank(),
      axis.text.y = element_text(size = 14.5, colour = "black", family = "Arial"),
      axis.text.x = element_text(size = 14, colour = "black", family = "Arial"),
      axis.title.x = element_text(size = 15.5, colour = "black", family = "Arial", margin = margin(t = 8)),
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.04),
      legend.justification = c(1, 0),
      legend.direction = "vertical",
      legend.background = element_rect(fill = "white", colour = "grey85", linewidth = 0.4),
      legend.key = element_rect(fill = "white", colour = NA),
      legend.key.height = unit(21, "pt"),
      legend.margin = margin(6, 10, 6, 8),
      legend.text = element_text(size = 13.5, colour = "black", family = "Arial")
    )

  ggsave(
    output,
    category_median_plot, width = 7.2, height = 6.5, device = cairo_pdf
  )
}


# ============================================================================
# FIGURE S2. PEARSON CORRELATIONS
# ============================================================================

if (panel == "figs2") {
  cohort <- readRDS("./work/analysis_cohort.rds")
  cor_vars <- c(
    Age = "Age_i0",
    `Mean SBP` = "mean_SBP_0to5y_i0", `SBPV-VIM` = "vim_SBP_0to5y_i0", `SBPV-SD` = "sd_SBP_0to5y_i0",
      `SBPV-CV` = "cv_SBP_0to5y_i0", `SBPV-ARV` = "arv_SBP_0to5y_i0",
    `Mean DBP` = "mean_DBP_0to5y_i0", `DBPV-VIM` = "vim_DBP_0to5y_i0", `DBPV-SD` = "sd_DBP_0to5y_i0",
      `DBPV-CV` = "cv_DBP_0to5y_i0", `DBPV-ARV` = "arv_DBP_0to5y_i0"
  )
  cor_matrix <- cor(select(cohort, all_of(unname(cor_vars))),
    use = "pairwise.complete.obs") |> `dimnames<-`(list(names(cor_vars), names(cor_vars)))
  cor_long <- as.data.frame(as.table(cor_matrix)) |>
    mutate(x = match(Var1, names(cor_vars)), y = match(Var2, names(cor_vars))) |>
    filter(y >= x) |>
    mutate(Var1 = factor(Var1, rev(names(cor_vars))), Var2 = factor(Var2, names(cor_vars)))

  correlation_plot <- ggplot(cor_long, aes(Var1, Var2, fill = Freq)) +
    geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = sprintf("%.2f", Freq), colour = abs(Freq) >= 0.6),
              size = 4, fontface = "plain") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#263544"), guide = "none") +
    scale_y_discrete(position = "right") +
    scale_x_discrete(position = "top") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
      name = "Pearson r") +
    guides(fill = guide_colourbar(barheight = unit(4, "cm"), barwidth = unit(.45, "cm"))) +
    coord_fixed() + labs(x = NULL, y = NULL) + theme_minimal(base_size = 13, base_family = "Arial") +
    theme(axis.text.x.top = element_text(size = 13, angle = 45, hjust = 0, vjust = 0, colour = "#263544", margin = margin(b = 5)),
          axis.text.y = element_text(size = 13, colour = "#263544"),
          panel.grid = element_blank(), legend.title = element_text(size = 14),
          legend.text = element_text(size = 13), legend.position = "inside",
          legend.position.inside = c(.18, .22), plot.margin = margin(12, 16, 12, 12))

  ggsave(output, correlation_plot, width = 10.5, height = 9, device = cairo_pdf)
}
