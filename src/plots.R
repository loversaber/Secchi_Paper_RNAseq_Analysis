# Violin plots for Figure 2B-D and Supplemental Figure 2A, C, D
suppressPackageStartupMessages({
  library(ggplot2); library(ggpubr); library(dplyr); library(ggh4x)
})

group_colors <- c("Hoxb5+Vwf+" = "#4d8e00", "Hoxb5+Vwf-" = "#f79402", "LTHSC" = "#1f77b4")

cell_type_colors <- c(
  LTHSC = "#1f77b4", STHSC = "#ff7f0e", MPP1 = "#279e68", MPP2 = "#d62728",
  MPP3 = "#aa40fc", LMPP = "#8c564b", GMP = "#e377c2", MEP = "#b5bd61")

# df: category, value. P values: two-sided Wilcoxon rank-sum tests, not adjusted.
plot_score <- function(df, ylab) {
  df$category <- factor(df$category, levels = names(group_colors))
  ggplot(df, aes(category, value, fill = category)) +
    geom_violin(scale = "width", linewidth = 0.7, alpha = 0.9, width = 0.7, trim = FALSE) +
    geom_jitter(width = 0.1, size = 0.8, alpha = 0.8, color = "black") +
    geom_boxplot(width = 0.1, color = "white", alpha = 0.2, outlier.shape = NA) +
    geom_pwc(aes(group = category), tip.length = 0, method = "wilcox_test", label = "p",
             bracket.nudge.y = 0.14, step.increase = 0.085) +
    scale_fill_manual(values = group_colors, guide = "none") +
    theme_classic(base_size = 14) +
    theme(axis.title.x = element_blank(),
          axis.text = element_text(size = 12, color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(y = ylab)
}

# df: category, Class (gene), value. thresholds: Class, threshold.
# Red line: median over all cells. Blue line: threshold.
plot_thresholds <- function(df, thresholds, ncol) {
  genes <- thresholds$Class
  df$Class <- factor(df$Class, levels = genes)
  df$category <- factor(df$category, levels = names(cell_type_colors))
  thresholds$Class <- factor(genes, levels = genes)
  medians <- df %>% group_by(Class) %>% summarize(median = median(value))
  ggplot(df, aes(category, value, fill = category)) +
    geom_violin(scale = "width", alpha = 0.9, width = 0.7, trim = FALSE) +
    geom_jitter(width = 0.1, size = 0.5, alpha = 0.7, color = "black") +
    geom_boxplot(width = 0.15, color = "white", alpha = 0.2, outlier.shape = NA) +
    geom_hline(data = medians, aes(yintercept = median), linetype = "dashed",
               color = "red", alpha = 0.8, linewidth = 0.6) +
    geom_hline(data = thresholds, aes(yintercept = threshold), linetype = "dashed",
               color = "blue", alpha = 0.8, linewidth = 0.6) +
    scale_fill_manual(values = cell_type_colors, guide = "none") +
    facet_wrap2(~Class, scales = "free_y", ncol = ncol) +
    theme_bw(base_size = 13) +
    theme(strip.text = element_text(size = 14, face = "italic"),
          axis.title.x = element_blank(),
          axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
          panel.grid = element_blank()) +
    labs(y = "Log Normalized Expression")
}
