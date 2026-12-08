# Summarise graphab_results_summary_<N>m.csv of one sensitivity folder into ONE Excel workbook
# + journal-style figures (PDF + 600 dpi TIFF + 300 dpi PNG; same style as make_figures.R).
# Usage: Rscript visualize_summary.R <results folder>   (default: current folder)
# Output: <folder>/Summary_outputs/  sensitivity_summary.xlsx (All_runs, Species_stats,
#         OAT_sensitivity, Baseline, Change_in_IIC_range) and FigS1..FigS7
# "Change in IIC" = IIC_norm of a run minus IIC_norm of that species' baseline run (0 %/0 %).
suppressPackageStartupMessages({
  for (p in c("tidyverse", "writexl", "ragg"))
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(tidyverse); library(writexl)
})

args <- commandArgs(trailingOnly = TRUE)
folder <- if (length(args) >= 1) args[1] else "."
setwd(folder)
in_file <- list.files(pattern = "^graphab_results_summary_[0-9]+m[.]csv$")[1]
if (is.na(in_file)) stop("No graphab_results_summary_<N>m.csv in ", getwd())
res_m   <- sub(".*_([0-9]+)m[.]csv$", "\\1", in_file)
out_dir <- "Summary_outputs"; dir.create(out_dir, showWarnings = FALSE)

sp_levels <- c("JM", "YVB", "CSS", "PB", "PS", "APC", "FB", "LC")
d <- read.csv(in_file) |>
  select(-any_of(c("species", "resolution", "Change in IIC", "Change IIC"))) |>
  rename(species = raster_file) |>
  mutate(species = factor(species, levels = intersect(sp_levels, unique(species)))) |>
  group_by(species) |>
  mutate(change_IIC = IIC_norm - IIC_norm[changema == 0 & changethr == 0][1]) |>
  ungroup()
d$change_IIC[abs(d$change_IIC) < 1e-12] <- 0

metrics    <- c("IIC_norm", "PC", "NC", "MSC", "SLC")
metric_lab <- c(IIC_norm = "IIC (norm.)", PC = "PC", NC = "NC", MSC = "MSC", SLC = "SLC")

base <- d |> filter(changema == 0, changethr == 0) |> select(species, minarea, thr, all_of(metrics))

long <- d |> pivot_longer(all_of(metrics), names_to = "metric", values_to = "value") |>
  group_by(species, metric) |>
  mutate(base_value = value[changema == 0 & changethr == 0],
         pct_change = ifelse(base_value == 0, NA, 100 * (value - base_value) / base_value)) |>
  ungroup() |>
  mutate(metric = factor(metric_lab[metric], levels = metric_lab))

oat <- bind_rows(
  long |> filter(changethr == 0, changema != 0) |> mutate(parameter = "Minimum patch area", change = changema),
  long |> filter(changema == 0, changethr != 0) |> mutate(parameter = "Distance threshold", change = changethr)
) |> select(species, metric, parameter, change, value, base_value, pct_change)

stats <- long |> group_by(species, metric) |>
  summarise(min = min(value), median = median(value), max = max(value), baseline = first(base_value),
            range_pct_of_baseline = ifelse(baseline == 0, NA, 100 * (max - min) / baseline), .groups = "drop")
chg_rng <- d |> group_by(species) |>
  summarise(change_min = min(change_IIC), change_max = max(change_IIC),
            change_range = change_max - change_min, .groups = "drop")

write_xlsx(list(All_runs = d, Species_stats = stats, OAT_sensitivity = oat, Baseline = base,
                Change_in_IIC_range = chg_rng),
           file.path(out_dir, "sensitivity_summary.xlsx"))

# ---- journal style ----
base_size <- 8
theme_paper <- theme_minimal(base_size = base_size, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "grey30", fill = NA, linewidth = 0.3),
        axis.ticks = element_line(colour = "grey30", linewidth = 0.3),
        axis.text = element_text(colour = "black", size = base_size - 1),
        strip.text = element_text(face = "bold", size = base_size, hjust = 0),
        legend.position = "right", legend.key.height = unit(4, "mm"), legend.key.width = unit(3, "mm"),
        panel.spacing.x = unit(2.5, "mm"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")),  p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, ".tiff")), p, width = w, height = h, units = "mm", dpi = 600,
         device = ragg::agg_tiff, compression = "lzw")
  ggsave(file.path(out_dir, paste0(name, ".png")),  p, width = w, height = h, units = "mm", dpi = 300,
         device = ragg::agg_png)
}
sp_cols <- setNames(c("#0072B2","#E69F00","#009E73","#D55E00","#CC79A7","#56B4E9","#F0E442","#000000"),
                    sp_levels)
ax_pct <- scale_x_discrete(breaks = c("-20", "0", "20"))

# S1 IIC (normalised) over the +-20 % grid
s1 <- ggplot(d, aes(factor(changethr), factor(changema), fill = IIC_norm)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  facet_wrap(~species, ncol = 4) +
  scale_fill_viridis_c(name = "IIC (0-1)", limits = c(0, 1)) + ax_pct +
  scale_y_discrete(breaks = c("-20", "0", "20")) +
  labs(x = "Distance threshold change (%)", y = "Minimum patch area change (%)") + theme_paper
save_fig(s1, "FigS1_IIC_norm_grid", 180, 95)

# S2 one-at-a-time effect of +-20 %, all metrics (% change vs baseline)
s2 <- oat |> filter(abs(change) == 20) |>
  mutate(change = factor(change, levels = c(-20, 20), labels = c("-20 %", "+20 %"))) |>
  ggplot(aes(pct_change, species, fill = change)) +
  geom_col(position = "dodge", width = 0.7) + geom_vline(xintercept = 0, linewidth = 0.3) +
  facet_grid(parameter ~ metric, scales = "free_x") +
  scale_fill_manual(values = c("-20 %" = "#D55E00", "+20 %" = "#009E73"), name = "Change") +
  scale_y_discrete(limits = rev) +
  labs(x = "Change in metric vs baseline (%)", y = NULL) + theme_paper
save_fig(s2, "FigS2_one_at_a_time_effect", 180, 100)

# S3 overall sensitivity (range across 25 runs, % of baseline)
s3 <- ggplot(stats, aes(metric, species, fill = range_pct_of_baseline)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(is.na(range_pct_of_baseline), "NA", round(range_pct_of_baseline)),
                colour = !is.na(range_pct_of_baseline) & range_pct_of_baseline > 150), size = 2.2,
            show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_viridis_c(option = "magma", direction = -1, trans = "sqrt", na.value = "grey85",
                       name = "Range\n(% of baseline)") +
  scale_y_discrete(limits = rev) + labs(x = NULL, y = NULL) + theme_paper
save_fig(s3, "FigS3_overall_sensitivity", 100, 70)

# S4 response curves, % change vs baseline
s4 <- oat |> ggplot(aes(change, pct_change, colour = species)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  facet_grid(metric ~ parameter, scales = "free_y") +
  scale_colour_manual(values = sp_cols, name = "Species") +
  scale_x_continuous(breaks = c(-20, -10, 0, 10, 20)) +
  labs(x = "Parameter change (%)", y = "Change in metric vs baseline (%)") + theme_paper
save_fig(s4, "FigS4_response_curves", 120, 180)

# S5 connectivity vs fragmentation
s5 <- ggplot(d, aes(NC, IIC_norm, colour = species, size = PC)) +
  geom_point(alpha = 0.7) + scale_x_log10() +
  scale_colour_manual(values = sp_cols, name = "Species") + scale_size_continuous(range = c(0.6, 3)) +
  labs(x = "Number of components (NC, log scale)", y = "IIC (normalised)") + theme_paper
save_fig(s5, "FigS5_IIC_vs_NC", 120, 85)

# S6 Change in IIC across the grid
lim <- max(abs(d$change_IIC))
s6 <- ggplot(d, aes(factor(changethr), factor(changema), fill = change_IIC)) +
  geom_tile(colour = "white", linewidth = 0.2) + facet_wrap(~species, ncol = 4) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0,
                       limits = c(-lim, lim), name = "Change\nin IIC") + ax_pct +
  scale_y_discrete(breaks = c("-20", "0", "20")) +
  labs(x = "Distance threshold change (%)", y = "Minimum patch area change (%)") + theme_paper
save_fig(s6, "FigS6_change_in_IIC_grid", 180, 95)

# S7 Change in IIC, one parameter at a time
oat_c <- bind_rows(
  d |> filter(changethr == 0) |> mutate(parameter = "Minimum patch area", change = changema),
  d |> filter(changema == 0)  |> mutate(parameter = "Distance threshold", change = changethr))
s7 <- ggplot(oat_c, aes(change, change_IIC, colour = parameter)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  facet_wrap(~species, ncol = 4) +
  scale_colour_manual(values = c("Minimum patch area" = "#D55E00", "Distance threshold" = "#0072B2"), name = NULL) +
  scale_x_continuous(breaks = c(-20, 0, 20)) +
  labs(x = "Parameter change (%)", y = "Change in IIC") + theme_paper + theme(legend.position = "bottom")
save_fig(s7, "FigS7_change_in_IIC_one_at_a_time", 180, 95)

cat("Done (", res_m, " m ): ", normalizePath(out_dir), "\n", sep = "")
