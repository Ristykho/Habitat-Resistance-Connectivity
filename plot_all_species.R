# Combined IIC grid plot for all species, on common axes and one colour scale.
# Reads every graphab_results*.csv in the working directory (one per run batch), so results from
# separate runs of GraphabR_freeV2.R can be combined. Rename/copy each batch's
# graphab_results_summary.csv to graphab_results_<tag>.csv before the next batch overwrites it.
library(tidyverse)
library(viridis)

files <- list.files(pattern = "^graphab_results.*\\.csv$")
files <- files[!grepl("_species_stats\\.csv$", files)]   # stats tables have no per-run rows
# graphab_results_summary.csv is rewritten below, so only use it when no batch files exist
batch_files <- setdiff(files, "graphab_results_summary.csv")
if (length(batch_files) > 0) files <- batch_files
if (length(files) == 0) {
  stop("No graphab_results*.csv found in ", getwd(),
       ". Set the working directory to the results folder (setwd()) or run GraphabR_freeV2_15oct.R first.")
}
results_all <- files |>
  lapply(read.csv) |>
  dplyr::bind_rows() |>
  dplyr::distinct(raster_file, minarea, thr, .keep_all = TRUE)

# Species code -> panel order follows params_sensitivity.xlsx (Sheet1)
sp_order <- if (file.exists("params_sensitivity.xlsx")) unique(readxl::read_excel("params_sensitivity.xlsx", sheet = "Sheet1")$runname) else unique(results_all$raster_file)
results_all$species <- factor(results_all$raster_file, levels = intersect(sp_order, results_all$raster_file))

cat("Species in plot (", nlevels(droplevels(results_all$species)), " of ", length(sp_order), "): ",
    paste(levels(droplevels(results_all$species)), collapse = ", "), "\n", sep = "")
missing_sp <- setdiff(sp_order, as.character(results_all$species))
if (length(missing_sp) > 0) cat("No results yet for:", paste(missing_sp, collapse = ", "), "\n")

# IIC_norm: IIC normalized to 0-1 (min-max within each species) over the combined results, so
# batches run separately share one consistent scale. IIC stays the original Graphab value.
# (Files from an earlier version of the main script hold the raw value in IIC_raw and a normalized IIC.)
if ("IIC_raw" %in% names(results_all)) results_all$IIC <- results_all$IIC_raw
results_all <- results_all |>
  dplyr::group_by(species) |>
  dplyr::mutate(IIC_norm = if (max(IIC, na.rm = TRUE) > min(IIC, na.rm = TRUE))
                             (IIC - min(IIC, na.rm = TRUE)) /
                               (max(IIC, na.rm = TRUE) - min(IIC, na.rm = TRUE))
                           else 0) |>
  dplyr::ungroup()

write.csv(results_all, "graphab_results_summary.csv", row.names = FALSE)

p_all <- ggplot(results_all, aes(x = thr, y = minarea, fill = IIC_norm)) +
  geom_point(shape = 21, size = 4, colour = "white", stroke = 0.25) +
  facet_wrap(~ species, ncol = 4, scales = "free") +          # fixed axes: same scale in every panel
  scale_x_log10(labels = scales::label_number(big.mark = ",", accuracy = 0.1, drop0trailing = TRUE),
                guide = guide_axis(check.overlap = TRUE)) +
  scale_y_log10(labels = scales::label_number(big.mark = ",", accuracy = 0.1, drop0trailing = TRUE)) +
  scale_fill_viridis_c(name = "IIC (0-1)", option = "viridis", limits = c(0, 1)) +
  labs(x = "Interpatch distance (cost units, log scale)",
       y = "Minimum habitat patch size (ha, log scale)") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold"))

print(p_all)
ggsave("graphab_IIC_grid_all_species.png", p_all, width = 14, height = 9, dpi = 300)

# ---- Single panel: all species in the SAME graph ----
# x = interpatch distance (log), y = IIC normalized to 0-1, colour = species.
# One line per species x minimum patch size; lighter lines = larger minimum patch size, so the
# darkest line of each colour is the full habitat (smallest patch size).
results_all <- results_all |>
  dplyr::group_by(species) |>
  dplyr::mutate(area_rank = dense_rank(minarea) / n_distinct(minarea)) |>   # 0-1 within species
  dplyr::ungroup()

p_same <- ggplot(results_all,
                 aes(x = thr, y = IIC_norm, colour = species,
                     group = interaction(species, minarea), alpha = area_rank)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.2) +
  scale_x_log10(labels = scales::label_number(big.mark = ",", accuracy = 0.1, drop0trailing = TRUE)) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_colour_brewer(palette = "Dark2", name = "Species", drop = FALSE) +
  scale_alpha_continuous(range = c(1, 0.25), name = "Min. patch size\n(rank within species;\ndarker = smaller)") +
  labs(x = "Interpatch distance (cost units, log scale)",
       y = "IIC (normalized, 0-1)") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

print(p_same)
ggsave("graphab_IIC_all_species_one_graph.png", p_same, width = 9, height = 9, dpi = 300)

