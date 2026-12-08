# Visualise the "Change in IIC" column of the graphab_results_summary_<N>m.csv files in
# "Excel & PNG summary", in the journal style of make_figures.R (PDF + 600 dpi TIFF + 300 dpi PNG).
# "Change in IIC" = IIC_norm of a run minus IIC_norm of that species' baseline run (0 % / 0 %).
# Usage (from the 'test' folder):  Rscript visualize_change_in_IIC.R
# Output: "Excel & PNG summary/Change_in_IIC/"  (FigC1..C4 + change_in_IIC.xlsx)
suppressPackageStartupMessages({
  for (p in c("tidyverse", "writexl", "ragg"))
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(tidyverse); library(writexl)
})

dir_in  <- "Excel & PNG summary"
out_dir <- file.path(dir_in, "Change_in_IIC"); dir.create(out_dir, showWarnings = FALSE)
files <- list.files(dir_in, pattern = "^graphab_results_summary_[0-9]+m[.]csv$", full.names = TRUE)
stopifnot(length(files) > 0)
res_levels <- sort(as.integer(sub(".*_([0-9]+)m[.]csv$", "\\1", files)))

d <- map_dfr(files, function(f) {
  x <- read_csv(f, show_col_types = FALSE)
  nm <- grep("^Change( in)? IIC$", names(x), value = TRUE)          # the 4 m file says "Change IIC"
  if (length(nm) != 1) stop("No 'Change in IIC' column in ", f)
  x |> rename(change_IIC = all_of(nm)) |>
    select(raster_file, minarea, thr, changema, changethr, IIC, IIC_norm, change_IIC) |>
    mutate(resolution = as.integer(sub(".*_([0-9]+)m[.]csv$", "\\1", f)))
}) |>
  rename(species = raster_file) |>
  mutate(species = factor(species, levels = c("JM","YVB","CSS","PB","PS","APC","FB","LC")),
         res_f   = factor(resolution, levels = res_levels, labels = paste0(res_levels, " m")))

# ---- check: column must equal IIC_norm minus the species' own baseline IIC_norm ----
d <- d |> group_by(resolution, species) |>
  mutate(expected = IIC_norm - IIC_norm[changema == 0 & changethr == 0][1]) |> ungroup()
bad <- d |> filter(abs(change_IIC - expected) > 1e-6) |> count(res_f, species)
if (nrow(bad) > 0) {
  warning("'Change in IIC' does not match IIC_norm - baseline for: ",
          paste0(bad$species, " @ ", bad$res_f, " (", bad$n, " rows)", collapse = "; "), call. = FALSE)
  cat("\n*** WARNING: column inconsistent with IIC_norm for some rows (see above) ***\n\n")
}

rng <- d |> group_by(resolution, res_f, species) |>
  summarise(change_min = min(change_IIC), change_max = max(change_IIC),
            change_range = change_max - change_min, change_median = median(change_IIC), .groups = "drop")
write_xlsx(list(All_runs = d |> select(-res_f, -expected), Range_by_species = rng |> select(-res_f)),
           file.path(out_dir, "change_in_IIC.xlsx"))

# ---- journal style ----
base_size <- 8
theme_paper <- theme_minimal(base_size = base_size, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "grey30", fill = NA, linewidth = 0.3),
        axis.ticks = element_line(colour = "grey30", linewidth = 0.3),
        axis.text = element_text(colour = "black", size = base_size - 1),
        strip.text = element_text(face = "bold", size = base_size, hjust = 0),
        legend.position = "right", legend.key.height = unit(4, "mm"), legend.key.width = unit(3, "mm"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")),  p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, ".tiff")), p, width = w, height = h, units = "mm", dpi = 600,
         device = ragg::agg_tiff, compression = "lzw")
  ggsave(file.path(out_dir, paste0(name, ".png")),  p, width = w, height = h, units = "mm", dpi = 300,
         device = ragg::agg_png)
}
lim <- max(abs(d$change_IIC))
div <- scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0,
                            limits = c(-lim, lim), name = "Change\nin IIC")

# C1 grid: species x resolution
c1 <- ggplot(d, aes(factor(changethr), factor(changema), fill = change_IIC)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  facet_grid(res_f ~ species) + div +
  scale_x_discrete(breaks = c("-20", "0", "20")) + scale_y_discrete(breaks = c("-20", "0", "20")) +
  labs(x = "Distance threshold change (%)", y = "Minimum patch area change (%)") + theme_paper
save_fig(c1, "FigC1_change_in_IIC_grid", 180, 130)

# C2 one parameter at a time
oat <- bind_rows(
  d |> filter(changethr == 0) |> mutate(parameter = "(a) Minimum patch area", change = changema),
  d |> filter(changema == 0)  |> mutate(parameter = "(b) Distance threshold", change = changethr))
c2 <- ggplot(oat, aes(change, change_IIC, colour = res_f)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  facet_grid(species ~ parameter) + scale_colour_viridis_d(name = "Resolution") +
  scale_x_continuous(breaks = c(-20, -10, 0, 10, 20)) +
  labs(x = "Parameter change (%)", y = "Change in IIC") + theme_paper
save_fig(c2, "FigC2_change_in_IIC_one_at_a_time", 120, 190)

# C3 overall spread (max - min over the 25 runs)
c3 <- ggplot(rng, aes(res_f, species, fill = change_range)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", change_range), colour = change_range > 1.1), size = 2.2,
            show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Range of\nchange in IIC") +
  scale_y_discrete(limits = rev) + labs(x = "Raster resolution", y = NULL) + theme_paper
save_fig(c3, "FigC3_change_in_IIC_range", 110, 75)

# C4 distribution
c4 <- ggplot(d, aes(res_f, change_IIC, fill = res_f)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_boxplot(linewidth = 0.3, outlier.size = 0.6, show.legend = FALSE) +
  facet_wrap(~species, ncol = 4) + scale_fill_viridis_d() +
  labs(x = "Raster resolution", y = "Change in IIC") + theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(c4, "FigC4_change_in_IIC_distribution", 180, 100)

cat("Done:", normalizePath(out_dir), "\n")
