# LIBRARIES AND FUNCTIONS ####
library(graph4lg)
library(tidyverse)
library(terra)
library(igraph)
library(viridis)
library(sf)
library(raster)
library(readxl)
## NEW GRAPHAB_METRIC() with NC, MNC, SLC, deltaIIC capability and deltadPC renewed ####
graphab_metric <- function (proj_name, graph, metric, multihab = FALSE, dist = NULL, 
                            prob = 0.05, beta = 1, cost_conv = FALSE, return_val = TRUE, 
                            proj_path = NULL, alloc_ram = NULL, obj = c("patch","links"))  
{
  if (!is.null(proj_path)) {
    if (!dir.exists(proj_path)) stop(paste0(proj_path, " is not an existing directory"))
    proj_path <- normalizePath(proj_path)
  } else {
    proj_path <- normalizePath(getwd())
  }
  
  if (!inherits(proj_name, "character")) stop("'proj_name' must be a character string")
  if (!(paste0(proj_name, ".xml") %in% list.files(path = file.path(proj_path, proj_name)))) {
    stop("The project you refer to does not exist. Use graphab_project() before.")
  }
  
  proj_end_path <- file.path(proj_path, proj_name, paste0(proj_name, ".xml"))
  
  if (!inherits(graph, "character")) stop("'graph' must be a character string")
  if (!(paste0(graph, "-voronoi.shp") %in% list.files(path = file.path(proj_path, proj_name)))) {
    stop("The graph you refer to does not exist")
  }
  
  list_all_metrics <- c("PC", "EC", "ECh", "IIC", "dPC", "dIIC", "F", "BC", "IF", 
                        "Dg", "CCe", "CF", "Fh", "IFh", "BCh", "NC", "MSC", "SLC")
  list_glob_metrics <- c("PC", "EC", "ECh", "IIC", "dPC", "dIIC", "NC", "MSC", "SLC")
  list_loc_metrics <- setdiff(list_all_metrics, list_glob_metrics)
  list_dist_metrics <- c("PC", "EC", "ECh", "F", "Fh", "BC", "BCh", "IF", "IFh", "dPC")
  # dIIC deliberately excluded from dist metrics
  
  if (metric %in% list_dist_metrics) {
    if (is.null(dist)) stop(paste0("To compute ", metric, ", specify a distance"))
  }
  
  if (metric %in% c("dPC", "dIIC") && cost_conv) {
    stop("Option 'cost_conv = TRUE' is not available with dPC or dIIC")
  }
  
  level <- ifelse(metric %in% list_glob_metrics, "graph", "patch")
  
  gr <- get_graphab(res = FALSE, return = TRUE)
  java.path <- Sys.which("java")
  version <- "graphab-2.8.jar"
  path_to_graphab <- file.path(rappdirs::user_data_dir(), "graph4lg_jar", version)
  
  cmd <- c("-Djava.awt.headless=true", "-jar", path_to_graphab, 
           "--project", proj_end_path, "--usegraph", graph)
  
  # default gmetric/lmetric
  if (level == "graph") cmd <- c(cmd, "--gmetric", metric)
  if (level == "patch") cmd <- c(cmd, "--lmetric", metric)
  
  # add parameters if needed
  if (metric %in% list_dist_metrics) {
    cmd <- c(cmd, paste0("d=", dist), paste0("p=", prob), paste0("beta=", beta))
  }
  if (metric == "CF") {
    cmd <- c(cmd, paste0("beta=", beta))
  }
  
  # --- handle dPC separately ---
  if (metric == "dPC") {
    cmd <- c("-Djava.awt.headless=true", "-jar", path_to_graphab,
             "--project", proj_end_path, "--usegraph", graph,
             "--delta", "dPC", paste0("d=", dist), paste0("p=", prob),
             paste0("beta=", beta), paste0("obj=", obj))
  }
  
  # --- handle dIIC separately ---
  if (metric == "dIIC") {
    cmd <- c("-Djava.awt.headless=true", "-jar", path_to_graphab,
             "--project", proj_end_path, "--usegraph", graph,
             "--delta", "IIC", paste0("obj=", obj))
  }
  
  if (!is.null(alloc_ram)) {
    cmd <- c(paste0("-Xmx", alloc_ram, "g"), cmd)
  }
  
  # Remove any stale output so a failed Graphab call cannot return a previous graph's values
  if (!(metric %in% c("dPC", "dIIC"))) {
    stale_file <- file.path(proj_path, proj_name, paste0(metric, ".txt"))
    if (file.exists(stale_file)) file.remove(stale_file)
  }

  rs <- system2(java.path, args = cmd, stdout = TRUE)

  if (return_val) {
    if (metric == "dPC") {
      name_txt <- paste0("delta-dPC_d", dist, "_p", prob, "_", graph, ".txt")
      full_file_path <- file.path(proj_path, proj_name, name_txt)
      if (!file.exists(full_file_path)) stop(paste("Missing:", full_file_path))
      new_name_txt <- paste0("delta-dPC_d", dist, "_p", prob, "_", graph, "_", obj, ".txt")
      new_path <- file.path(proj_path, proj_name, new_name_txt)
      file.rename(full_file_path, new_path)
      res_table <- utils::read.table(new_path, header = TRUE)[-1, ]
      res <- list(
        c(paste0("Project : ", proj_name),
          paste0("Graph : ", graph),
          paste0("Metric : ", metric),
          paste0("Dist : ", dist),
          paste0("Prob : ", prob),
          paste0("Beta : ", beta),
          paste0("Object : ", obj)),
        res_table
      )
    } else if (metric == "dIIC") {
      # Graphab outputs "delta-IIC" (no "d")
      name_txt <- paste0("delta-IIC_", graph, ".txt")
      full_file_path <- file.path(proj_path, proj_name, name_txt)
      if (!file.exists(full_file_path)) stop(paste("Missing:", full_file_path))
      
      # Rename to delta-dIIC to keep consistent with dPC
      new_name_txt <- paste0("delta-dIIC_", graph, "_", obj, ".txt")
      new_path <- file.path(proj_path, proj_name, new_name_txt)
      file.rename(full_file_path, new_path)
      
      res_table <- utils::read.table(new_path, header = TRUE)[-1, ]
      res <- list(
        c(paste0("Project : ", proj_name),
          paste0("Graph : ", graph),
          paste0("Metric : ", metric),
          paste0("Object : ", obj)),
        res_table
      )
    } else if (metric %in% c("PC", "EC", "IIC", "ECh", "NC", "MSC", "SLC")) {
      name_txt <- paste0(metric, ".txt")
      res_val <- utils::read.table(file.path(proj_path, proj_name, name_txt), header = TRUE)
      res <- list(
        c(paste0("Project : ", proj_name),
          paste0("Graph : ", graph),
          paste0("Metric : ", metric),
          paste0("Dist : ", dist),
          paste0("Prob : ", prob),
          paste0("Beta : ", beta)),
        res_val
      )
    }
    return(res)
  }
}

## NEW GRAPHAB_LINK() ####
graphab_link <- function (
    proj_name,
    distance = "cost",
    name,
    cost = NULL,
    topo = "complete",
    remcrosspath = TRUE,
    proj_path = NULL,
    alloc_ram = NULL,
    maxcost = NULL,
    nproc = NULL   # number of Graphab threads; fewer threads = less RAM (avoids OutOfMemoryError)
) {
  
  if (!is.null(proj_path)) {
    if (!dir.exists(proj_path)) {
      stop(paste0(proj_path, " is not an existing directory or the path is incorrectly specified."))
    } else {
      proj_path <- normalizePath(proj_path)
    }
  } else {
    proj_path <- normalizePath(getwd())
  }
  
  if (!inherits(proj_name, "character")) {
    stop("'proj_name' must be a character string")
  } else if (!(paste0(proj_name, ".xml") %in% list.files(path = paste0(proj_path, "/", proj_name)))) {
    stop("The project you refer to does not exist.\nPlease use graphab_project() before.")
  }
  
  proj_end_path <- paste0(proj_path, "/", proj_name, "/", proj_name, ".xml")
  
  if (!inherits(distance, "character")) {
    stop("'distance' must be a character string")
  } else if (!(distance %in% c("cost", "euclid"))) {
    stop("'distance' must be equal to 'cost' or 'euclid'")
  }
  
  if (!inherits(remcrosspath, "logical")) {
    stop("'remcrosspath' must be a logical.")
  }
  
  ## --- validate maxcost ---
  if (!is.null(maxcost)) {
    if (!inherits(maxcost, c("numeric", "integer")) || length(maxcost) != 1) {
      stop("'maxcost' must be a single numeric value")
    }
  }
  
  if (distance == "cost") {
    
    if (inherits(cost, "data.frame")) {
      
      if (!all(c("code", "cost") %in% colnames(cost))) {
        stop("The columns of cost must include 'code' and 'cost'")
      } else if (any(is.na(as.numeric(cost$code)))) {
        stop("'code' column must include numeric values")
      } else if (any(is.na(as.numeric(cost$cost)))) {
        stop("'cost' column must include numeric values")
      }
      
      if (inherits(cost$code, c("factor", "character"))) {
        cost$code <- as.numeric(as.character(cost$code))
      }
      if (inherits(cost$cost, c("factor", "character"))) {
        cost$cost <- as.numeric(as.character(cost$cost))
      }
      
      rast_codes <- graph4lg::get_graphab_raster_codes(
        proj_name = proj_name,
        mode = "all",
        proj_path = proj_path
      )
      
      if (!all(rast_codes %in% cost$code)) {
        stop("'code' column must include all the raster code values.")
      }
      
      vec_cost <- paste0(cost$code, "=", cost$cost)
      
    } else if (inherits(cost, "character")) {
      
      if (stringr::str_sub(cost, start = -4L) == ".tif") {
        extcost <- cost
        if (!file.exists(normalizePath(extcost, mustWork = FALSE))) {
          stop(paste0(extcost, " must be an existing cost surface raster file ('.tif')"))
        }
      } else {
        stop("'cost' must be a data.frame or a cost surface raster file ('.tif')")
      }
      
    } else {
      stop("'cost' must be a data.frame or a cost surface raster file ('.tif')")
    }
  } else if (!is.null(cost)) {
    message("'cost' argument is ignored with 'distance = euclid'")
  }
  
  if (!inherits(name, "character")) {
    stop("'name' must be a character string")
  }
  
  gr <- get_graphab(res = FALSE, return = TRUE)
  if (gr == 1) {
    message("Graphab has been downloaded")
  }
  
  java.path <- Sys.which("java")
  version <- "graphab-2.8.jar"
  path_to_graphab <- paste0(rappdirs::user_data_dir(), "/graph4lg_jar/", version)
  
  cmd <- c(
    "-Djava.awt.headless=true",
    "-jar", path_to_graphab,
    if (!is.null(nproc)) c("-proc", nproc),
    "--project", proj_end_path,
    "--linkset",
    paste0("distance=", distance),
    paste0("name=", name)
  )
  
  if (topo == "complete") cmd <- c(cmd, "complete")
  if (remcrosspath) cmd <- c(cmd, "remcrosspath")
  
  if (distance == "cost") {
    if (inherits(cost, "data.frame")) {
      cmd <- c(cmd, vec_cost)
    } else {
      cmd <- c(cmd, paste0("extcost=", extcost))
    }
  }
  
  ## --- add maxcost only if supplied ---
  if (!is.null(maxcost)) {
    cmd <- c(cmd, paste0("maxcost=", maxcost))
  }
  
  if (!is.null(alloc_ram)) {
    if (inherits(alloc_ram, c("integer", "numeric"))) {
      cmd <- c(paste0("-Xmx", alloc_ram, "g"), cmd)
    } else {
      stop("'alloc_ram' must be a numeric or an integer")
    }
  }
  
  rs <- system2(java.path, args = cmd, stdout = TRUE)
  
  if (file.exists(paste0(proj_path, "/", proj_name, "/", name, "-links.shp"))) {
    message(paste0("Link set '", name, "' has been created in the project ", proj_name))
  } else {
    message("The link set creation did not succeed.")
  }
}


# PARAMETER SPACE CONNECTIVITY ####
results <- list()
total_start <- Sys.time()
graphab_jar <- file.path(rappdirs::user_data_dir(), "graph4lg_jar", "graphab-2.8.jar")  # same jar graphab_link()/graphab_metric() run

ram = 40 # max allocated ram (GB); 12 caused OutOfMemoryError in linkset creation
nproc = 8 # Graphab threads for linkset; each thread holds its own distance buffer

proj_dir <- normalizePath(getwd())
# Each row of params_sensitivity.xlsx is one scenario: species (runname), minarea (ha) and thr (cost distance),
# plus the % change applied to each (changema (%), changethr (%)).
# To run only a subset of species, set batch_species to a vector of runnames, e.g. c("CN", "PH").
ctl <- as.data.frame(readxl::read_excel("params_sensitivity.xlsx", sheet = "Sheet1"))
ctl$scenario <- seq_len(nrow(ctl))   # row number in params_sensitivity.xlsx; keeps duplicated rows apart
batch_species <- NULL
if (!is.null(batch_species)) {
  ctl <- ctl[ctl$runname %in% batch_species, ]
}
results_csv <- if (is.null(batch_species)) "graphab_results_summary.csv" else
  paste0("graphab_results_", paste(batch_species, collapse = "_"), ".csv")

## RUN EACH SCENARIO IN params_sensitivity.xlsx ####
for (i in seq_len(nrow(ctl))) {
  proj_dir <- normalizePath(getwd())

  runname  <- ctl$runname[i]
  hab_file <- ctl$hab_file[i]
  res_file <- ctl$res_file[i]
  minarea  <- as.numeric(ctl$minarea[i])   # minimum patch size (ha), from params_sensitivity.xlsx
  thr      <- as.numeric(ctl$thr[i])       # interpatch distance threshold (cost units), from params_sensitivity.xlsx
  changema  <- ctl[["changema (%)"]][i]
  changethr <- ctl[["changethr (%)"]][i]
  maxcost  <- thr   # the linkset need not hold paths longer than the graph threshold

  ## ---- Sanity checks ----
  if (!file.exists(graphab_jar)) {
    warning(paste("⚠️ Skipping run", i, "- Graphab jar not found:", graphab_jar))
    next
  }
  if (!file.exists(hab_file)) {
    warning(paste("⚠️ Skipping run", i, "- Habitat file not found:", hab_file))
    next
  }
  if (!file.exists(res_file)) {
    warning(paste("⚠️ Skipping run", i, "- Resistance file not found:", res_file))
    next
  }
  if (is.na(minarea) || is.na(thr)) {
    warning(paste("⚠️ Skipping run", i, "- minarea or thr missing in params_sensitivity.xlsx"))
    next
  }

  cat("\n============================\n")
  cat("▶ Scenario", i, "of", nrow(ctl), "|", runname, "| minarea =", minarea, "| thr =", thr, "\n")
  cat("============================\n")

  # Extract habitat code and no-data code from the filename
  hab_code <- sub(".*habcode(\\d+)_.*", "\\1", basename(hab_file))
  nodata_code <- sub(".*nodata(\\d+).*", "\\1", basename(hab_file))   # e.g., "nodata9999" -> 9999

  proj_name  <- paste0(runname, "_s", ctl$scenario[i], "_ma", minarea)

  cat("\n--- Creating project:", proj_name, "---\n")
  t_start <- Sys.time()

  ## ---- Create project ----
  # Graphab exits with status 1 (NullPointerException in its nearest-neighbour step) when minarea is
  # so large that fewer than 2 patches remain. Catch that, clean up and skip the scenario.
  proj_root <- file.path(proj_dir, proj_name)
  proj_err <- NULL
  tryCatch(
    suppressWarnings(graphab_project(
      proj_name = proj_name,
      proj_path = proj_dir,
      raster    = hab_file,
      habitat   = as.numeric(hab_code),
      minarea   = minarea,
      nodata    = as.numeric(nodata_code),
      con8      = TRUE,
      alloc_ram = ram
    )),
    error = function(e) proj_err <<- e
  )
  n_patches <- tryCatch(nrow(terra::vect(file.path(proj_root, "patches.shp"))), error = function(e) 0L)
  if (!is.null(proj_err) || !file.exists(file.path(proj_root, paste0(proj_name, ".xml"))) || n_patches < 2) {
    warning(paste0("⚠️ Skipping scenario ", i, " (", runname, ", minarea = ", minarea,
                   ") - project creation failed or fewer than 2 patches (", n_patches,
                   "); minarea is probably larger than the available habitat patches at this resolution"))
    unlink(proj_root, recursive = TRUE)
    next
  }
  cat("Project created in", n_patches, "patches,", round(difftime(Sys.time(), t_start, units = "secs"), 2), "sec\n")

  ### ---- Check CRS/res/extent ----
  hab_rast <- terra::rast(hab_file)
  res_rast <- terra::rast(res_file)
  res_match <- all(terra::res(hab_rast) == terra::res(res_rast))
  crs_match <- terra::compareGeom(hab_rast, terra::rast(res_rast), crs = TRUE)
  ext_match <- terra::ext(hab_rast) == terra::ext(res_rast)

  if (!res_match || !crs_match || !ext_match) {
    warning(paste("⚠️ Skipping run", i, "- mismatch in",
                  if (!res_match) "resolution" else "",
                  if (!crs_match) "CRS" else "",
                  if (!ext_match) "extent"))
    unlink(file.path(proj_dir, proj_name), recursive = TRUE)   # remove the project folder
    next
  }

  res_name <- tools::file_path_sans_ext(basename(res_file))  # Get resistance layer name (without extension)

  cat("\n--- Minarea:", minarea, "| Thr:", thr, "| Resistance:", res_name, "---\n")
  linkset_name <- paste0("ma", minarea)

  # Snapshot existing links.shp before running Graphab (full path)
  proj_root <- file.path(proj_dir, proj_name)
  before_links <- list.files(proj_root, pattern = "links\\.shp$", recursive = TRUE, full.names = TRUE)

  ### Pathways ####
  link_err <- NULL
  t_link_start <- Sys.time()
  tryCatch({
    graphab_link(
      proj_name    = proj_name,
      proj_path    = proj_dir,
      distance     = "cost",
      cost         = res_file,
      name         = linkset_name,
      remcrosspath = TRUE,
      alloc_ram    = ram,
      nproc        = nproc,
      maxcost      = maxcost
    )
  }, error = function(e) {
    link_err <<- e
  })

  # After: look for new/expected links.shp
  after_links <- list.files(proj_root, pattern = "links\\.shp$", recursive = TRUE, full.names = TRUE)
  new_links <- setdiff(after_links, before_links)

  # Also accept the case where graphab overwrote or used the requested linkset_name
  has_link_named <- any(grepl(linkset_name, after_links, fixed = TRUE))

  cat("  before links:", length(before_links), " after links:", length(after_links),
      " new:", length(new_links), " named:", has_link_named, "\n")

  # Decide success/failure
  if (!is.null(link_err) || (length(new_links) == 0 && !has_link_named)) {
    cat("⚠️ Linkset creation failed for", res_file, "\n",
        "   Possibly no links were created (resistance too large or threshold too small) or Graphab returned an error.\n")
    unlink(proj_root, recursive = TRUE)
    next   # skip this scenario, continue with the next row of ctl
  }

  cat("Linkset created in", round(difftime(Sys.time(), t_link_start, units = "secs"), 2), "sec for", linkset_name, "\n")

  ### Graph creation ####
  graph_name <- paste0("ma", minarea, "_t", thr)

  t_graph_start <- Sys.time()
  graphab_graph(
    proj_name = proj_name,
    proj_path = proj_dir,
    linkset   = linkset_name,
    thr       = thr,
    name      = graph_name,
    alloc_ram = ram
  )
  cat("Graph created in", round(difftime(Sys.time(), t_graph_start, units = "secs"), 2), "sec\n")

  ### IIC, PC, NC, MSC, SLC metrics ####
  t_metric_start <- Sys.time()
  metric_out <- graphab_metric(
    proj_name = proj_name,
    proj_path = proj_dir,
    graph     = graph_name,
    metric    = "IIC"
  )
  iic_value <- metric_out[[2]]$IIC   # raw IIC; normalized to 0-1 per species after all runs
  cat("IIC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")

  metric_out <- graphab_metric(
    proj_name = proj_name,
    proj_path = proj_dir,
    graph     = graph_name,
    metric    = "PC",
    dist = thr,
    prob = 0.05
  )
  pc_value <- metric_out[[2]]$PC
  cat("PC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")

  metric_out <- graphab_metric(
    proj_name = proj_name,
    proj_path = proj_dir,
    graph     = graph_name,
    metric    = "NC"
  )
  nc_value <- metric_out[[2]]$NC
  cat("NC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")

  metric_out <- graphab_metric(
    proj_name = proj_name,
    proj_path = proj_dir,
    graph     = graph_name,
    metric    = "MSC"
  )
  msc_value <- metric_out[[2]]$MSC
  cat("MSC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")

  metric_out <- graphab_metric(
    proj_name = proj_name,
    proj_path = proj_dir,
    graph     = graph_name,
    metric    = "SLC"
  )
  slc_value <- metric_out[[2]]$SLC
  cat("SLC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")

  ### When finished: ####
  results[[length(results) + 1]] <- data.frame(
    scenario = ctl$scenario[i],
    raster_file = runname,
    cost_file = res_name,
    minarea = minarea,
    thr = thr,
    changema = changema,
    changethr = changethr,
    IIC = iic_value,   # raw Graphab IIC; IIC_norm (0-1) is added after all runs
    PC = pc_value,
    NC = nc_value,
    MSC = msc_value,
    SLC = slc_value,
    runtime_sec = round(difftime(Sys.time(), t_metric_start, units = "secs"), 2))

  # Delete the Graphab project folder (large); all metrics needed are already stored in `results`
  unlink(proj_root, recursive = TRUE)
  cat("Deleted project folder", proj_name, "\n")
}

## NORMALIZE IIC TO 0-1 ####
# IIC_norm = min-max scaling within each species: (IIC - min) / (max - min), so the lowest IIC of a
# species becomes 0 and the highest 1. IIC keeps the original Graphab values.
# If a species has identical IIC in every run (max == min) its IIC_norm is set to 0.
results_df <- dplyr::bind_rows(results) |>
  dplyr::group_by(raster_file) |>
  dplyr::mutate(IIC_norm = if (max(IIC, na.rm = TRUE) > min(IIC, na.rm = TRUE))
                             (IIC - min(IIC, na.rm = TRUE)) /
                               (max(IIC, na.rm = TRUE) - min(IIC, na.rm = TRUE))
                           else 0) |>
  dplyr::ungroup() |>
  dplyr::relocate(IIC_norm, .after = IIC) |>
  as.data.frame()
write.csv(results_df, results_csv, row.names = FALSE)

## PER-SPECIES STATS TABLE ####
# One row per species: ranges of the parameters and spread of each metric (IIC_norm is the 0-1 normalized IIC).
species_stats <- results_df |>
  dplyr::group_by(species = raster_file) |>
  dplyr::summarise(
    n_runs      = dplyr::n(),
    thr_min     = min(thr),
    thr_max     = max(thr),
    minarea_min = min(minarea),
    minarea_max = max(minarea),
    IIC_norm_min    = min(IIC_norm, na.rm = TRUE),
    IIC_norm_median = median(IIC_norm, na.rm = TRUE),
    IIC_norm_mean   = mean(IIC_norm, na.rm = TRUE),
    IIC_norm_max    = max(IIC_norm, na.rm = TRUE),
    IIC_min     = min(IIC, na.rm = TRUE),
    IIC_max     = max(IIC, na.rm = TRUE),
    PC_min      = min(PC, na.rm = TRUE),
    PC_max      = max(PC, na.rm = TRUE),
    NC_min      = min(NC, na.rm = TRUE),
    NC_max      = max(NC, na.rm = TRUE),
    MSC_min     = min(MSC, na.rm = TRUE),
    MSC_max     = max(MSC, na.rm = TRUE),
    SLC_min     = min(SLC, na.rm = TRUE),
    SLC_max     = max(SLC, na.rm = TRUE),
    runtime_min = round(sum(as.numeric(runtime_sec)) / 60, 1),
    .groups = "drop")
species_stats_csv <- sub("\\.csv$", "_species_stats.csv", results_csv)
write.csv(species_stats, species_stats_csv, row.names = FALSE)
print(as.data.frame(species_stats))

total_end <- Sys.time()
cat("\n=== Total runtime:",
    round(difftime(total_end, total_start, units = "mins"), 2),
    "minutes ===\n")

## PLOTTING ####
# Each species has its own distance / patch-size range, so panels get free axes.
# Fill is IIC_norm, the IIC normalized to 0-1 within each species, on a common 0-1 colour scale.
# Panel headers use the runname, in params_sensitivity.xlsx order.
results_df$raster_file <- factor(results_df$raster_file, levels = unique(ctl$runname))
p_iic <- ggplot(results_df,
                aes(x = thr, y = minarea, fill = IIC_norm)) +
  geom_point(shape = 21, size = 3.5, colour = "white", stroke = 0.3) +
  facet_wrap(~ raster_file, ncol = 4, scales = "free") +
  scale_x_continuous(labels = scales::label_number(big.mark = ",", accuracy = 0.1, drop0trailing = TRUE),
                     guide = guide_axis(check.overlap = TRUE)) +
  scale_y_continuous(labels = scales::label_number(big.mark = ",", accuracy = 0.1, drop0trailing = TRUE)) +
  scale_fill_viridis_c(name = "IIC (0-1)", option = "viridis", limits = c(0, 1)) +
  labs(x = "Interpatch distance (cost units)",
       y = "Minimum habitat patch size (ha)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold"))
print(p_iic)
ggsave(sub("\\.csv$", ".png", results_csv), p_iic, width = 14, height = 7.5, dpi = 300)

