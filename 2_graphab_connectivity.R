#### PART 2 OF 2: GRAPHAB PROJECTS, LINKSETS, GRAPHS, METRICS AND dIIC ####
# Everything after the habitat and resistance layers. Run "1_build_habitat_resistance.R"
# first (or have habitat/<code>_habcode1_nodata9999.tif and resistance/Resistance_<code>.tif
# on disk already): the files named in params.csv (hab_file, res_file) are read as they are.
#### LIBRARIES ####
library(graph4lg)
library(tidyverse)
library(terra)
library(igraph)
library(viridis)
library(sf)
library(raster)
library(readr)
library(readxl)

#### GUARD: drop terra objects revived from a saved .RData ####
# terra's SpatRaster/SpatVector are thin R wrappers around C++ objects. The C++ side cannot
# be serialised, so anything that round-trips through .RData / save() / saveRDS() comes back
# with a NULL external pointer. Touching such an object - including RStudio's Environment
# pane merely trying to display it - fails with:
#   Error in .External(list(name = "CppMethod__invoke_notvoid", address = <pointer: (nil)>, :
#     NULL value passed as symbol address
# The pointer cannot be revived, so the only fix is to discard the object and rebuild it from
# disk with rast()/vect(), which the loop below does anyway.
local({
  ptr_classes <- c("SpatRaster", "SpatVector", "SpatExtent",
                   "SpatRasterDataset", "SpatRasterCollection", "SpatVectorProxy")
  stale <- Filter(function(n) {
    o <- tryCatch(get(n, envir = globalenv()), error = function(e) NULL)
    inherits(o, ptr_classes) &&
      !isTRUE(tryCatch({ terra::nrow(o); TRUE }, error = function(e) FALSE))
  }, ls(globalenv()))

  if (length(stale)) {
    rm(list = stale, envir = globalenv())
    message("Discarded ", length(stale), " dead terra object(s) restored from a saved ",
            "workspace: ", paste(stale, collapse = ", "))
    message("To stop this recurring, turn off RStudio's workspace restore: ",
            "Tools > Global Options > General > uncheck 'Restore .RData into workspace at ",
            "startup', and set 'Save workspace to .RData on exit' to 'Never'.")
  }
})

#### SPACES IN THE WORKING-FOLDER PATH ####
# system2() glues its arguments into one command line WITHOUT quoting them, so a path such as
#   dir=C:\...\test_6oct_no_corr - 4M
# reaches Java as several separate arguments ("dir=C:\...\test_6oct_no_corr", "-", "4M") and
# Graphab stops with "Unknown parameter -" (graphab_project() then reports "had status 1").
# graph4lg builds those commands itself, so quote the arguments centrally instead of renaming
# the folder: this masks system2() for the functions defined in this script, and gives the
# graph4lg functions that call Graphab the same quoting-aware version.
system2 <- function(command, args = character(), ...) {
  needs_quote <- grepl("[[:space:]]", args) & !grepl("^[\"']", args)
  args[needs_quote] <- paste0("\"", args[needs_quote], "\"")
  base::system2(command, args = args, ...)
}
for (fn in c("graphab_project", "graphab_graph")) {
  f <- getFromNamespace(fn, "graph4lg")
  environment(f) <- list2env(list(system2 = system2), parent = environment(f))
  assign(fn, f, envir = globalenv())
}
rm(fn, f)

ram = 40 #allocated ram change as needed

# Number of Graphab worker threads. Graphab uses ALL cores by default, and each
# corridor thread holds its own raster-sized distance buffer, which blows the
# Java heap on large rasters. Lower this if you still hit
# "OutOfMemoryError: Java heap space"; raise it if corridors are slow and RAM is free.
# The buffer grows with maxcost, so large-threshold species need fewer threads:
# PH (maxcost 5000) with 2 threads reached a 28.4 GB heap and exhausted Windows'
# RAM + swap. graphab_corridor() now drops to 1 thread automatically when that happens.
procs = 2

# Run the corridor step?  FALSE skips BOTH
#   (a) the Graphab --corridor computation (the slow, memory-hungry step), and
#   (b) the "resomni" corridor-resistance .tif that is derived from its output
#       (corridor raster -> cover() with the patches -> mask() of the resistance raster).
# The "habomni" clean-patches .tif does NOT depend on the corridor (see make_habomni below).
# Set to TRUE to restore the original behaviour.
run_corridor <- FALSE

# Write the "habomni" clean-patches .tif (patches.tif reclassified to 1/NA and resampled onto
# the resistance grid) for each graph?  FALSE skips it, including the patches.tif read and the
# resample, which is slow on a 4 m grid. Nothing later in the script uses it.
make_habomni <- FALSE

# Keep the corridor computation but do not keep its (very large) output?  FALSE means the
# resomni corridor-resistance .tif is not written, and Graphab's own raw corridor raster
# (<graph>-corridor-<thr>.tif) is deleted from the project folder once the run is done with
# it. Set to TRUE to export/keep both.
export_corridor <- FALSE

drop_corridor_raster <- function(folder, graph_name) {
  f <- list.files(folder, pattern = paste0("^", graph_name, "-corridor-.*\\.tif$"),
                  full.names = TRUE)
  if (length(f)) {
    sz <- sum(file.size(f)) / 1024^3
    unlink(f)
    cat("Corridor raster not exported - deleted", length(f), "file(s),",
        round(sz, 2), "GB freed\n")
  }
}
# Export the dIIC_links shapefile (links with the d_IICCon attribute)?  FALSE still builds
# the linkset/graph and still computes dIIC for links and patches - the links are needed for
# that - but skips writing the dIIC_links shapefile. dIIC_patch and dIIC_node are unaffected.
export_links <- TRUE

# Also write the dIIC links with their original least-cost-path geometry (identical to
# <linkset>-links.shp, i.e. the red pathways) plus the d_IICCon attribute, into
# dIIC_links_path/. dIIC_links/ keeps the straight centroid-to-centroid version. Graphab's own
# <linkset>-links.shp is left untouched: it belongs to the project and is re-read by Graphab.
# Needs export_links = TRUE (it uses the same dIIC links table).
export_path_links <- TRUE


# JDK 23+ prints four "WARNING: A terminally deprecated method in sun.misc.Unsafe ..."
# lines every time Graphab starts (its bundled XStream library uses that API). They are
# harmless noise. This flag silences them, but JDK 22 and older do not recognise it and
# would refuse to start, so only use it when the installed Java is new enough.
graphab_jvm_quiet <- local({
  v <- tryCatch(system2(Sys.which("java"), "-version", stdout = TRUE, stderr = TRUE),
                error = function(e) character())
  major <- suppressWarnings(as.integer(sub('.*version "([0-9]+).*', "\\1",
                                           grep('version "', v, value = TRUE)[1])))
  if (!is.na(major) && major >= 23) "--sun-misc-unsafe-memory-access=allow" else character()
})

#### STRAIGHT-LINE LINK GEOMETRY ####
# Graphab writes links as least-cost paths: sinuous polylines that follow the
# resistance raster, with hundreds of vertices each and endpoints on the patch
# BOUNDARIES. For the dIIC_links output we want the plain graph representation
# instead - one straight segment joining the two patch centroids, i.e. exactly
# the points written to dIIC_node.
#
# All attributes and the CRS are carried over unchanged. Note that 'Dist' and
# 'DistM' still describe the original least-cost path, so they will NOT equal
# the length of the straight segment.
straight_links <- function(links_vect, nodes_vect,
                           from = "ID1", to = "ID2", node_id = "Id") {

  if (!all(c(from, to) %in% names(links_vect))) {
    stop("Links layer must contain '", from, "' and '", to, "' fields.")
  }
  if (!node_id %in% names(nodes_vect)) {
    stop("Nodes layer must contain an '", node_id, "' field.")
  }

  # centroid coordinates, looked up by patch Id
  xy  <- terra::crds(nodes_vect)
  key <- as.character(as.data.frame(nodes_vect)[[node_id]])
  nx  <- stats::setNames(xy[, 1], key)
  ny  <- stats::setNames(xy[, 2], key)

  att <- as.data.frame(links_vect)
  i1  <- as.character(att[[from]])
  i2  <- as.character(att[[to]])

  x1 <- nx[i1]; y1 <- ny[i1]
  x2 <- nx[i2]; y2 <- ny[i2]

  keep <- !is.na(x1) & !is.na(y1) & !is.na(x2) & !is.na(y2)
  if (any(!keep)) {
    warning(sum(!keep), " link(s) dropped: endpoint patch not found among the nodes.")
  }
  if (!any(keep)) stop("No links could be matched to node centroids.")

  x1 <- x1[keep]; y1 <- y1[keep]; x2 <- x2[keep]; y2 <- y2[keep]
  n  <- sum(keep)

  # two vertices per link: centroid(ID1) -> centroid(ID2)
  m <- cbind(object = rep(seq_len(n), each = 2),
             part   = 1,
             x      = as.vector(rbind(x1, x2)),
             y      = as.vector(rbind(y1, y2)))

  out <- terra::vect(m, type = "lines", crs = terra::crs(links_vect))
  terra::values(out) <- att[keep, , drop = FALSE]
  out
}

#### NEW GRAPHAB_METRIC() with NC, MNC, SLC, deltaIIC capability and deltadPC renewed ####
graphab_metric <- function (proj_name, graph, metric, multihab = FALSE, dist = NULL, 
                            prob = 0.05, beta = 1, cost_conv = FALSE, return_val = TRUE, 
                            proj_path = NULL, alloc_ram = NULL, obj = "patch")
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

  if (exists("graphab_jvm_quiet")) cmd <- c(graphab_jvm_quiet, cmd)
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

#### NEW GRAPHAB_METAPATCH() FUNCTION ####
graphab_metapatch <- function(proj_name, graph_name, mincapa = 10, proj_dir = getwd()) {
  cat("Running Graphab metapatch for graph:", graph_name, "\n\n")
  
  java.path <- Sys.which("java")
  version <- "graphab-2.8.jar"
  path_to_graphab <- file.path(rappdirs::user_data_dir(), "graph4lg_jar", version)
  
  xml_path <- file.path(proj_dir, proj_name, paste0(proj_name, ".xml"))
  meta_folder <- file.path(proj_dir, proj_name, paste0(proj_name, "-", graph_name))
  
  cmd <- c("-Djava.awt.headless=true", "-jar", path_to_graphab,
           "--project", xml_path,
           "--usegraph", graph_name,
           "--metapatch", paste0("mincapa=", mincapa))

  if (exists("graphab_jvm_quiet")) cmd <- c(graphab_jvm_quiet, cmd)
  rs <- system2(java.path, args = cmd, stdout = TRUE, stderr = TRUE)
  cat(rs, sep = "\n")
  
  if (dir.exists(meta_folder)) {
    cat("✅ Metapatch project successfully created at:\n   ", meta_folder, "\n")
  } else {
    cat("❌ Metapatch project creation did not succeed or folder not found.\n")
  }
}


#### NEW GRAPHAB_CORRIDOR() TO DEAL WITH CHANGING DIRECTORIES FOR METAPATCH ####
# NOTE: Graphab parallelises corridor computation over ALL available cores by
# default. Each worker thread allocates its own distance buffer sized on the
# landscape raster, so on a many-core machine with a large raster the JVM dies
# with "OutOfMemoryError: Java heap space" no matter how large -Xmx is.
# The global "-proc n" flag (which must sit BEFORE --project) caps the number of
# threads and therefore the peak memory. If it still runs out of heap, the
# function automatically retries with fewer threads, down to 1.
graphab_corridor <- function(proj_name, graph, maxcost, format = "raster",
                             cost_conv = FALSE, proj_path = NULL, alloc_ram = NULL,
                             nb_proc = NULL) {

  # Set project path
  if (is.null(proj_path)) proj_path <- getwd()
  if (!dir.exists(proj_path)) stop(proj_path, " does not exist.")

  proj_path <- normalizePath(proj_path, winslash = "/")

  # Full path to XML
  proj_xml <- normalizePath(file.path(proj_path, proj_name, paste0(proj_name, ".xml")),
                            winslash = "/", mustWork = TRUE)

  # Check graph
  graph_file <- file.path(proj_path, proj_name, paste0(graph, "-voronoi.shp"))
  if (!file.exists(graph_file)) stop("Graph file does not exist: ", graph_file)

  if (!is.numeric(maxcost)) stop("'maxcost' must be numeric")
  if (!format %in% c("raster", "vector")) stop("'format' must be 'raster' or 'vector'")

  if (is.null(nb_proc)) nb_proc <- if (exists("procs")) procs else 2
  if (!is.numeric(nb_proc) || nb_proc < 1) stop("'nb_proc' must be a positive number")
  nb_proc <- as.integer(nb_proc)

  java.path <- Sys.which("java")
  path_to_graphab <- normalizePath(file.path(rappdirs::user_data_dir(), "graph4lg_jar", "graphab-2.8.jar"),
                                   winslash = "/")

  # JVM options must precede -jar
  jvm_opts <- c(if (exists("graphab_jvm_quiet")) graphab_jvm_quiet, "-Djava.awt.headless=true")
  if (!is.null(alloc_ram)) {
    if (!is.numeric(alloc_ram)) stop("'alloc_ram' must be numeric")
    jvm_opts <- c(paste0("-Xmx", alloc_ram, "g"), jvm_opts)
  }

  # Two different memory failures both mean "too many worker threads for this maxcost":
  #  - Java heap full:     "java.lang.OutOfMemoryError: Java heap space"
  #  - Windows out of RAM: "There is insufficient memory for the Java Runtime Environment
  #    to continue. Native memory allocation (mmap) failed ..." - the JVM crashes outright
  #    and writes an hs_err_pid*.log. This is what PH (maxcost 5000) hit.
  mem_pattern <- "OutOfMemoryError|insufficient memory for the Java Runtime|Native memory allocation"

  # Graphab prints its progress bar with no line breaks, so real messages end up glued
  # to the end of a progress run ("...: 0.1%Exception in thread ..."). Strip the
  # progress part and keep only lines that explain the failure. This matters because R
  # prints only the first ~1000 characters of an error: pasting Graphab's whole output
  # into stop() showed the startup warnings and loading progress, and cut off the cause.
  failure_lines <- function(out) {
    x <- sub("^.*[0-9]%", "", out)
    x <- trimws(x[nzchar(trimws(x))])
    x <- grep("Exception|Caused by|Error|insufficient memory|Native memory|^at ",
              x, value = TRUE)
    x <- grep("^WARNING", x, value = TRUE, invert = TRUE)
    utils::head(unique(x), 12)
  }

  # Try with nb_proc threads, halving on memory exhaustion until a single thread
  n <- nb_proc
  repeat {
    # "-proc" is a GLOBAL Graphab option: it belongs between the jar and
    # --project, not after the --corridor command.
    cmd <- c(jvm_opts, "-jar", shQuote(path_to_graphab),
             "-proc", n,
             "--project", shQuote(proj_xml),
             "--usegraph", shQuote(graph),
             "--corridor", paste0("maxcost=", maxcost),
             paste0("format=", format))

    t0 <- Sys.time()
    message("Running Graphab corridor for '", graph, "' (maxcost=", maxcost, ") with -proc ", n,
            " - started ", format(t0, "%H:%M"), ", this can take a long time ...")
    res <- suppressWarnings(system2(java.path, args = cmd, stdout = TRUE, stderr = TRUE))
    status <- attr(res, "status")
    if (is.null(status)) status <- 0L

    if (status == 0) break

    why <- failure_lines(res)

    # A JVM crash writes hs_err_pid<N>.log into the working directory; point at it.
    crash_logs <- file.info(list.files(getwd(), pattern = "^hs_err_pid[0-9]+[.]log$",
                                       full.names = TRUE))
    crash_log <- rownames(crash_logs)[crash_logs$mtime >= t0 - 5]
    crash_note <- if (length(crash_log)) paste0("\nJVM crash report: ", crash_log[1]) else ""

    if (any(grepl(mem_pattern, res))) {
      if (n > 1) {
        n <- max(1L, n %/% 2L)
        message("Graphab ran out of memory after ",
                round(difftime(Sys.time(), t0, units = "mins"), 1), " min (",
                if (any(grepl("OutOfMemoryError", res))) "Java heap full" else "Windows out of RAM/swap",
                "). Retrying with -proc ", n, " ...", crash_note)
        next
      }
      stop("Graphab --corridor ran out of memory for '", graph, "' even with a single thread.\n",
           paste(why, collapse = "\n"), crash_note, "\n",
           "Close other memory-heavy programs, lower 'ram' if Windows itself ran out (it is ",
           if (is.null(alloc_ram)) "unset" else paste0(alloc_ram, " GB"),
           ") or raise it if the Java heap filled, coarsen the raster, or lower maxcost (",
           maxcost, ").", call. = FALSE)
    }

    stop("Graphab --corridor failed for '", graph, "' with status ", status, ":\n",
         if (length(why)) paste(why, collapse = "\n") else {
           tail_txt <- trimws(sub("^.*[0-9]%", "", res))
           tail_txt <- grep("^WARNING", tail_txt[nzchar(tail_txt)], value = TRUE, invert = TRUE)
           paste(utils::tail(tail_txt, 5), collapse = "\n")
         },
         crash_note, call. = FALSE)
  }

  message(paste0("A ", format, " file with corridors has been created."))
  invisible(res)
}

#### NEW GRAPHAB_LINK() ####
# NOTE: linkset creation runs the same least-cost path engine as the corridor step
# (org.thema.graphab.links.RasterPathFinder under a ParallelExecutor), so it has the same
# failure mode: Graphab uses ALL logical cores by default and each worker allocates its own
# distance buffer spanning the whole landscape raster. On this machine (28 cores) that
# exhausted Windows' RAM + swap 44 s into AJ's linkset, with the Java heap at ~20 GB, and
# the JVM died with "There is insufficient memory for the Java Runtime Environment to
# continue" (see hs_err_pid*.log). 'nb_proc' caps the workers, and the function retries with
# fewer on any memory failure - same approach as graphab_corridor().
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
    nb_proc = NULL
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
        if (!file.exists(normalizePath(cost, mustWork = FALSE))) {
          stop(paste0(cost, " must be an existing cost surface raster file ('.tif')"))
        }
        # Hand Java an absolute path. Graphab resolves a relative extcost against its own
        # working directory, so "resistance\Resistance_AJ.tif" only works while R's working
        # directory happens to be the run folder.
        extcost <- normalizePath(cost, winslash = "/", mustWork = TRUE)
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
  
  if (is.null(nb_proc)) nb_proc <- if (exists("procs")) procs else 2
  if (!is.numeric(nb_proc) || nb_proc < 1) stop("'nb_proc' must be a positive number")
  nb_proc <- as.integer(nb_proc)

  # JVM options must precede -jar; "-proc" is a GLOBAL Graphab option and must sit between
  # the jar and --project, not after the --linkset command.
  jvm_opts <- c(if (exists("graphab_jvm_quiet")) graphab_jvm_quiet, "-Djava.awt.headless=true")
  if (!is.null(alloc_ram)) {
    if (!inherits(alloc_ram, c("integer", "numeric"))) {
      stop("'alloc_ram' must be a numeric or an integer")
    }
    jvm_opts <- c(paste0("-Xmx", alloc_ram, "g"), jvm_opts)
  }

  link_args <- c("--linkset", paste0("distance=", distance), paste0("name=", name))
  if (topo == "complete") link_args <- c(link_args, "complete")
  if (remcrosspath) link_args <- c(link_args, "remcrosspath")
  if (distance == "cost") {
    link_args <- c(link_args,
                   if (inherits(cost, "data.frame")) vec_cost else paste0("extcost=", extcost))
  }
  if (!is.null(maxcost)) link_args <- c(link_args, paste0("maxcost=", maxcost))

  out_shp <- paste0(proj_path, "/", proj_name, "/", name, "-links.shp")

  # Java heap exhaustion and Windows running out of RAM/swap both mean "too many workers".
  mem_pattern <- "OutOfMemoryError|insufficient memory for the Java Runtime|Native memory allocation"

  # Graphab prints its progress bar without line breaks, so real messages end up glued to
  # the end of a progress run. Strip that and keep only the lines that explain the failure;
  # R prints just the first ~1000 characters of an error, so the cause must come first.
  failure_lines <- function(out) {
    x <- trimws(sub("^.*[0-9]%", "", out))
    x <- x[nzchar(x)]
    x <- grep("Exception|Caused by|Error|insufficient memory|Native memory|^at ", x, value = TRUE)
    utils::head(unique(grep("^WARNING", x, value = TRUE, invert = TRUE)), 12)
  }

  n <- nb_proc
  repeat {
    cmd <- c(jvm_opts, "-jar", shQuote(path_to_graphab),
             "-proc", n,
             "--project", shQuote(proj_end_path),
             link_args)

    t0 <- Sys.time()
    message("Creating linkset '", name, "' with -proc ", n, " - started ",
            format(t0, "%H:%M"), " ...")
    rs <- suppressWarnings(system2(java.path, args = cmd, stdout = TRUE, stderr = TRUE))
    status <- attr(rs, "status"); if (is.null(status)) status <- 0L

    if (status == 0 && file.exists(out_shp)) {
      message("Link set '", name, "' has been created in the project ", proj_name)
      return(invisible(rs))
    }

    why <- failure_lines(rs)
    crash <- file.info(list.files(getwd(), pattern = "^hs_err_pid[0-9]+[.]log$",
                                  full.names = TRUE))
    crash <- rownames(crash)[crash$mtime >= t0 - 5]
    crash_note <- if (length(crash)) paste0("\nJVM crash report: ", crash[1]) else ""

    if (any(grepl(mem_pattern, rs))) {
      if (n > 1) {
        n <- max(1L, n %/% 2L)
        message("Linkset ran out of memory after ",
                round(difftime(Sys.time(), t0, units = "mins"), 1), " min (",
                if (any(grepl("OutOfMemoryError", rs))) "Java heap full" else "Windows out of RAM/swap",
                "). Retrying with -proc ", n, " ...", crash_note)
        next
      }
      stop("Linkset '", name, "' ran out of memory even with a single thread.\n",
           paste(why, collapse = "\n"), crash_note, "\n",
           "Close other memory-heavy programs, lower 'ram' if Windows itself ran out (it is ",
           if (is.null(alloc_ram)) "unset" else paste0(alloc_ram, " GB"),
           ") or raise it if the Java heap filled, coarsen the raster, or lower maxcost (",
           if (is.null(maxcost)) "unset" else maxcost, ").", call. = FALSE)
    }

    if (status != 0) {
      stop("Graphab --linkset failed for '", name, "' with status ", status, ":\n",
           if (length(why)) paste(why, collapse = "\n") else
             paste(utils::tail(trimws(sub("^.*[0-9]%", "", rs)), 5), collapse = "\n"),
           crash_note, call. = FALSE)
    }

    # exit 0 but no shapefile: genuinely no links (threshold too small / resistance too high)
    message("Graphab reported success but no linkset shapefile was written: ", out_shp)
    message("Most likely no links fall within maxcost = ",
            if (is.null(maxcost)) "unset" else maxcost, ".")
    return(invisible(rs))
  }
}

#### GRAPHAB PROJECT ANALYSIS ####
params <- read_csv("params.csv", show_col_types = FALSE)

# ---- The layers are built by part 1; here we only confirm they are on disk ----
layer_files <- unique(c(params$hab_file, params$res_file))
missing_layers <- layer_files[!file.exists(layer_files)]
if (length(missing_layers)) {
  warning("Layer file(s) from params.csv not found - run 1_build_habitat_resistance.R first:\n  ",
          paste(missing_layers, collapse = "\n  "), call. = FALSE)
} else {
  cat("All", length(layer_files), "habitat/resistance layers from params.csv found\n")
}
results <- list()
total_start <- Sys.time()
graphab_jar <- file.path(getwd(), "graphab-2.8.8.jar")

for (i in seq_len(nrow(params))) {
  proj_dir <- normalizePath(getwd())
  
  hab_file <- params$hab_file[i]
  res_file <- params$res_file[i]
  minarea  <- params$minarea[i]
  thr      <- params$thr[i]
  runname <- params$runname[i]
  metapatch <- params$metapatch[i]
  metadist <- params$metadist[i]
  
  # ---- Sanity checks ----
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
  
  cat("\n============================\n")
  cat("▶ Run", i, "of", nrow(params), "\n")
  cat("============================\n")
  
  # Extract habitat code and no-data code from the filename
  hab_code <- sub(".*habcode(\\d+)_.*", "\\1", basename(hab_file))
  nodata_code <- sub(".*nodata(\\d+).*", "\\1", basename(hab_file))   # e.g., "nodata9999" -> 9999
  
  if (is.na(metapatch) || is.na(metadist)) {
    cat("\n--- Running ORIGINAL Graphab code (no metapatch/metadist) ---\n")
    
    proj_name  <- paste0(tools::file_path_sans_ext(basename(hab_file)), "_ma", minarea)
    
    cat("\n--- Creating project:", proj_name, "---\n")
    t_start <- Sys.time()
    
    # ---- Create project ----
    graphab_project(
      proj_name = proj_name,
      proj_path = proj_dir,
      raster    = hab_file,
      habitat   = as.numeric(hab_code),
      minarea   = minarea,
      nodata    = as.numeric(nodata_code),
      con8      = TRUE,
      alloc_ram = ram
    )
    cat("Project created in", round(difftime(Sys.time(), t_start, units = "secs"), 2), "sec\n")
    
    # ---- Check CRS/res/extent ----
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
      next
    }
    
    res_name <- tools::file_path_sans_ext(basename(res_file))  # Get resistance layer name (without extension)
    
    cat("\n--- Minarea:", minarea, "Thr:", thr, "| Resistance:", res_name, "---\n")
    linkset_name <- paste0("ma", minarea, "_t", thr)
    
    # Snapshot existing links.shp before running Graphab (full path)
    proj_root <- file.path(proj_dir, proj_name)
    before_links <- list.files(proj_root, pattern = "links\\.shp$", recursive = TRUE, full.names = TRUE)
    
    # Run graphab_link and capture R errors (if any)
    link_err <- NULL
    t_link_start <- Sys.time()
    tryCatch({
      graphab_link(
        proj_name = proj_name,
        proj_path = proj_dir,
        distance = "cost",
        cost = res_file,
        name = linkset_name,
        remcrosspath = TRUE,
        #topo = "complete",
        maxcost = thr,
        alloc_ram   = ram
      )
    }, error = function(e) {
      link_err <<- e
    })
    
    # After: look for new/expected links.shp
    after_links <- list.files(proj_root, pattern = "links\\.shp$", recursive = TRUE, full.names = TRUE)
    new_links <- setdiff(after_links, before_links)
    
    # Also accept the case where graphab overwrote or used the requested linkset_name
    has_link_named <- any(grepl(linkset_name, after_links, fixed = TRUE))
    
    # Debug output (optional, remove if noisy)
    cat("  before links:", length(before_links), " after links:", length(after_links),
        " new:", length(new_links), " named:", has_link_named, "\n")
    
    # Decide success/failure
    if (!is.null(link_err) || (length(new_links) == 0 && !has_link_named)) {
      cat("⚠️ Linkset creation failed for", res_file, "\n",
          "   Possibly no links were created (resistance too large or threshold too small) or Graphab returned an error.\n")
      # Mark failure so we skip the rest of this resistance raster
      linkset_failed <- TRUE
      break   # exit thr loop; we'll test linkset_failed below and 'next' the res_file
    }
    
    cat("Linkset created in", round(difftime(Sys.time(), t_link_start, units = "secs"), 2), "sec for", linkset_name, "\n")
    
    # # keep links only <= thr
    # if (length(new_links) > 0) {
    #   link_file <- new_links[1]
    # } else {
    #   link_file <- list.files(proj_root, pattern = paste0(linkset_name, ".*links\\.shp$"),
    #                           recursive = TRUE, full.names = TRUE)[1]
    # }
    # 
    # if (!is.na(link_file) && file.exists(link_file)) {
    #   cat("Filtering links in:", link_file, "\n")
    #   
    #   v <- terra::vect(link_file)
    #   
    #   # Filter by threshold
    #   v_filt <- v[v$Dist <= thr, ]
    #   
    #   cat("  Kept", nrow(v_filt), "of", nrow(v), "links (<= ", thr, ")\n")
    #   
    #   # Save filtered shapefile
    #   out_file <- sub("\\.shp$", paste0("_lt", thr, ".shp"), link_file)
    #   terra::writeVector(v_filt, out_file, overwrite = TRUE)
    #   cat("  Saved filtered links to:", out_file, "\n")
    # } else {
    #   cat("⚠️ Could not locate link shapefile for filtering.\n")
    # }
    
    # Graph creation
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
    
    # Corridor creation - skipped when run_corridor = FALSE (set at top of script)
    if (run_corridor) {
      graphab_corridor(
        proj_name = proj_name,
        graph = graph_name,
        maxcost = thr,
        format = "raster",
        proj_path = proj_dir,
        alloc_ram = ram,
        nb_proc   = procs
      )
    } else {
      cat("Skipping corridor computation (run_corridor = FALSE)\n")
    }

    # cleaning patches for futher processing (habomni) - skipped when make_habomni = FALSE
    # (set at top of script), unless the corridor-resistance raster still needs r_clean
    if (make_habomni || (run_corridor && export_corridor)) {
      patch_file <- file.path(proj_dir, proj_name, "patches.tif")
      r_clean <- classify(rast(patch_file), rbind(c(-Inf, 0, NA)))
      r_clean <- classify(r_clean, cbind(-Inf, Inf, 1))
      r_clean <- resample(r_clean, res_rast)
    }

    if (make_habomni) {
      out_dir <- file.path(proj_dir, "habomni")
      if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

      out_file <- file.path(out_dir, paste0(graph_name, ".tif"))

      writeRaster(r_clean, out_file, overwrite = TRUE)

      cat("Clean patches written to:", out_file, "\n")
    } else {
      cat("Skipping clean-patches raster (habomni) - make_habomni = FALSE\n")
    }
    
    # Corridor-resistance raster (resomni) - derived from the corridor output, so it is
    # skipped together with it. Graphab appends the maxcost to the file name and sometimes
    # writes it as "-corridor-3000.0.tif" rather than "-corridor-3000.tif", hence both.
    if (run_corridor && export_corridor) {
      corr_file_base <- file.path(proj_dir, proj_name, paste0(graph_name, "-corridor-", thr))
      corr_file1 <- paste0(corr_file_base, ".tif")
      corr_file2 <- paste0(corr_file_base, ".0.tif")

      if (file.exists(corr_file1)) {
        corr_file <- corr_file1
      } else if (file.exists(corr_file2)) {
        corr_file <- corr_file2
      } else {
        stop("Corridor file not found: neither .tif nor .0.tif exists.")
      }

      corr_clean <- classify(rast(corr_file), rbind(c(-Inf, 0, NA)))
      corr_clean <- resample(corr_clean, r_clean, method = "near")

      combined <- cover(r_clean, corr_clean)
      combined <- resample(combined, res_rast)
      res_new <- mask(res_rast, combined)

      out_dir <- file.path(proj_dir, "resomni")
      if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

      out_file <- file.path(out_dir, paste0(graph_name, "-corridor-", sprintf("%.0f", thr), ".tif"))

      writeRaster(res_new, out_file, overwrite = TRUE)

      cat("Corridor resistance written to:", out_file, "\n")
    } else {
      if (run_corridor) drop_corridor_raster(file.path(proj_dir, proj_name), graph_name) else
        cat("Skipping corridor resistance raster (resomni) - run_corridor = FALSE\n")
    }

    # IIC, PC, NC, MSC metric
    t_metric_start <- Sys.time()
    metric_out <- graphab_metric(
      proj_name = proj_name,
      proj_path = proj_dir,
      graph     = graph_name,
      metric    = "IIC"
    )
    iic_value <- metric_out[[2]]$IIC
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
    
    
    # # Delta PC for nodes
    # #deltaPC creates separate .txt files
    # t_dPCnode_start <- Sys.time()
    # #create dPC for nodes
    # graphab_metric(
    #   proj_name = proj_name,
    #   proj_path = proj_dir,
    #   graph     = graph_name,
    #   metric = "dPC",
    #   dist = thr,
    #   prob = 0.05,
    #   obj = "patch"
    # )
    # cat("dPC nodes calculated in", round(difftime(Sys.time(), t_dPCnode_start, units = "secs"), 2), "sec\n")
    # 
    # #create dPC edges
    # t_dPCedges_start <- Sys.time()
    # graphab_metric(
    #   proj_name = proj_name,
    #   proj_path = proj_dir,
    #   graph     = graph_name,
    #   metric = "dPC",
    #   dist = thr,
    #   prob = 0.05,
    #   obj = "links"
    # )
    # cat("dPC edges calculated in", round(difftime(Sys.time(), t_dPCedges_start, units = "secs"), 2), "sec\n")
    # 
    # Delta IIC for nodes
    #deltaIIC creates separate .txt files
    t_dIICnode_start <- Sys.time()
    #create dPC for nodes
    graphab_metric(
      proj_name = proj_name,
      proj_path = proj_dir,
      graph     = graph_name,
      metric = "dIIC",
      obj = "patch"
    )
    cat("dIIC nodes calculated in", round(difftime(Sys.time(), t_dIICnode_start, units = "secs"), 2), "sec\n")
    
    #create dIICC edges
    t_dIICedges_start <- Sys.time()
    graphab_metric(
      proj_name = proj_name,
      proj_path = proj_dir,
      graph     = graph_name,
      metric = "dIIC",
      obj = "links"
    )
    cat("dIIC edges calculated in", round(difftime(Sys.time(), t_dIICedges_start, units = "secs"), 2), "sec\n")
    
    # When finished:
    results[[length(results) + 1]] <- data.frame(
      raster_file = hab_file,
      cost_file = res_file,
      minarea = minarea,
      thr = thr,
      IIC = iic_value,
      PC = pc_value,
      NC = nc_value,
      MSC = msc_value,
      SLC = slc_value,
      runtime_sec = round(difftime(Sys.time(), t_metric_start, units = "secs"), 2))
    
    results_df <- dplyr::bind_rows(results)
    
    #### Merge dIIC with links/patches file ####
    proj_folders <- normalizePath(list.dirs(proj_dir, full.names = TRUE, recursive = FALSE))
    proj_folders <- proj_folders[grepl(paste0("^", runname, ".*_habcode[0-9]+.*$"), basename(proj_folders))]
    proj_folders <- proj_folders[basename(proj_folders) == proj_name]
    
    for (proj_folder in proj_folders) {
      message("Processing: ", proj_folder)
      
      # read shapefiles
      patches_shp <- vect(file.path(proj_folder, "patches.shp"))
      patches_shp <- patches_shp[patches_shp$Id > 0, ]
      pts <- centroids(patches_shp)
      patch.df <- as.data.frame(patches_shp)
      
      # create output dirs
      out_links_dir <- file.path(proj_dir, "dIIC_links")
      out_patch_dir <- file.path(proj_dir, "dIIC_patch")
      out_node_dir <- file.path(proj_dir, "dIIC_node")
      dir.create(out_links_dir, showWarnings = FALSE)
      dir.create(out_patch_dir, showWarnings = FALSE)
      dir.create(out_node_dir, showWarnings = FALSE)
      
      # locate links shapefiles
      links_shp_files <- list.files(proj_folder, pattern = "*-links.*\\.shp$", full.names = TRUE)
      
      # locate dIIC text files
      links_txt_files <- list.files(proj_folder, pattern = "^delta-dIIC.*links.*\\.txt$", full.names = TRUE)
      patch_txt_files <- list.files(proj_folder, pattern = "^delta-dIIC.*patch.*\\.txt$", full.names = TRUE)
      
      # export_links = FALSE: dIIC is still computed for links (the .txt in the project
      # folder), but the dIIC_links shapefile is not written.
      for (links in if (export_links) links_shp_files else character()) {
        links_base <- sub("-links\\.shp$", "", basename(links))
        links_shp <- vect(links)
        links_df <- as.data.frame(links_shp)
        
        for (txt in links_txt_files) {
          txt_base <- basename(txt)
          
          # match on both minarea (ma) and threshold (thr)
          if (grepl(links_base, txt_base)) {
            message("Processing matching pair: ", links_base, " <-> ", txt_base)
            
            diic_edges <- read_tsv(txt, col_types = cols()) %>%
              filter(Id != "Init") %>%
              mutate(Id = as.character(Id),
                     d_IICCon = as.numeric(d_IIC))
            
            links_df <- links_df %>%
              mutate(Id = as.character(Id)) %>%
              left_join(diic_edges %>% dplyr::select(Id, d_IICCon), by = "Id")
            
            # ensure the column is actually attached
            out_links <- links_shp
            out_links$d_IICCon <- links_df$d_IICCon

            # least-cost PATH version: the same geometry as <linkset>-links.shp (sinuous
            # pathways along the resistance surface), with d_IICCon added to its attributes
            if (export_path_links) {
              path_dir <- file.path(proj_dir, "dIIC_links_path")
              dir.create(path_dir, showWarnings = FALSE)
              path_name <- gsub("[^A-Za-z0-9_]", "_", tools::file_path_sans_ext(basename(txt)))
              path_file <- file.path(path_dir, paste0(path_name, ".shp"))
              writeVector(out_links, path_file, overwrite = TRUE)
              message("Saved least-cost path links with d_IICCon: ", path_file)
            }

            # replace the least-cost path geometry with a straight segment
            # between the two patch centroids (the dIIC_node points)
            out_links <- straight_links(out_links, pts)
            
            # verify before writing
            if (!"d_IICCon" %in% names(out_links)) {
              stop("Failed to attach d_IICCon to shapefile ", basename(links))
            }
            
            base_name <- tools::file_path_sans_ext(basename(txt))
            base_name <- gsub("[^A-Za-z0-9_]", "_", base_name)
            
            out_file <- file.path(out_links_dir, paste0(base_name, ".shp"))
            writeVector(out_links, out_file, overwrite = TRUE)
            message("✅ Saved links shapefile with d_IICCon: ", out_file)
          }
        }
      }
      
      # --- process patches ---
      for (txt in patch_txt_files) {
        diic_tbl <- read_delim(txt, delim = "\t", trim_ws = TRUE, show_col_types = FALSE) %>%
          filter(Id != "Init") %>%
          mutate(Id = as.integer(Id)) %>%
          dplyr::select(Id, d_IIC)
        
        out_attr <- left_join(patch.df, diic_tbl, by = "Id")
        
        out_patches <- patches_shp
        out_patches$dIIC <- out_attr$d_IIC
        
        out_file <- file.path(out_patch_dir,
                              paste0(tools::file_path_sans_ext(basename(txt)), ".shp"))
        out_file <- normalizePath(out_file, mustWork = FALSE)
        
        if (nrow(out_patches) > 0) {
          terra::writeVector(out_patches, out_file, overwrite = TRUE)
          message("Saved patches shapefile: ", out_file)
        } else {
          message("Skipped (no patches): ", txt)
        }
        
        pts$dIIC <- out_attr$d_IIC[match(pts$Id, out_attr$Id)]
        out_file <- file.path(out_node_dir,
                              paste0(tools::file_path_sans_ext(basename(txt)), ".shp"))
        out_file <- normalizePath(out_file, mustWork = FALSE)
        
        if (nrow(pts) > 0) {
          terra::writeVector(pts, out_file, overwrite = TRUE)
          message("Saved nodes shapefile: ", out_file)
        } else {
          message("Skipped (no nodes): ", txt)
        }
      }
    }
  }
  else {
    cat("\n--- Running METAPATCH Graphab code (metapatch + metadist provided) ---\n")
    
    proj_name <- paste0(tools::file_path_sans_ext(basename(hab_file)), "_mp", metapatch)
    cat("\n--- Creating project:", proj_name, "---\n")
    
    t_start <- Sys.time()
    graphab_project(
      proj_name = proj_name,
      proj_path = proj_dir,
      raster    = hab_file,  # Habitat file path
      habitat   = as.numeric(hab_code),  # Habitat code
      minarea   = metapatch,
      nodata    = as.numeric(nodata_code),  # No-data code
      con8      = TRUE,
      alloc_ram = ram
    )
    cat("Project created in", round(difftime(Sys.time(), t_start, units = "secs"), 2), "sec\n")
    
    # Loop through resistance layers and thresholds
    res_name <- tools::file_path_sans_ext(basename(res_file))  # Get resistance layer name (without extension)
    
    
    # Check resolution/CRS/extent match
    hab_rast <- terra::rast(hab_file)
    res_rast <- terra::rast(res_file)
    #res_rast <- terra::resample(res_rast, hab_rast, method = "near")
    res_match  <- all(terra::res(hab_rast) == terra::res(res_rast))
    #crs_match  <- terra::same.crs(hab_rast, res_rast)
    crs_match <- terra::compareGeom(hab_rast, terra::rast(res_rast), crs = TRUE)
    ext_match  <- terra::ext(hab_rast) == terra::ext(res_rast)
    
    if (!res_match || !crs_match || !ext_match) {
      cat("Skipping:", res_file, "- mismatch in",
          if (!res_match) "resolution" else "",
          if (!crs_match) "CRS" else "",
          if (!ext_match) "extent", "\n")
      next  # Skip to next res_file
    }
    
    
    linkset_failed <- FALSE
    
    cat("\n--- metapatch:", metapatch, "metadist:", metadist, "| Resistance:", res_name, "---\n")
    linkset_name <- paste0("mp", metapatch, "_md", metadist)
    
    # Snapshot existing links.shp before running Graphab (full path)
    proj_root <- file.path(proj_dir, proj_name)
    before_links <- list.files(proj_root, pattern = "links\\.shp$", recursive = TRUE, full.names = TRUE)
    
    # Run graphab_link and capture R errors (if any)
    link_err <- NULL
    t_link_start <- Sys.time()
    tryCatch({
      graphab_link(
        proj_name = proj_name,
        proj_path = proj_dir,
        distance = "cost",
        cost = res_file,
        name = linkset_name,
        maxcost = metadist,
        remcrosspath = TRUE,
        alloc_ram = ram
      )
    }, error = function(e) {
      link_err <<- e
    })
    
    # After: look for new/expected links.shp
    after_links <- list.files(proj_root, pattern = "links\\.shp$", recursive = TRUE, full.names = TRUE)
    new_links <- setdiff(after_links, before_links)
    
    # Also accept the case where graphab overwrote or used the requested linkset_name
    has_link_named <- any(grepl(linkset_name, after_links, fixed = TRUE))
    
    # Debug output (optional, remove if noisy)
    cat("  before links:", length(before_links), " after links:", length(after_links),
        " new:", length(new_links), " named:", has_link_named, "\n")
    
    # Decide success/failure
    if (!is.null(link_err) || (length(new_links) == 0 && !has_link_named)) {
      cat("⚠️ Linkset creation failed for", res_file, "\n",
          "   Possibly no links were created (resistance too large or threshold too small) or Graphab returned an error.\n")
      # Mark failure so we skip the rest of this resistance raster
      linkset_failed <- TRUE
      break   # exit thr loop; we'll test linkset_failed below and 'next' the res_file
    }
    
    cat("Linkset created in", round(difftime(Sys.time(), t_link_start, units = "secs"), 2), "sec for", linkset_name, "\n")
    
    graph_name <- paste0("mp", metapatch, "_md", metadist)
    
    graphab_graph(
      proj_name = proj_name,
      proj_path = proj_dir,
      linkset   = linkset_name,
      thr       = metadist,
      name      = graph_name,
      alloc_ram = ram
    )
    
    # running metapatch project
    mincapa <- minarea * 10000
    graphab_metapatch(proj_name, graph_name, mincapa)
    
    # Update global variables
    nproj_name <- paste0(proj_name, "-", graph_name)
    #nproj_dir  <- file.path(proj_dir, proj_name)
    nproj_dir <- normalizePath(file.path(proj_dir, proj_name), winslash = "/", mustWork = TRUE)
    # proj_place <- file.path(nproj_dir, nproj_name)
    #proj_name <- "metatest_metanew_habcode1_nodata255_minarea2-metatest_metanew_habcode1_nodata255_newresclean_minarea2_metadist89_graph"
    
    cat("\n--- Minarea:", minarea, "Thr:", thr, "| Resistance:", res_name, "---\n")
    linkset_name <- paste0("mp", metapatch, "_md", metadist, "_ma", minarea, "_t", thr)
    
    # Snapshot existing links.shp before running Graphab (full path)
    proj_root <- file.path(proj_dir, proj_name, nproj_name)
    before_links <- list.files(proj_root, pattern = "links\\.shp$", recursive = TRUE, full.names = TRUE)
    
    # Run graphab_link and capture R errors (if any)
    link_err <- NULL
    t_link_start <- Sys.time()
    tryCatch({
      graphab_link(
        proj_name = nproj_name,
        proj_path = nproj_dir,
        distance = "cost",
        cost = res_file,
        name  = linkset_name,
        maxcost = thr,
        remcrosspath = TRUE,
        alloc_ram = ram
      )
    }, error = function(e) {
      link_err <<- e
    })
    
    # After: look for new/expected links.shp
    after_links <- list.files(proj_root, pattern = "links\\.shp$", recursive = TRUE, full.names = TRUE)
    new_links <- setdiff(after_links, before_links)
    
    # Also accept the case where graphab overwrote or used the requested linkset_name
    has_link_named <- any(grepl(linkset_name, after_links, fixed = TRUE))
    
    # Debug output (optional, remove if noisy)
    cat("  before links:", length(before_links), " after links:", length(after_links),
        " new:", length(new_links), " named:", has_link_named, "\n")
    
    # Decide success/failure
    if (!is.null(link_err) || (length(new_links) == 0 && !has_link_named)) {
      cat("⚠️ Linkset creation failed for", res_file, "\n",
          "   Possibly no links were created (resistance too large or threshold too small) or Graphab returned an error.\n")
      # Mark failure so we skip the rest of this resistance raster
      linkset_failed <- TRUE
      break   # exit thr loop; we'll test linkset_failed below and 'next' the res_file
    }
    
    cat("Linkset created in", round(difftime(Sys.time(), t_link_start, units = "secs"), 2), "sec for", linkset_name, "\n")
    
    # # keep links only <= thr
    # if (length(new_links) > 0) {
    #   link_file <- new_links[1]
    # } else {
    #   link_file <- list.files(proj_root, pattern = paste0(linkset_name, ".*links\\.shp$"),
    #                           recursive = TRUE, full.names = TRUE)[1]
    # }
    # 
    # if (!is.na(link_file) && file.exists(link_file)) {
    #   cat("Filtering links in:", link_file, "\n")
    #   
    #   v <- terra::vect(link_file)
    #   
    #   # Filter by threshold
    #   v_filt <- v[v$Dist <= thr, ]
    #   
    #   cat("  Kept", nrow(v_filt), "of", nrow(v), "links (<= ", thr, ")\n")
    #   
    #   # Save filtered shapefile
    #   out_file <- sub("\\.shp$", paste0("_lt", thr, ".shp"), link_file)
    #   terra::writeVector(v_filt, out_file, overwrite = TRUE)
    #   cat("  Saved filtered links to:", out_file, "\n")
    # } else {
    #   cat("⚠️ Could not locate link shapefile for filtering.\n")
    # }
    # 
    # ---- Graph creation (only runs if linkset created) ----
    graph_name <- paste0("mp", metapatch, "_md", metadist, "_ma", minarea, "_t", thr)
    
    t_graph_start <- Sys.time()
    graphab_graph(
      proj_name = nproj_name,
      proj_path = nproj_dir,
      linkset   = linkset_name,
      thr       = thr,
      name      = graph_name,
      alloc_ram = ram
    )
    cat("Graph created in", round(difftime(Sys.time(), t_graph_start, units = "secs"), 2), "sec\n")
    
    # Corridor creation - skipped when run_corridor = FALSE (set at top of script)
    if (run_corridor) {
      graphab_corridor(
        proj_name = nproj_name,
        proj_path = nproj_dir,
        graph = graph_name,
        maxcost = thr,
        format = "raster",
        alloc_ram = ram,
        nb_proc   = procs
      )
    } else {
      cat("Skipping corridor computation (run_corridor = FALSE)\n")
    }

    # cleaning patches for futher processing (habomni) - skipped when make_habomni = FALSE
    # (set at top of script), unless the corridor-resistance raster still needs r_clean
    if (make_habomni || (run_corridor && export_corridor)) {
      patch_file <- file.path(proj_root, "patches.tif")
      r_clean <- classify(rast(patch_file), rbind(c(-Inf, 0, NA)))
      r_clean <- classify(r_clean, cbind(-Inf, Inf, 1))
      r_clean <- resample(r_clean, res_rast)
    }

    if (make_habomni) {
      out_dir <- file.path(proj_dir, "habomni")
      if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

      out_file <- file.path(out_dir, paste0("mp", metapatch, "_md", metadist, "_ma", minarea, "_t", thr, ".tif"))
      writeRaster(r_clean, out_file, overwrite = TRUE)

      cat("Clean patches written to:", out_file, "\n")
    } else {
      cat("Skipping clean-patches raster (habomni) - make_habomni = FALSE\n")
    }
    
    # Corridor-resistance raster (resomni) - derived from the corridor output, so it is
    # skipped together with it.
    if (run_corridor && export_corridor) {
      corr_file_base <- file.path(nproj_dir, nproj_name, paste0(graph_name, "-corridor-", thr))
      corr_file1 <- paste0(corr_file_base, ".tif")
      corr_file2 <- paste0(corr_file_base, ".0.tif")

      if (file.exists(corr_file1)) {
        corr_file <- corr_file1
      } else if (file.exists(corr_file2)) {
        corr_file <- corr_file2
      } else {
        stop("Corridor file not found: neither .tif nor .0.tif exists.")
      }

      corr_clean <- classify(rast(corr_file), rbind(c(-Inf, 0, NA)))
      corr_clean <- resample(corr_clean, r_clean, method = "near")

      combined <- cover(r_clean, corr_clean)
      combined <- resample(combined, res_rast)
      res_new <- mask(res_rast, combined)

      out_dir <- file.path(proj_dir, "resomni")
      if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

      out_file <- file.path(out_dir, paste0("mp", metapatch, "_md", metadist, "_ma", minarea, "-corridor-", thr, ".tif"))
      writeRaster(res_new, out_file, overwrite = TRUE)

      cat("Corridor resistance written to:", out_file, "\n")
    } else {
      if (run_corridor) drop_corridor_raster(file.path(nproj_dir, nproj_name), graph_name) else
        cat("Skipping corridor resistance raster (resomni) - run_corridor = FALSE\n")
    }

    # IIC, PC, NC, MSC metric
    t_metric_start <- Sys.time()
    metric_out <- graphab_metric(
      proj_name = nproj_name,
      proj_path = nproj_dir,
      graph     = graph_name,
      metric    = "IIC",
      alloc_ram = ram
    )
    iic_value <- metric_out[[2]]$IIC
    cat("IIC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")
    
    metric_out <- graphab_metric(
      proj_name = nproj_name,
      proj_path = nproj_dir,
      graph     = graph_name,
      metric    = "PC",
      dist = thr,
      prob = 0.05,
      alloc_ram = ram
    )
    pc_value <- metric_out[[2]]$PC
    cat("PC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")
    
    metric_out <- graphab_metric(
      proj_name = nproj_name,
      proj_path = nproj_dir,
      graph     = graph_name,
      metric    = "NC",
      alloc_ram = ram
    )
    nc_value <- metric_out[[2]]$NC
    cat("NC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")
    
    metric_out <- graphab_metric(
      proj_name = nproj_name,
      proj_path = nproj_dir,
      graph     = graph_name,
      metric    = "MSC",
      alloc_ram = ram
    )
    msc_value <- metric_out[[2]]$MSC
    cat("MSC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")
    
    metric_out <- graphab_metric(
      proj_name = nproj_name,
      proj_path = nproj_dir,
      graph     = graph_name,
      metric    = "SLC"
    )
    slc_value <- metric_out[[2]]$SLC
    cat("SLC calculated in", round(difftime(Sys.time(), t_metric_start, units = "secs"), 2), "sec\n")
    
    # # Delta PC for nodes
    # #deltaPC creates separate .txt files
    # t_dPCnode_start <- Sys.time()
    # #create dPC for nodes
    # graphab_metric(
    #   proj_name = nproj_name,
    #   proj_path = nproj_dir,
    #   graph     = graph_name,
    #   metric = "dPC",
    #   dist = t,
    #   prob = 0.05,
    #   obj = "patch"
    # )
    # cat("dPC nodes calculated in", round(difftime(Sys.time(), t_dPCnode_start, units = "secs"), 2), "sec\n")
    # 
    # #create dPC edges
    # t_dPCedges_start <- Sys.time()
    # graphab_metric(
    #   proj_name = nproj_name,
    #   proj_path = nproj_dir,
    #   graph     = graph_name,
    #   metric = "dPC",
    #   dist = t,
    #   prob = 0.05,
    #   obj = "links"
    # )
    # cat("dPC edges calculated in", round(difftime(Sys.time(), t_dPCedges_start, units = "secs"), 2), "sec\n")
    # 
    # Delta IIC for nodes
    #deltaIIC creates separate .txt files
    t_dIICnode_start <- Sys.time()
    #for nodes
    graphab_metric(
      proj_name = nproj_name,
      proj_path = nproj_dir,
      graph     = graph_name,
      metric = "dIIC",
      obj = "patch",
      alloc_ram = ram
    )
    cat("dIIC nodes calculated in", round(difftime(Sys.time(), t_dIICnode_start, units = "secs"), 2), "sec\n")
    
    #edges
    t_dIICedges_start <- Sys.time()
    graphab_metric(
      proj_name = nproj_name,
      proj_path = nproj_dir,
      graph     = graph_name,
      metric = "dIIC",
      obj = "links",
      alloc_ram = ram
    )
    cat("dIIC edges calculated in", round(difftime(Sys.time(), t_dIICedges_start, units = "secs"), 2), "sec\n")
    
    
    # Store results
    results[[length(results) + 1]] <- data.frame(
      raster_file = hab_file,
      cost_file   = res_file,
      minarea     = minarea,
      thr         = thr,
      metapatch = metapatch,
      metadist = metadist,
      IIC = iic_value,
      PC = pc_value,
      NC = nc_value,
      MSC = msc_value,
      SLC = slc_value,
      runtime_sec = round(difftime(Sys.time(), t_link_start, units = "secs"), 2))
    
    results_df <- dplyr::bind_rows(results)
    
    #### Merge dIIC with links/patches file ####
    proj_folders <- list.dirs(proj_dir, full.names = TRUE, recursive = FALSE)
    proj_folders <- proj_folders[grepl(paste0("^", runname, ".*_habcode[0-9]+.*$"), basename(proj_folders))]
    proj_folders <- proj_folders[basename(proj_folders) == proj_name]
    
    for (proj_folder in proj_folders) {
      message("Processing: ", proj_folder)
      nproj_folder <- list.dirs(proj_folder, full.names = TRUE, recursive = FALSE)
      message("Processing: ", nproj_folder)
      
      # read shapefiles
      patches_shp <- vect(file.path(nproj_folder, "patches.shp"))
      patches_shp <- patches_shp[patches_shp$Id > 0, ]
      pts <- centroids(patches_shp)
      patch.df <- as.data.frame(patches_shp)
      
      # create output dirs
      out_links_dir <- file.path(proj_dir, "dIIC_links")
      out_patch_dir <- file.path(proj_dir, "dIIC_patch")
      out_node_dir <- file.path(proj_dir, "dIIC_node")
      dir.create(out_links_dir, showWarnings = FALSE)
      dir.create(out_patch_dir, showWarnings = FALSE)
      dir.create(out_node_dir, showWarnings = FALSE)
      
      # locate links shapefiles
      links_shp_files <- list.files(nproj_folder, pattern = "*-links.*\\.shp$", full.names = TRUE)
      
      # locate dIIC text files
      links_txt_files <- list.files(nproj_folder, pattern = "^delta-dIIC.*links.*\\.txt$", full.names = TRUE)
      patch_txt_files <- list.files(nproj_folder, pattern = "^delta-dIIC.*patch.*\\.txt$", full.names = TRUE)
      
      # export_links = FALSE: dIIC is still computed for links (the .txt in the project
      # folder), but the dIIC_links shapefile is not written.
      for (links in if (export_links) links_shp_files else character()) {
        links_base <- sub("-links\\.shp$", "", basename(links))
        links_key  <- sub("^(.*_)?(ma[0-9]+_).*", "\\2", links_base)
        links_shp <- vect(links)
        links_df <- as.data.frame(links_shp)
        
        for (txt in links_txt_files) {
          txt_base <- basename(txt)
          txt_key  <- sub("^(.*_)?(ma[0-9]+_).*", "\\2", txt_base)
          
          # match on both minarea (ma) and threshold (thr)
          if (grepl(links_key, txt_base)) {
            message("Processing matching pair: ", links_base, " <-> ", txt_base)
            
            diic_edges <- read_tsv(txt, col_types = cols()) %>%
              filter(Id != "Init") %>%
              mutate(Id = as.character(Id),
                     d_IICCon = as.numeric(d_IIC))
            
            links_df <- links_df %>%
              mutate(Id = as.character(Id)) %>%
              left_join(diic_edges %>% dplyr::select(Id, d_IICCon), by = "Id")
            
            # ensure the column is actually attached
            out_links <- links_shp
            out_links$d_IICCon <- links_df$d_IICCon

            # least-cost PATH version: the same geometry as <linkset>-links.shp (sinuous
            # pathways along the resistance surface), with d_IICCon added to its attributes
            if (export_path_links) {
              path_dir <- file.path(proj_dir, "dIIC_links_path")
              dir.create(path_dir, showWarnings = FALSE)
              path_name <- gsub("[^A-Za-z0-9_]", "_", tools::file_path_sans_ext(basename(txt)))
              path_file <- file.path(path_dir, paste0(path_name, ".shp"))
              writeVector(out_links, path_file, overwrite = TRUE)
              message("Saved least-cost path links with d_IICCon: ", path_file)
            }

            # replace the least-cost path geometry with a straight segment
            # between the two patch centroids (the dIIC_node points)
            out_links <- straight_links(out_links, pts)
            
            # verify before writing
            if (!"d_IICCon" %in% names(out_links)) {
              stop("Failed to attach d_IICCon to shapefile ", basename(links))
            }
            
            base_name <- tools::file_path_sans_ext(basename(txt))
            base_name <- gsub("[^A-Za-z0-9_]", "_", base_name)
            
            out_file <- file.path(out_links_dir, paste0(base_name, ".shp"))
            writeVector(out_links, out_file, overwrite = TRUE)
            message("✅ Saved links shapefile with d_IICCon: ", out_file)
          }
        }
      }
      
      # --- process patches ---
      for (txt in patch_txt_files) {
        diic_tbl <- read_delim(txt, delim = "\t", trim_ws = TRUE, show_col_types = FALSE) %>%
          filter(Id != "Init") %>%
          mutate(Id = as.integer(Id)) %>%
          dplyr::select(Id, d_IIC)
        
        out_attr <- left_join(patch.df, diic_tbl, by = "Id")
        
        out_patches <- patches_shp
        out_patches$dIIC <- out_attr$dIIC
        
        out_file <- file.path(out_patch_dir,
                              paste0(tools::file_path_sans_ext(basename(txt)), ".shp"))
        out_file <- normalizePath(out_file, mustWork = FALSE)
        
        if (nrow(out_patches) > 0) {
          terra::writeVector(out_patches, out_file, overwrite = TRUE)
          message("Saved patches shapefile: ", out_file)
        } else {
          message("Skipped (no patches): ", txt)
        }
        
        pts$dIIC <- out_attr$d_IIC[match(pts$Id, out_attr$Id)]
        out_file <- file.path(out_node_dir,
                              paste0(tools::file_path_sans_ext(basename(txt)), ".shp"))
        out_file <- normalizePath(out_file, mustWork = FALSE)
        
        if (nrow(pts) > 0) {
          terra::writeVector(pts, out_file, overwrite = TRUE)
          message("Saved nodes shapefile: ", out_file)
        } else {
          message("Skipped (no nodes): ", txt)
        }
      }
    }
  }
  write.csv(results_df, "graphab_results_summary.csv", row.names = FALSE)
  total_end <- Sys.time()
  cat("\n=== Total runtime:",
      round(difftime(total_end, total_start, units = "mins"), 2),
      "minutes ===\n")  
}















  
