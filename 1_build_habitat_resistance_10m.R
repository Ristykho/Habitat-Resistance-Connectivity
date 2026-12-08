#### PART 1 OF 2: BUILD THE HABITAT AND RESISTANCE LAYERS ####
# Reads the LULC raster and the Habitat / Resistance workbook, optionally resamples to a new
# resolution (target_res), and writes one habitat and one resistance raster per species:
#     ./habitat/<code>_habcode1_nodata9999.tif
#     ./resistance/Resistance_<code>.tif
# Only the species listed in params.csv (column runname) are built.
#
# Run this first. Part 2 ("2_graphab_connectivity.R") reads these files and does everything
# else (Graphab projects, linksets, graphs, metrics, dIIC, exports). Re-run part 1 only when
# the LULC raster, the workbook, the resolution or the resistance scaling changes.

library(terra)
library(readxl)
library(readr)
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


#### STAGE 1 SETTINGS: build the habitat and resistance layers ####
# Rebuild the per-species habitat and resistance rasters from the spreadsheet. This is the R replacement for the ArcPy/arcpy.sa script; it uses
# terra instead, so no ArcGIS licence or Spatial Analyst extension is needed.
#
# Outputs go into subfolders of the working directory, which is where params.csv already
# points (habitat\<code>_habcode1_nodata9999.tif, resistance\Resistance_<code>.tif):
#     ./habitat/<code>_habcode1_nodata9999.tif
#     ./resistance/Resistance_<code>.tif
#
# (To skip building and reuse the files on disk, just do not run this script.)

lulc_file      <- "LULC_20Classes.tif"
xlsx_file      <- "Habitat and Resistance Layer.xlsx"
habitat_dir    <- "habitat"
resistance_dir <- "resistance"

# The workbook has one tab per layer type, each with the same shape (title row, species
# header row, one row per landclass, trailing "Reference" row):
#   "Resistance"  resistance value per landclass per species, used exactly as given
#   "Habitat"     explicit 0/1 per landclass per species (1 = habitat)
# Habitat is read from its own tab rather than derived from "resistance == 1", so the two
# can diverge without touching this script. Sheets are matched ignoring surrounding
# whitespace, because the tab names carry a trailing space.
# Cells whose landclass is absent from the table become NoData.
resistance_sheet <- "Resistance"
habitat_sheet    <- "Habitat"
nodata_val       <- 9999

# --- Output resolution -------------------------------------------------------------------
# The LULC raster is resampled ONCE to a square grid of target_res x target_res metres, and
# BOTH the habitat and the resistance rasters are written on that same grid, so Graphab sees
# matching extent / cell size / CRS. Set target_res <- NULL to keep the LULC raster's own
# resolution (2 m for LULC_20Classes.tif).
target_res <- 10

# How LULC classes are carried to the new grid. "near" takes the class at the cell centre
# (fast, keeps exact class codes, but thin features such as 2 m roads can drop out or be
# widened). "mode" takes the most frequent class under the new cell (smooths thin features
# away). Both only ever produce classes that exist in the original raster.
resample_method <- "near"

# Resistance values on the sheet are per metre. With TRUE they are multiplied by the cell size
# of the output grid (target_res, or the LULC resolution when target_res is NULL), giving the
# cost of crossing one cell: 1.5 x 4 m = 6, 7.5 x 4 m = 30. Resistance_*.tif is stored as an
# integer, so a product that is not whole (e.g. 1.5 x 3 m = 4.5) is rounded with a warning.
# Habitat rasters are 0/1 flags and are never scaled.
scale_resistance_by_res <- TRUE

#### BUILD HABITAT AND RESISTANCE LAYERS FROM THE SPREADSHEET ####
# R/terra replacement for the ArcPy script. Reads the first sheet of the Habitat and
# Resistance workbook and reclassifies the LULC raster once per species, writing:
#   <resistance_dir>/Resistance_<code>.tif          resistance values from the sheet
#   <habitat_dir>/<code>_habcode1_nodata9999.tif    1 = habitat, 0 = non-habitat
#
# Both are written on ONE shared grid. By default that is the LULC grid itself; with
# target_res set, the LULC raster is first resampled to target_res x target_res metres and
# both outputs are built from that, so extent, cell size and CRS always match. Resistance is
# optionally multiplied by the cell size (scale_resistance_by_res).
# NoData is written as 9999 in 16-bit unsigned files, matching the ArcPy output.
#
# The workbook carries one tab per layer type - "Resistance" and "Habitat" - and both share
# the same layout:
#   row 1  title row ("ID", "Landclass", ...)
#   row 2  header row: species names, e.g. "Acridotheres javanicus (AJ)" - the code in
#          brackets is used for the file names
#   row 3+ one row per landclass: column 1 = class ID, column 2 = name, 3+ = the value for
#          each species (resistance on one tab, 0/1 habitat flag on the other)
#   last   a "Reference" row, skipped because its ID is not numeric
# The two tabs are cross-checked: they must list the same species and the same landclasses,
# and the habitat tab must hold only 0 or 1. Habitat is taken straight from its tab, NOT
# derived from "resistance == 1", so the two can diverge freely.
build_habitat_resistance <- function(lulc_path, xlsx_path,
                                     hab_dir, res_dir,
                                     nodata = 9999,
                                     res_sheet = "Resistance", hab_sheet = "Habitat",
                                     codes = NULL,
                                     target_res = NULL, resample_method = "near",
                                     scale_by_res = FALSE) {

  if (!file.exists(lulc_path)) stop("LULC raster not found: ", lulc_path)
  if (!file.exists(xlsx_path)) stop("Spreadsheet not found: ", xlsx_path)

  dir.create(hab_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

  # --- locate the two tabs, ignoring surrounding whitespace in the tab names ---
  sheets <- readxl::excel_sheets(xlsx_path)
  pick <- function(want) {
    hit <- which(tolower(trimws(sheets)) == tolower(trimws(want)))
    if (!length(hit)) {
      stop("Sheet '", want, "' not found in ", basename(xlsx_path),
           ". Available: ", paste(sheets, collapse = " | "))
    }
    sheets[hit[1]]
  }
  res_sheet_name <- pick(res_sheet)
  hab_sheet_name <- pick(hab_sheet)
  message("Reading sheets: '", res_sheet_name, "' (resistance) and '",
          hab_sheet_name, "' (habitat)")

  # --- read one tab into ids / species codes / value matrix ---
  read_tab <- function(sheet) {
    raw <- readxl::read_excel(xlsx_path, sheet = sheet, col_names = FALSE,
                              .name_repair = "minimal")

    # species columns: everything from column 3 on that has a header in row 2
    hdr <- as.character(unlist(raw[2, ], use.names = FALSE))
    cols <- which(!is.na(hdr)); cols <- cols[cols >= 3]
    if (!length(cols)) stop("No species columns found in row 2 of sheet '", sheet, "'")
    code <- trimws(sub("\\)\\s*$", "", sub(".*\\(", "", hdr[cols])))
    if (anyDuplicated(code)) stop("Duplicate species codes in sheet '", sheet, "': ",
                                  paste(code[duplicated(code)], collapse = ", "))

    # landclass IDs: numeric rows only (drops the title and trailing "Reference" rows)
    ids_all <- suppressWarnings(as.numeric(as.character(unlist(raw[, 1], use.names = FALSE))))
    keep <- !is.na(ids_all)
    ids <- as.integer(ids_all[keep])
    if (!length(ids)) stop("No numeric landclass IDs in column 1 of sheet '", sheet, "'")
    if (anyDuplicated(ids)) stop("Duplicate landclass IDs in sheet '", sheet, "': ",
                                 paste(ids[duplicated(ids)], collapse = ", "))

    m <- vapply(cols, function(j) suppressWarnings(as.numeric(as.character(
           unlist(raw[, j], use.names = FALSE))))[keep], numeric(length(ids)))
    m <- matrix(m, nrow = length(ids), dimnames = list(NULL, code))
    list(ids = ids, codes = code, m = m, sheet = sheet)
  }

  R <- read_tab(res_sheet_name)
  H <- read_tab(hab_sheet_name)

  # --- the two tabs must describe the same species and the same landclasses ---
  if (!identical(sort(R$codes), sort(H$codes))) {
    stop("The '", R$sheet, "' and '", H$sheet, "' tabs list different species.\n",
         "  only in ", R$sheet, ": ", paste(setdiff(R$codes, H$codes), collapse = ", "), "\n",
         "  only in ", H$sheet, ": ", paste(setdiff(H$codes, R$codes), collapse = ", "))
  }
  if (!identical(sort(R$ids), sort(H$ids))) {
    stop("The '", R$sheet, "' and '", H$sheet, "' tabs list different landclasses.\n",
         "  only in ", R$sheet, ": ", paste(setdiff(R$ids, H$ids), collapse = ", "), "\n",
         "  only in ", H$sheet, ": ", paste(setdiff(H$ids, R$ids), collapse = ", "))
  }
  # align the habitat tab onto the resistance tab's row/column order
  H$m <- H$m[match(R$ids, H$ids), match(R$codes, H$codes), drop = FALSE]

  sp_code <- R$codes
  ids <- R$ids
  message("Species in workbook: ", paste(sp_code, collapse = ", "))

  lulc <- terra::rast(lulc_path)

  # --- optional change of resolution: one shared grid for habitat AND resistance ---
  native_res <- terra::res(lulc)
  if (!is.null(target_res)) {
    if (!is.numeric(target_res) || length(target_res) != 1 || target_res <= 0) {
      stop("' target_res' must be one positive number (metres) or NULL")
    }
    if (!resample_method %in% c("near", "mode")) {
      stop("'resample_method' must be \"near\" or \"mode\"")
    }
    if (!isTRUE(all.equal(native_res, rep(target_res, 2)))) {
      message("Resampling LULC from ", native_res[1], " x ", native_res[2], " m to ",
              target_res, " x ", target_res, " m (", resample_method, ") ...")
      # Exactly target_res cells, anchored at the top-left corner of the LULC raster. The
      # extent grows to the next whole cell (at most one cell) instead of letting terra stretch
      # the cell size to fit - the native cells are ~1.99987 m, not exactly 2 m.
      e  <- terra::ext(lulc)
      nc <- ceiling((e$xmax - e$xmin) / target_res - 1e-9)
      nr <- ceiling((e$ymax - e$ymin) / target_res - 1e-9)
      template <- terra::rast(xmin = e$xmin, xmax = e$xmin + nc * target_res,
                              ymax = e$ymax, ymin = e$ymax - nr * target_res,
                              resolution = target_res, crs = terra::crs(lulc))
      lulc <- terra::resample(lulc, template, method = resample_method)
    } else {
      message("LULC is already ", target_res, " x ", target_res, " m - no resampling needed")
    }
  }
  cell_m <- terra::res(lulc)[1]
  res_mult <- if (scale_by_res) cell_m else 1
  message("Output grid: ", cell_m, " x ", terra::res(lulc)[2], " m, ", terra::ncol(lulc), " x ",
          terra::nrow(lulc), " cells; resistance multiplier = ", res_mult)

  rv <- terra::unique(lulc)[, 1]
  rv <- sort(rv[!is.na(rv)])

  # Same guard as the ArcPy script: every class present in the raster must be in the table,
  # otherwise those cells would silently become NoData in every output.
  missing <- setdiff(rv, ids)
  if (length(missing)) {
    stop("Landclasses present in the raster but missing from the sheet: ",
         paste(missing, collapse = ", "))
  }
  extra <- setdiff(ids, rv)
  if (length(extra)) {
    message("Note: sheet rows not present in the raster (ignored): ",
            paste(extra, collapse = ", "))
  }

  if (!is.null(codes)) {
    unknown <- setdiff(codes, sp_code)
    if (length(unknown)) stop("Requested species not in the workbook: ",
                              paste(unknown, collapse = ", "))
    sel <- match(codes, sp_code)
    sp_code <- sp_code[sel]
    R$m <- R$m[, sel, drop = FALSE]
    H$m <- H$m[, sel, drop = FALSE]
  }

  written <- character()
  for (k in seq_along(sp_code)) {
    code <- sp_code[k]
    vals <- R$m[, k]
    hvals <- H$m[, k]

    # --- resistance checks ---
    if (any(is.na(vals))) {
      stop(code, " ('", R$sheet, "' tab): missing resistance value for landclass(es) ",
           paste(ids[is.na(vals)], collapse = ", "))
    }
    # per-metre value on the sheet -> cost per cell of the output grid
    vals <- vals * res_mult
    frac <- abs(vals - round(vals)) > 1e-8
    if (any(frac)) {
      warning(code, ": resistance x ", res_mult, " is not a whole number for landclass(es) ",
              paste(ids[frac], collapse = ", "), " (", paste(vals[frac], collapse = ", "),
              ") - rounded to the nearest integer.")
    }
    vals <- as.integer(round(vals))
    if (any(vals >= nodata)) {
      stop(code, ": scaled resistance reaches the NoData value ", nodata, " for landclass(es) ",
           paste(ids[vals >= nodata], collapse = ", "), ". Raise 'nodata_val' or lower the scale.")
    }

    # --- habitat checks: must be a 0/1 flag ---
    if (any(is.na(hvals))) {
      stop(code, " ('", H$sheet, "' tab): missing habitat value for landclass(es) ",
           paste(ids[is.na(hvals)], collapse = ", "))
    }
    if (!all(hvals %in% c(0, 1))) {
      bad <- sort(unique(hvals[!hvals %in% c(0, 1)]))
      stop(code, " ('", H$sheet, "' tab): habitat values must be 0 or 1, found ",
           paste(bad, collapse = ", "), " for landclass(es) ",
           paste(ids[!hvals %in% c(0, 1)], collapse = ", "))
    }
    hvals <- as.integer(hvals)

    # resistance: class -> resistance value; anything else NoData.
    # INT2U + NAflag = 9999 + LZW matches the ArcPy output (16-bit unsigned, NoData 9999,
    # LZW-compressed, which Graphab reads happily); without compression each file would be
    # ~626 MB instead of ~25 MB.
    res_out <- file.path(res_dir, paste0("Resistance_", code, ".tif"))
    terra::classify(lulc, cbind(ids, vals), others = NA, filename = res_out,
                    datatype = "INT2U", NAflag = nodata, overwrite = TRUE,
                    gdal = c("COMPRESS=LZW"))

    # habitat: straight from the Habitat tab (1 = habitat, 0 = not)
    hab_ids <- ids[hvals == 1]
    message("  ", code, ": habitat classes from the '", H$sheet, "' tab: ",
            if (length(hab_ids)) paste(sort(hab_ids), collapse = ", ") else "NONE")
    if (!length(hab_ids)) {
      warning(code, " has no landclass flagged 1 on the '", H$sheet,
              "' tab; its habitat raster will be all zeros and Graphab will find no patches.")
    }
    hab_out <- file.path(hab_dir, paste0(code, "_habcode1_nodata", nodata, ".tif"))
    terra::classify(lulc, cbind(ids, hvals), others = NA,
                    filename = hab_out, datatype = "INT2U", NAflag = nodata,
                    overwrite = TRUE, gdal = c("COMPRESS=LZW"))

    message("  wrote ", res_out, " and ", hab_out)
    written <- c(written, res_out, hab_out)
  }

  message("Built ", length(written), " raster(s) for ", length(sp_code), " species.")
  invisible(written)
}

#### RUN ####
params <- read_csv("params.csv", show_col_types = FALSE)

cat("\n=== Building habitat and resistance layers ===\n")
t_build <- Sys.time()
build_habitat_resistance(
  lulc_path = lulc_file,
  xlsx_path = xlsx_file,
  hab_dir   = habitat_dir,
  res_dir   = resistance_dir,
  nodata    = nodata_val,
  res_sheet = resistance_sheet,
  hab_sheet = habitat_sheet,
  codes     = unique(params$runname),  # only the species in params.csv
  target_res      = target_res,
  resample_method = resample_method,
  scale_by_res    = scale_resistance_by_res
)
cat("Layers built in", round(difftime(Sys.time(), t_build, units = "mins"), 2), "min\n")

