#### dIIC MAPS ####
# One map per row of params.csv, in the style of the reference figure:
#   voronoi cells / components (white, grey outline)  <  patches (green)
#   <  least-cost paths (red)  <  linkage dIIC (black)  <  node dIIC (magenta)
# Layout: a "Legend" block on the left (Node dIIC, Linkage dIIC, Least-cost path, Patch,
# Component), north arrow + 0-1-2-4 KM scale bar top-right, map below them.
# Nodes and links use one symbol each (not sized by dIIC class).
#
# Reads what the connectivity script already wrote, nothing is recomputed:
#   <project>/patches.shp, <project>/ma<A>_t<T>-links.shp, <project>/ma<A>_t<T>-voronoi.shp
#   dIIC_links/delta_dIIC_ma<A>_t<T>_links.shp   (d_IICCon)
#   dIIC_node/delta-dIIC_ma<A>_t<T>_patch.shp    (dIIC)
# Writes maps/<runname>_ma<A>_t<T>_dIIC.png (and .pdf if make_pdf).

library(sf)
library(ggplot2)
library(readr)

#### SETTINGS ####
out_dir    <- "maps"
make_pdf   <- FALSE
page_w_in  <- 8.5; page_h_in <- 10.5; dpi <- 300

# Appearance
node_size   <- 2.2
node_fill   <- "#E6119E"
link_width  <- 0.45
patch_fill  <- "#6DA800"
patch_edge  <- "grey45"
red_link    <- "#E31A1C"
scale_km    <- c(1, 2, 4)     # bar segments end at 1, 2 and 4 km (black / white / black)

#### HELPERS ####
read_if <- function(path) if (file.exists(path)) st_read(path, quiet = TRUE) else NULL

# North arrow + 0 1 2 4 KM scale bar, top-right, above the map.
decor <- function(bb) {
  w <- bb["xmax"] - bb["xmin"]; h <- bb["ymax"] - bb["ymin"]
  x0 <- unname(bb["xmax"] - 0.34 * w)    # bar start
  y0 <- unname(bb["ymax"] + 0.09 * h)    # bar baseline
  bh <- 0.010 * h                        # bar height
  ends <- c(0, scale_km * 1000)
  segs <- data.frame(xmin = x0 + ends[-length(ends)], xmax = x0 + ends[-1],
                     fill = c("black", "white", "black")[seq_len(length(ends) - 1)])
  lab  <- data.frame(x = x0 + ends, y = rep(y0 + bh * 2.8, length(ends)), l = format(ends / 1000))
  # north arrow, centred over the first part of the bar
  nx <- x0 + 0.10 * w; ny <- y0 + 0.045 * h; aw <- 0.02 * w; ah <- 0.065 * h
  arrow <- data.frame(x = c(nx, nx - aw, nx, nx + aw), y = c(ny + ah, ny, ny + ah * 0.28, ny))
  list(
    geom_rect(data = segs, aes(xmin = xmin, xmax = xmax, ymin = y0, ymax = y0 + bh),
              inherit.aes = FALSE, fill = segs$fill, colour = "black", linewidth = 0.3),
    geom_text(data = lab, aes(x = x, y = y, label = l), inherit.aes = FALSE, size = 3.6),
    annotate("text", x = x0 + ends[length(ends)] + 0.012 * w, y = y0 + bh / 2,
             label = "KM", hjust = 0, size = 5),
    geom_polygon(data = arrow, aes(x, y), inherit.aes = FALSE, fill = "black"),
    annotate("text", x = nx, y = ny + ah + 0.02 * h, label = "N", size = 5, family = "serif")
  )
}

# Left-hand legend drawn in map coordinates (placed in the empty margin left of the map).
legend_block <- function(bb) {
  w <- bb["xmax"] - bb["xmin"]; h <- bb["ymax"] - bb["ymin"]
  lx   <- bb["xmin"] - 0.50 * w          # legend left edge
  kx0  <- lx + 0.005 * w; kx1 <- lx + 0.085 * w; kmid <- (kx0 + kx1) / 2   # key column
  tx   <- lx + 0.10 * w                  # text column
  ytop <- bb["ymax"] - 0.04 * h
  gap  <- 0.0285 * h
  y <- ytop - gap * (1:5)                # rows: node, link, lcp, patch, component
  kh <- 0.012 * h                        # half-height of box keys
  list(
    annotate("text", x = lx, y = ytop + 0.02 * h, label = "Legend", hjust = 0, size = 9),
    # Node dIIC
    annotate("point", x = kmid, y = y[1], shape = 21, size = 2.8, fill = node_fill, colour = "black", stroke = 0.4),
    annotate("text", x = tx, y = y[1], label = "Node dIIC", hjust = 0, size = 4.6),
    # Linkage dIIC
    annotate("segment", x = kx0, xend = kx1, y = y[2], yend = y[2], colour = "black", linewidth = 0.5),
    annotate("text", x = tx, y = y[2], label = "Linkage dIIC", hjust = 0, size = 4.6),
    # Least-cost path
    annotate("segment", x = kx0, xend = kx1, y = y[3], yend = y[3], colour = red_link, linewidth = 0.5),
    annotate("text", x = tx, y = y[3], label = "Least-cost path", hjust = 0, size = 4.6),
    # Patch
    annotate("rect", xmin = kx0, xmax = kx1, ymin = y[4] - kh, ymax = y[4] + kh,
             fill = patch_fill, colour = patch_edge, linewidth = 0.3),
    annotate("text", x = tx, y = y[4], label = "Patch", hjust = 0, size = 4.6),
    # Component
    annotate("rect", xmin = kx0, xmax = kx1, ymin = y[5] - kh, ymax = y[5] + kh,
             fill = "white", colour = "grey55", linewidth = 0.3),
    annotate("text", x = tx, y = y[5], label = "Component", hjust = 0, size = 4.6)
  )
}

make_map <- function(proj_dir, base, links_diic, nodes_diic, title = NULL) {
  voro    <- read_if(file.path(proj_dir, paste0(base, "-voronoi.shp")))
  patches <- read_if(file.path(proj_dir, "patches.shp"))
  lc      <- read_if(file.path(proj_dir, paste0(base, "-links.shp")))
  if (!is.null(patches)) patches <- patches[patches$Id > 0, ]

  bb <- st_bbox(if (!is.null(voro)) voro else nodes_diic)
  w <- bb["xmax"] - bb["xmin"]; h <- bb["ymax"] - bb["ymin"]

  # Symbols scale with feature count so dense species (10-20k nodes) stay readable and
  # sparse ones (a few nodes) are not tiny. node_size / link_width are the values at ~1000 features.
  k   <- function(n, ref = 1000) sqrt(ref / max(n, 1))
  ns  <- min(3.5, max(0.3, node_size * k(nrow(nodes_diic))))
  lw  <- min(0.8, max(0.06, link_width * k(nrow(links_diic))))
  lcw <- min(0.6, max(0.05, 0.3 * k(nrow(links_diic))))

  p <- ggplot()
  if (!is.null(voro))
    p <- p + geom_sf(data = voro, fill = "white", colour = "grey55", linewidth = 0.3)
  if (!is.null(patches))
    p <- p + geom_sf(data = patches, fill = patch_fill, colour = patch_edge, linewidth = 0.1)
  if (!is.null(lc))
    p <- p + geom_sf(data = lc, colour = red_link, linewidth = lcw)
  p <- p +
    geom_sf(data = links_diic, colour = "black", linewidth = lw, lineend = "round") +
    geom_sf(data = nodes_diic, shape = 21, size = ns, fill = node_fill,
            colour = "black", stroke = min(0.4, ns * 0.18)) +
    decor(bb) +
    legend_block(bb) +
    coord_sf(datum = NA, expand = FALSE, clip = "off",
             xlim = c(bb["xmin"] - 0.50 * w, bb["xmax"]),
             ylim = c(bb["ymin"], bb["ymax"] + 0.22 * h)) +
    theme_void(base_size = 12) +
    theme(plot.margin = margin(10, 10, 10, 10),
          plot.background = element_rect(fill = "white", colour = NA))
  if (!is.null(title)) p <- p + labs(title = title)
  p
}

#### RUN FOR EVERY ROW OF params.csv ####
params <- read_csv("params.csv", show_col_types = FALSE)
dir.create(out_dir, showWarnings = FALSE)

for (i in seq_len(nrow(params))) {
  runname <- params$runname[i]; minarea <- params$minarea[i]; thr <- params$thr[i]

  if (!is.na(params$metapatch[i]) && !is.na(params$metadist[i])) {
    message("Row ", i, " (", runname, "): metapatch run - not mapped by this script")
    next
  }

  base     <- paste0("ma", minarea, "_t", thr)
  proj_dir <- paste0(tools::file_path_sans_ext(basename(params$hab_file[i])), "_ma", minarea)
  links_f  <- file.path("dIIC_links", paste0(gsub("[^A-Za-z0-9_]", "_", paste0("delta-dIIC_", base, "_links")), ".shp"))
  nodes_f  <- file.path("dIIC_node",  paste0("delta-dIIC_", base, "_patch.shp"))

  need <- c(proj_dir, links_f, nodes_f)
  miss <- need[!file.exists(need)]
  if (length(miss)) {
    message("Row ", i, " (", runname, "): skipped, missing ", paste(miss, collapse = ", "))
    next
  }

  message("Mapping ", runname, " (", base, ") ...")
  links_diic <- st_read(links_f, quiet = TRUE)
  nodes_diic <- st_read(nodes_f, quiet = TRUE)
  links_diic <- links_diic[is.finite(links_diic$d_IICCon), ]
  nodes_diic <- nodes_diic[is.finite(nodes_diic$dIIC), ]

  p <- make_map(proj_dir, base, links_diic, nodes_diic)

  out <- file.path(out_dir, paste0(runname, "_", base, "_dIIC"))
  ggsave(paste0(out, ".png"), p, width = page_w_in, height = page_h_in, dpi = dpi, bg = "white")
  if (make_pdf) ggsave(paste0(out, ".pdf"), p, width = page_w_in, height = page_h_in)
  message("  wrote ", out, ".png")
}

