# Download WorldClim 2.1 bioclimatic data (current and CMIP6) at 30 arc-seconds, clipped to Pakistan

source("config.R")

run_download <- function(work_dir,
                         shp_name = "pak_admin0_em.shp",
                         ssps    = c("126", "245", "370", "585"),
                         periods = c("2050" = "2041-2060", "2070" = "2061-2080"),
                         models  = c("ACCESS-CM2", "BCC-CSM2-MR", "CanESM5", "CNRM-CM6-1",
                                     "CNRM-ESM2-1", "GFDL-ESM4", "IPSL-CM6A-LR", "MIROC6",
                                     "MIROC-ES2L", "MRI-ESM2-0")) {

  # ---- 1. Check folder and shapefile ----------
  if (!dir.exists(work_dir)) stop("Folder not found: ", work_dir)
  pak_shp <- file.path(work_dir, shp_name)
  if (!file.exists(pak_shp))
    stop("Shapefile not found: ", pak_shp, "\nCheck the folder path and file name.")

  # ---- 2. Packages --------------------------------------------------------
  for (p in c("terra", "geodata"))
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(terra); library(geodata)

  setwd(work_dir)
  raw_dir <- file.path(work_dir, "raw_downloads")
  out_dir <- file.path(work_dir, "bioclim_pakistan")
  for (d in c(raw_dir, file.path(out_dir, "current"), file.path(out_dir, "future")))
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
  options(timeout = 7200)   # allow up to 2 hours per download

  # ---- 3. Pakistan boundary -----------------------------------------------
  pak <- vect(pak_shp)
  if (is.na(crs(pak)) || crs(pak) == "") crs(pak) <- "EPSG:4326"
  pak <- project(pak, "EPSG:4326")
  cat("Pakistan boundary loaded:", nrow(pak), "feature(s)\n")
  pak_ext <- ext(pak)

  clip_pak <- function(r) mask(crop(r, pak), pak)
  nm19 <- paste0("bio", 1:19)

  # ---- 4. Current climate (1970-2000) -------------------------------------
  cur_file <- file.path(out_dir, "current", "bio_current_pakistan.tif")
  if (!file.exists(cur_file)) {
    cat("Downloading current climate...\n")
    cur <- worldclim_country("PAK", var = "bio", res = 0.5, path = raw_dir)
    names(cur) <- sub(".*_bio_", "bio", names(cur))
    cur <- clip_pak(cur[[nm19]])
    writeRaster(cur, cur_file, overwrite = TRUE)
  }
  cat("Current climate done:", cur_file, "\n")

  # ---- 5. Future climate --------------------------------------------------
  # 30-sec tiles covering Pakistan's bounding box are downloaded, mosaicked, clipped.
  lons <- unique(c(seq(ceiling(pak_ext$xmin), floor(pak_ext$xmax), by = 6), floor(pak_ext$xmax)))
  lats <- unique(c(seq(ceiling(pak_ext$ymin), floor(pak_ext$ymax), by = 6), floor(pak_ext$ymax)))
  tile_pts <- expand.grid(lon = lons, lat = lats)

  get_future <- function(model, ssp, period) {
    tiles <- list()
    for (i in seq_len(nrow(tile_pts))) {
      t <- tryCatch(
        cmip6_tile(lon = tile_pts$lon[i], lat = tile_pts$lat[i], model = model,
                   ssp = ssp, time = period, var = "bioc", path = raw_dir),
        error = function(e) NULL)
      if (!is.null(t)) tiles[[length(tiles) + 1]] <- t
    }
    if (length(tiles) == 0) stop("no tiles available for this model/scenario")
    r <- if (length(tiles) == 1) tiles[[1]] else merge(sprc(tiles))
    r <- clip_pak(r)
    if (nlyr(r) != 19) stop("expected 19 layers, got ", nlyr(r))
    names(r) <- nm19
    r
  }

  dl_log <- data.frame()
  for (period_label in names(periods)) {
    for (ssp in ssps) {
      for (m in models) {
        f <- file.path(out_dir, "future",
                       sprintf("bio_%s_ssp%s_%s.tif", m, ssp, period_label))
        if (file.exists(f)) next                       # resume: skip finished files
        status <- tryCatch({
          r <- get_future(m, ssp, periods[[period_label]])
          writeRaster(r, f, overwrite = TRUE)
          "ok"
        }, error = function(e) paste("FAILED:", conditionMessage(e)))
        cat(m, "ssp", ssp, period_label, "->", status, "\n")
        dl_log <- rbind(dl_log, data.frame(model = m, ssp = ssp,
                                           period = period_label, status = status))
        write.csv(dl_log, file.path(work_dir, "download_log.csv"), row.names = FALSE)
      }
    }
  }

  # ---- 6. Ensemble mean across the models that downloaded -------------------
  for (period_label in names(periods)) {
    for (ssp in ssps) {
      fs <- list.files(file.path(out_dir, "future"),
                       pattern = sprintf("_ssp%s_%s\\.tif$", ssp, period_label),
                       full.names = TRUE)
      fs <- fs[!grepl("ensemble", fs)]
      if (length(fs) < 2) next
      ens <- Reduce(`+`, lapply(fs, rast)) / length(fs)
      names(ens) <- nm19
      writeRaster(ens, file.path(out_dir, "future",
                  sprintf("bio_ensemble_ssp%s_%s.tif", ssp, period_label)), overwrite = TRUE)
    }
  }
  cat("Finished. Outputs in:", out_dir, "\nCheck download_log.csv for any failed models.\n")
}

run_download(work_dir)
