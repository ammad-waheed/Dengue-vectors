# Final maxnet models (10 replicates), five-model ensemble projections, MESS, population exposure

source("config.R")

final_maxnet <- function(work_dir,
    cfg = list(aegypti    = list(thin_km = 5, bg = "random", fc = "LQ", rm = 0.5),
               albopictus = list(thin_km = 5, bg = "random", fc = "H",  rm = 3)),
    species  = c(aegypti = "occ_aegypti.csv", albopictus = "occ_albopictus.csv"),
    vars     = c("bio2", "bio4", "bio8", "bio9", "bio14", "bio15", "bio16", "bio18", "bio19"),
    gcms     = c("ACCESS-CM2", "BCC-CSM2-MR", "MIROC6", "CNRM-CM6-1", "CanESM5"),
    ssps     = c("126", "245", "370"),
    periods  = c("2050", "2070"),
    n_bg     = 10000,
    n_rep    = 10) {

  for (p in c("terra", "maxnet", "predicts", "MASS"))
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(terra); library(maxnet)
  setwd(work_dir); set.seed(1)
  out <- "results_maxnet"; dir.create(file.path(out, "tif"), recursive = TRUE, showWarnings = FALSE)

  bio  <- rast("bioclim_pakistan/current/bio_current_pakistan.tif"); names(bio) <- paste0("bio", 1:19)
  tmpl <- bio[[1]]; env <- mask(bio[[vars]], tmpl)
  scen <- expand.grid(ssp = ssps, period = periods, stringsAsFactors = FALSE)
  scen$lab <- sprintf("ssp%s_%s", scen$ssp, scen$period)

  # read an occurrence file; accepts lon/lat, long/lat, longitude/latitude, x/y (any case)
  read_occ <- function(f) {
    d <- read.csv(f, check.names = FALSE); nm <- tolower(trimws(names(d)))
    ix <- which(nm %in% c("lon", "long", "longitude", "decimallongitude", "decimal_longitude", "x"))[1]
    iy <- which(nm %in% c("lat", "latitude", "decimallatitude", "decimal_latitude", "y"))[1]
    if (is.na(ix) || is.na(iy)) stop(f, ": cannot find longitude/latitude columns. Columns are: ", paste(names(d), collapse = ", "))
    data.frame(lon = as.numeric(d[[ix]]), lat = as.numeric(d[[iy]]))
  }

  # ---- helpers (same logic as 06_tuning_spatial_cv.R) ---------------------------------------------
  thin_to <- function(d, km) {
    d <- d[is.finite(d$lon) & is.finite(d$lat) & !duplicated(d[, c("lon", "lat")]), ]
    d <- d[!is.na(extract(tmpl, as.matrix(d[, c("lon", "lat")]))[, 1]), ]
    d <- d[sample(nrow(d)), ]
    fact <- max(1, round(km / 0.925)); g <- if (fact > 1) aggregate(tmpl, fact) else tmpl
    d[!duplicated(cellFromXY(g, as.matrix(d[, c("lon", "lat")]))), ]
  }
  random_bg <- function(n) xyFromCell(tmpl, sample(which(!is.na(values(tmpl))), n))
  kde_bg <- function(pts, n) {
    k <- MASS::kde2d(pts[, 1], pts[, 2], h = c(1, 1), n = c(200, 200), lims = as.vector(ext(tmpl)))
    r <- rast(nrows = 200, ncols = 200, ext = ext(tmpl), crs = "EPSG:4326",
              vals = as.vector(k$z[, ncol(k$z):1]))
    r <- mask(resample(r, tmpl, method = "bilinear"), tmpl)
    w <- values(r)[, 1]; cells <- which(!is.na(w)); w <- w[cells] + 1e-6 * max(w[cells])
    xyFromCell(tmpl, sample(cells, n, prob = w))
  }
  max_sss <- function(pres, bg) {
    th <- sort(unique(c(pres, bg)))
    th[which.max(vapply(th, function(t) mean(pres >= t) + mean(bg < t), numeric(1)))]
  }
  pr <- function(model, r) {
    f <- function(model, data, ...) as.numeric(predict(model, data, type = "cloglog", clamp = TRUE))
    predict(r, model, fun = f, na.rm = TRUE)
  }
  area_km2 <- function(r01) sum(values(cellSize(r01, unit = "km") * r01, na.rm = TRUE))

  all_occ <- thin_to(do.call(rbind, lapply(species, read_occ)), 1)

  # ---- load the future climates once (list of SpatRaster, named gcm|lab) ---------------------------
  fut <- list(); missing <- character(0)
  for (g in gcms) for (i in seq_len(nrow(scen))) {
    f <- sprintf("bioclim_pakistan/future/bio_%s_ssp%s_%s.tif", g, scen$ssp[i], scen$period[i])
    if (!file.exists(f)) { missing <- c(missing, f); next }
    r <- rast(f); names(r) <- paste0("bio", 1:19)
    fut[[paste(g, scen$lab[i], sep = "|")]] <- mask(r[[vars]], tmpl)
  }
  if (length(missing)) stop("Missing future files (run 02_check_climate_files.R):\n  ", paste(missing, collapse = "\n  "))

  area_rows <- list(); mess_rows <- list(); model_rows <- list(); rep_rows <- list()
  tot_area <- area_km2(!is.na(tmpl))

  for (sp in names(species)) {
    cat("\n=====", sp, "=====\n")
    cf <- cfg[[sp]]
    raw <- read_occ(species[[sp]])

    # ---- fit n_rep models, each with its own thinning and background ----------------------------------
    models <- list(); thrs <- numeric(n_rep); cur_sum <- NULL; cur_votes <- NULL
    ref_rec <- NULL; ref_bg <- NULL; cur_areas <- numeric(n_rep)
    for (r in seq_len(n_rep)) {
      occ <- thin_to(raw[, c("lon", "lat")], cf$thin_km)
      bg  <- as.data.frame(if (cf$bg == "random") random_bg(n_bg) else kde_bg(as.matrix(all_occ), n_bg))
      names(bg) <- c("lon", "lat")
      pv <- extract(env, occ[, c("lon", "lat")])[, vars]; bv <- extract(env, bg[, c("lon", "lat")])[, vars]
      pv <- pv[complete.cases(pv), ]; bv <- bv[complete.cases(bv), ]
      dat <- rbind(pv, bv); p <- c(rep(1, nrow(pv)), rep(0, nrow(bv)))
      m <- maxnet(p, dat, f = maxnet.formula(p, dat, classes = tolower(cf$fc)), regmult = cf$rm)
      thr <- max_sss(predict(m, pv, type = "cloglog"), predict(m, bv, type = "cloglog"))
      cur <- pr(m, env)
      models[[r]] <- m; thrs[r] <- thr; cur_areas[r] <- area_km2(cur >= thr)
      cur_sum   <- if (is.null(cur_sum)) cur else cur_sum + cur
      cur_votes <- if (is.null(cur_votes)) (cur >= thr) else cur_votes + (cur >= thr)
      ref_rec <- rbind(ref_rec, pv); ref_bg <- rbind(ref_bg, bv)
      rep_rows[[paste(sp, r)]] <- data.frame(species = sp, replicate = r, n_records = nrow(occ),
        terms_kept = length(m$betas), threshold_cloglog = thr, current_area_km2 = cur_areas[r])
      cat(sprintf("replicate %2d/%d: %d records, %d terms, threshold %.3f, current area %.0f km2\n",
                  r, n_rep, nrow(occ), length(m$betas), thr, cur_areas[r]))
      if (r == 1) {                                   # response curves and coefficients from replicate 1
        pdf(file.path(out, sprintf("response_curves_%s.pdf", sp)), width = 9, height = 7)
        plot(m, type = "cloglog"); dev.off()
        write.csv(data.frame(term = names(m$betas), beta = as.numeric(m$betas)),
                  file.path(out, sprintf("coefficients_%s.csv", sp)), row.names = FALSE)
      }
    }
    need <- n_rep / 2                                  # majority: suitable in more than half of the replicates
    cur_bin <- cur_votes > need
    writeRaster(cur_sum / n_rep, file.path(out, "tif", sprintf("Aedes_%s_current_suitability.tif", sp)), overwrite = TRUE)
    writeRaster(cur_votes / n_rep, file.path(out, "tif", sprintf("Aedes_%s_current_agreement.tif", sp)), overwrite = TRUE)
    writeRaster(cur_bin, file.path(out, "tif", sprintf("Aedes_%s_current_binary.tif", sp)), overwrite = TRUE)
    cur_area <- area_km2(cur_bin)
    cat(sprintf("current area: majority map %.0f km2 | replicate mean %.0f (min %.0f, max %.0f)\n",
                cur_area, mean(cur_areas), min(cur_areas), max(cur_areas)))
    area_rows[[paste(sp, "current")]] <- data.frame(species = sp, scenario = "current", stat = "median",
      gcm = "-", area_km2 = cur_area, change_pct = NA, gain_km2 = NA, loss_km2 = NA,
      rep_mean_km2 = mean(cur_areas), rep_min_km2 = min(cur_areas), rep_max_km2 = max(cur_areas))
    model_rows[[sp]] <- data.frame(species = sp, n_rep = n_rep, thin_km = cf$thin_km, bg = cf$bg,
      fc = cf$fc, rm = cf$rm, mean_threshold_cloglog = mean(thrs), sd_threshold = sd(thrs),
      current_area_km2_majority = cur_area, current_area_pct_majority = 100 * cur_area / tot_area,
      current_area_km2_rep_mean = mean(cur_areas), current_area_km2_rep_sd = sd(cur_areas),
      current_area_km2_rep_min = min(cur_areas), current_area_km2_rep_max = max(cur_areas))

    # ---- project every replicate onto every GCM x scenario --------------------------------------------
    for (i in seq_len(nrow(scen))) {
      lab <- scen$lab[i]
      keys <- paste(gcms, lab, sep = "|")
      med_sum <- NULL; mn_all <- NULL; mx_all <- NULL; votes <- NULL; nagree <- NULL
      rep_area <- numeric(n_rep); gcm_area <- matrix(NA_real_, n_rep, length(gcms))
      for (r in seq_len(n_rep)) {
        preds <- rast(lapply(keys, function(k) pr(models[[r]], fut[[k]]))); names(preds) <- gcms
        med <- app(preds, "median", na.rm = TRUE)
        mn <- app(preds, "min", na.rm = TRUE); mx <- app(preds, "max", na.rm = TRUE)
        b <- med >= thrs[r]
        rep_area[r] <- area_km2(b)
        gcm_area[r, ] <- vapply(seq_along(gcms), function(j) area_km2(preds[[j]] >= thrs[r]), numeric(1))
        med_sum <- if (is.null(med_sum)) med else med_sum + med
        mn_all  <- if (is.null(mn_all)) mn else min(mn_all, mn)
        mx_all  <- if (is.null(mx_all)) mx else max(mx_all, mx)
        votes   <- if (is.null(votes)) b else votes + b
        nagree  <- if (is.null(nagree)) sum(preds >= thrs[r]) else nagree + sum(preds >= thrs[r])
      }
      binm <- votes > need
      base <- file.path(out, "tif", sprintf("Aedes_%s_%s", sp, lab))
      writeRaster(med_sum / n_rep, paste0(base, "_suitability_median.tif"), overwrite = TRUE)
      writeRaster(mn_all,  paste0(base, "_suitability_min.tif"),   overwrite = TRUE)
      writeRaster(mx_all,  paste0(base, "_suitability_max.tif"),   overwrite = TRUE)
      writeRaster(nagree / (n_rep * length(gcms)), paste0(base, "_share_gcm_rep_suitable.tif"), overwrite = TRUE)
      writeRaster(votes / n_rep, paste0(base, "_agreement.tif"),   overwrite = TRUE)
      writeRaster(binm,    paste0(base, "_binary.tif"),            overwrite = TRUE)   # used by exposure_maxnet()

      a_med <- area_km2(binm)
      gain <- area_km2(binm & !cur_bin); loss <- area_km2(!binm & cur_bin)
      gm <- colMeans(gcm_area)                                   # per GCM, mean over replicates
      area_rows[[paste(sp, lab, "med")]] <- data.frame(species = sp, scenario = lab, stat = "median-map",
        gcm = "ensemble", area_km2 = a_med, change_pct = 100 * (a_med / cur_area - 1), gain_km2 = gain, loss_km2 = loss,
        rep_mean_km2 = mean(rep_area), rep_min_km2 = min(rep_area), rep_max_km2 = max(rep_area))
      for (j in seq_along(gcms))
        area_rows[[paste(sp, lab, gcms[j])]] <- data.frame(species = sp, scenario = lab, stat = "single-gcm",
          gcm = gcms[j], area_km2 = gm[j], change_pct = 100 * (gm[j] / mean(cur_areas) - 1), gain_km2 = NA, loss_km2 = NA,
          rep_mean_km2 = NA, rep_min_km2 = min(gcm_area[, j]), rep_max_km2 = max(gcm_area[, j]))

      # ---- MESS on the ensemble-median climate (same for all replicates) ---------------------------
      medclim <- rast(lapply(vars, function(v) app(rast(lapply(keys, function(k) fut[[k]][[v]])), "median", na.rm = TRUE)))
      names(medclim) <- vars
      m_rec <- predicts::mess(medclim, ref_rec)
      m_bg  <- predicts::mess(medclim, ref_bg)
      mess_rows[[paste(sp, lab)]] <- data.frame(species = sp, scenario = lab,
        suitable_km2 = a_med,
        outside_records_km2 = area_km2(binm & (m_rec < 0)), outside_records_pct = 100 * area_km2(binm & (m_rec < 0)) / a_med,
        outside_background_km2 = area_km2(binm & (m_bg < 0)), outside_background_pct = 100 * area_km2(binm & (m_bg < 0)) / a_med)
      cat(sprintf("%s: majority map %.0f km2 (%+.0f%%) | replicates %.0f-%.0f | GCM means %.0f-%.0f\n",
                  lab, a_med, 100 * (a_med / cur_area - 1), min(rep_area), max(rep_area), min(gm), max(gm)))
    }
  }

  area <- do.call(rbind, area_rows)
  write.csv(area, file.path(out, "area_by_scenario_all.csv"), row.names = FALSE)
  # compact table for the manuscript: majority map, replicate range, and range over single GCMs (replicate means)
  sg <- area[area$stat == "single-gcm", ]
  rng <- aggregate(area_km2 ~ species + scenario, sg, function(x) c(min = min(x), max = max(x)))
  rng <- do.call(data.frame, rng); names(rng) <- c("species", "scenario", "gcm_min_km2", "gcm_max_km2")
  tab <- merge(area[area$stat == "median-map", ], rng, by = c("species", "scenario"), all.x = TRUE)
  write.csv(tab, file.path(out, "table3_ensemble.csv"), row.names = FALSE)
  write.csv(do.call(rbind, mess_rows), file.path(out, "table_mess_split.csv"), row.names = FALSE)
  write.csv(do.call(rbind, model_rows), file.path(out, "final_model_summary.csv"), row.names = FALSE)
  write.csv(do.call(rbind, rep_rows), file.path(out, "final_model_replicates.csv"), row.names = FALSE)
  cat("\nDone. See", file.path(work_dir, out), "\n")
  invisible(NULL)
}

# ---- Population exposure for the maxnet ensemble maps ------------------------------------------------
# Needs results/tif/pop_2020_30s.tif, which exposure_analysis.R already created (WorldPop 2020 summed to
# the 30 arc-second grid). Same groups as before: each species, either, both.
exposure_maxnet <- function(work_dir, species = c(aegypti = "Aedes_aegypti", albopictus = "Aedes_albopictus"),
                            admin_levels = c(province = 1, district = 3), gadm_path = "gadm",
                            ssps = c("126", "245", "370"), periods = c("2050", "2070")) {
  library(terra); library(geodata); setwd(work_dir)
  out <- "results_maxnet"
  pop30 <- rast("results/tif/pop_2020_30s.tif"); names(pop30) <- "pop"
  tot <- global(pop30, "sum", na.rm = TRUE)[[1]]
  scen <- c("current", paste0("ssp", rep(ssps, 2), "_", rep(periods, each = length(ssps))))
  groups <- c(names(species), "either", "both")
  get_bin <- function(g, lab) {
    f <- function(sp) rast(file.path(out, "tif", sprintf("%s_%s_binary.tif", sp, lab)))
    if (g %in% names(species)) return(f(species[[g]]))
    b1 <- f(species[[1]]); b2 <- f(species[[2]])
    if (g == "either") (b1 + b2) >= 1 else (b1 + b2) == 2
  }
  nat <- data.frame()
  for (g in groups) for (lab in scen) {
    e <- global(pop30 * get_bin(g, lab), "sum", na.rm = TRUE)[[1]]
    nat <- rbind(nat, data.frame(group = g, scenario = lab, exposed_pop = round(e), pct_of_population = round(100 * e / tot, 2)))
  }
  cur <- nat[nat$scenario == "current", ]; cg <- setNames(cur$exposed_pop, cur$group)
  nat$change_vs_current_pct <- round(100 * (nat$exposed_pop - cg[nat$group]) / cg[nat$group], 1)
  write.csv(nat, file.path(out, "exposure_national.csv"), row.names = FALSE); print(nat, row.names = FALSE)

  tmpl <- pop30
  for (nm in names(admin_levels)) {
    lev <- admin_levels[[nm]]
    v <- tryCatch(gadm("PAK", level = lev, path = gadm_path), error = function(e) NULL)
    if (is.null(v)) { cat("Could not get GADM level", lev, "\n"); next }
    v <- project(v, crs(tmpl)); df <- as.data.frame(v)
    res <- data.frame(unit = df[[paste0("NAME_", lev)]], province = if ("NAME_1" %in% names(df)) df$NAME_1 else NA,
                      total_pop = round(extract(pop30, v, fun = "sum", na.rm = TRUE)[, 2]))
    for (g in groups) for (lab in scen)
      res[[paste(g, lab, sep = "__")]] <- round(extract(pop30 * get_bin(g, lab), v, fun = "sum", na.rm = TRUE)[, 2])
    write.csv(res, file.path(out, sprintf("exposure_%s.csv", nm)), row.names = FALSE)
    cat("Saved exposure_", nm, ".csv\n", sep = "")
  }
  invisible(nat)
}

final_maxnet(work_dir)
exposure_maxnet(work_dir)
