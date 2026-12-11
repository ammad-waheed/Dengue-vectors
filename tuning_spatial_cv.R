# Tuning (ENMeval, AICc), spatial block cross-validation, Boyce index, cloglog versus logistic

source("config.R")

run_robustness <- function(work_dir,
    species  = c(aegypti = "occ_aegypti.csv", albopictus = "occ_albopictus.csv"),
    vars     = c("bio2", "bio4", "bio8", "bio9", "bio14", "bio15", "bio16", "bio18", "bio19"),
    gcms     = c("ACCESS-CM2", "BCC-CSM2-MR", "MIROC6", "CNRM-CM6-1", "CanESM5"),
    ssps     = c("126", "245", "370"),
    periods  = c("2050", "2070"),
    thin_km  = c(1, 5),              # thinning distances to compare (10 km removed too many records)
    bg_types = c("random", "kde"),   # background: "random" over Pakistan, "kde" = bias-weighted
    gcm_thin = 5, gcm_bg = "random", # which configuration is projected onto the GCMs
    out_dir  = "robustness",         # output folder inside work_dir
    cv_size  = 100000,               # block size in metres for blockCV (see Step 3)
    k_folds  = 5,
    fcs      = c("L", "LQ", "H", "LQH"),
    rms      = c(0.5, 1, 2, 3, 4),
    n_bg     = 10000) {

  for (p in c("terra", "sf", "ENMeval", "maxnet", "blockCV", "MASS", "ecospat"))
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(terra); library(sf); library(ENMeval); library(maxnet); library(blockCV)

  setwd(work_dir); out <- out_dir; dir.create(out, showWarnings = FALSE)
  set.seed(1)

  pak  <- project(vect("pak_admin0_em.shp"), "EPSG:4326")
  bio  <- rast("bioclim_pakistan/current/bio_current_pakistan.tif"); names(bio) <- paste0("bio", 1:19)
  tmpl <- bio[[1]]
  env  <- mask(bio[[vars]], tmpl)

  # read an occurrence file; accepts lon/lat, long/lat, longitude/latitude, x/y (any case)
  read_occ <- function(f) {
    d <- read.csv(f, check.names = FALSE); nm <- tolower(trimws(names(d)))
    ix <- which(nm %in% c("lon", "long", "longitude", "decimallongitude", "decimal_longitude", "x"))[1]
    iy <- which(nm %in% c("lat", "latitude", "decimallatitude", "decimal_latitude", "y"))[1]
    if (is.na(ix) || is.na(iy)) stop(f, ": cannot find longitude/latitude columns. Columns are: ", paste(names(d), collapse = ", "))
    data.frame(lon = as.numeric(d[[ix]]), lat = as.numeric(d[[iy]]))
  }

  # ---- helpers -----------------------------------------------------------------
  thin_to <- function(d, km) {                       # one random record per km x km cell
    d <- d[is.finite(d$lon) & is.finite(d$lat) & !duplicated(d[, c("lon", "lat")]), ]
    d <- d[!is.na(extract(tmpl, as.matrix(d[, c("lon", "lat")]))[, 1]), ]
    d <- d[sample(nrow(d)), ]
    fact <- max(1, round(km / 0.925))                # 30 arc-seconds is about 0.925 km
    g <- if (fact > 1) aggregate(tmpl, fact) else tmpl
    d[!duplicated(cellFromXY(g, as.matrix(d[, c("lon", "lat")]))), ]
  }
  random_bg <- function(n) {
    cells <- which(!is.na(values(tmpl))); cells <- sample(cells, n)
    xyFromCell(tmpl, cells)
  }
  kde_bg <- function(pts, n) {                       # target-group style bias layer
    k <- MASS::kde2d(pts[, 1], pts[, 2], h = c(1, 1), n = c(200, 200),
                     lims = as.vector(ext(tmpl)))
    r <- rast(nrows = 200, ncols = 200, ext = ext(tmpl), crs = "EPSG:4326",
              vals = as.vector(k$z[, ncol(k$z):1]))   # row-major fill, top row = highest latitude
    r <- resample(r, tmpl, method = "bilinear"); r <- mask(r, tmpl)
    w <- values(r)[, 1]; cells <- which(!is.na(w)); w <- w[cells] + 1e-6 * max(w[cells])
    xyFromCell(tmpl, sample(cells, n, prob = w))
  }
  max_sss <- function(pres, bg) {                    # threshold: max(sensitivity + specificity)
    th <- sort(unique(c(pres, bg)))
    ss <- vapply(th, function(t) mean(pres >= t) + mean(bg < t), numeric(1))
    th[which.max(ss)]
  }
  pr <- function(model, r, type) {                   # clamped prediction onto a raster
    f <- function(model, data, ...) as.numeric(predict(model, data, type = type, clamp = TRUE))
    predict(r, model, fun = f, na.rm = TRUE)
  }
  area_km2 <- function(r01) {                        # area of cells equal to 1
    sum(values(cellSize(r01, unit = "km") * r01, na.rm = TRUE))
  }

  # Pooled records of both species (1 km thinned) are the target-group proxy for the bias layer
  all_occ <- do.call(rbind, lapply(species, read_occ))
  all_occ <- thin_to(all_occ, 1)

  tune_rows <- list(); cv_rows <- list(); out_rows <- list(); gcm_rows <- list()

  for (sp in names(species)) {
    raw <- read_occ(species[[sp]])
    for (km in thin_km) for (bgm in bg_types) {
      cfg <- sprintf("%s_thin%dkm_bg-%s", sp, km, bgm)
      cat("\n=====", cfg, "=====\n")
      occ <- thin_to(raw[, c("lon", "lat")], km)
      bg  <- as.data.frame(if (bgm == "random") random_bg(n_bg) else kde_bg(as.matrix(all_occ), n_bg))
      names(bg) <- c("lon", "lat")
      cat("records:", nrow(occ), "\n")

      # ---- Step 3: spatial block folds from blockCV (presences + background) ------
      pts <- st_as_sf(rbind(data.frame(occ, pb = 1), data.frame(bg, pb = 0)),
                      coords = c("lon", "lat"), crs = 4326)
      cvb <- cv_spatial(x = pts, column = "pb", k = k_folds, size = cv_size,
                        selection = "random", iteration = 50, progress = FALSE, report = FALSE, plot = FALSE)
      fid <- cvb$folds_ids
      ok  <- all(tapply(pts$pb == 1, fid, sum) > 0)   # every fold needs presences
      if (!ok) warning(cfg, ": some folds have no presences; try a smaller cv_size")
      grp <- list(occs.grp = fid[pts$pb == 1], bg.grp = fid[pts$pb == 0])

      # ---- Step 2: tuning (feature classes x regularization), AICc and CBI -----------
      e <- ENMevaluate(occs = occ, bg = bg, envs = env, algorithm = "maxnet",
                       tune.args = list(fc = fcs, rm = rms), partitions = "user",
                       user.grp = grp, doClamp = TRUE, raster.preds = FALSE, quiet = TRUE)
      res <- e@results; res$config <- cfg; res$species <- sp
      tune_rows[[cfg]] <- res
      best_aic <- res[which.min(res$delta.AICc), ]
      best_cbi <- if (all(is.na(res$cbi.val.avg))) res[which.min(res$delta.AICc), ] else res[which.max(res$cbi.val.avg), ]
      def      <- res[res$fc == "LQH" & res$rm == 1, ]
      dv <- function(col) if (nrow(def) >= 1) def[[col]][1] else NA
      cv_rows[[cfg]] <- data.frame(config = cfg, species = sp, thin_km = km, bg = bgm, n_occ = nrow(occ),
        default_fc_rm = "LQH_1", default_cv_auc = dv("auc.val.avg"), default_cv_cbi = dv("cbi.val.avg"),
        best_aicc_fc_rm = paste(best_aic$fc, best_aic$rm, sep = "_"),
        best_aicc_cv_auc = best_aic$auc.val.avg, best_aicc_cv_cbi = best_aic$cbi.val.avg,
        best_cbi_fc_rm = paste(best_cbi$fc, best_cbi$rm, sep = "_"),
        best_cbi_cv_auc = best_cbi$auc.val.avg, best_cbi_cv_cbi = best_cbi$cbi.val.avg)

      # ---- Step 4: logistic versus cloglog with the AICc-best model ------------------
      m <- e@models[[best_aic$tune.args]]
      cl <- pr(m, env, "cloglog"); lg <- pr(m, env, "logistic")
      pv <- extract(env, occ[, c("lon", "lat")])[, vars]; bv <- extract(env, bg[, c("lon", "lat")])[, vars]
      th_cl <- max_sss(predict(m, pv, type = "cloglog"), predict(m, bv, type = "cloglog"))
      th_lg <- max_sss(predict(m, pv, type = "logistic"), predict(m, bv, type = "logistic"))
      out_rows[[cfg]] <- data.frame(config = cfg, species = sp,
        rank_corr = cor(values(cl)[, 1], values(lg)[, 1], method = "spearman", use = "complete.obs"),
        thr_cloglog = th_cl, thr_logistic = th_lg,
        area_cloglog_km2 = area_km2(cl >= th_cl), area_logistic_km2 = area_km2(lg >= th_lg))

      # ---- Step 6: GCM ensemble, only for the configuration set by gcm_thin and gcm_bg
      if (km == gcm_thin && bgm == gcm_bg) {
        cur_area <- area_km2(cl >= th_cl)
        gcm_rows[[paste(cfg, "current")]] <- data.frame(species = sp, gcm = "current", ssp = NA,
                                                        period = "current", area_km2 = cur_area)
        for (g in gcms) for (s in ssps) for (p in periods) {
          f <- sprintf("bioclim_pakistan/future/bio_%s_ssp%s_%s.tif", g, s, p)
          if (!file.exists(f)) { cat("missing:", f, "\n"); next }
          fr <- rast(f); names(fr) <- paste0("bio", 1:19)
          fr <- mask(fr[[vars]], tmpl)
          pf <- pr(m, fr, "cloglog")
          gcm_rows[[paste(cfg, g, s, p)]] <- data.frame(species = sp, gcm = g, ssp = s,
            period = p, area_km2 = area_km2(pf >= th_cl))
        }
      }
    }
  }

  tune <- do.call(rbind, tune_rows); write.csv(tune, file.path(out, "tuning_all_configs.csv"), row.names = FALSE)
  cv   <- do.call(rbind, cv_rows);   write.csv(cv,   file.path(out, "spatial_cv_summary.csv"), row.names = FALSE)
  oc   <- do.call(rbind, out_rows);  write.csv(oc,   file.path(out, "cloglog_vs_logistic.csv"), row.names = FALSE)
  if (length(gcm_rows)) {
    g <- do.call(rbind, gcm_rows); write.csv(g, file.path(out, "gcm_areas.csv"), row.names = FALSE)
    cur <- g[g$gcm == "current", c("species", "area_km2")]; names(cur)[2] <- "current_km2"
    f <- merge(g[g$gcm != "current", ], cur, by = "species"); f$change_pct <- 100 * (f$area_km2 / f$current_km2 - 1)
    agg <- aggregate(cbind(area_km2, change_pct) ~ species + ssp + period, f,
                     function(x) c(median = median(x), min = min(x), max = max(x)))
    agg <- do.call(data.frame, agg)
    write.csv(agg, file.path(out, "gcm_ensemble_median_range.csv"), row.names = FALSE)
  }
  cat("\nDone. Open the CSV files in", file.path(work_dir, out), "\n")
  invisible(NULL)
}

# ---- Step 7 (optional): does the 9-variable set hide an upper thermal limit? -----------------
check_thermal_set <- function(work_dir) {
  library(terra); library(usdm); setwd(work_dir)
  bio <- rast("bioclim_pakistan/current/bio_current_pakistan.tif"); names(bio) <- paste0("bio", 1:19)
  set.seed(1); smp <- spatSample(bio, 10000, method = "random", na.rm = TRUE)
  for (v in list(c("bio2","bio4","bio5","bio6","bio14","bio15","bio16","bio19"),
                 c("bio2","bio4","bio5","bio8","bio9","bio14","bio15","bio16","bio19"))) {
    cat("\nVariables:", paste(v, collapse = ", "), "\n"); print(vif(smp[, v]))
  }
}

run_robustness(work_dir, thin_km = 5, bg_types = "random", out_dir = "robustness_5km_random")
