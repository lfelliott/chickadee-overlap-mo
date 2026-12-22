# Carolina x Black-capped Chickadee overlap in Missouri from eBird Status & Trends.
#
# Run from this folder:   Rscript make_chickadee_overlap.R
#
# Inputs (downloaded automatically on first run):
#   eBird Status & Trends, via the ebirdst package. Requires a free eBird access key:
#     request one at https://ebird.org/st/request, then in R run
#     ebirdst::set_ebirdst_access_key("YOUR_KEY")
#     (this stores it as EBIRDST_KEY in ~/.Renviron; restart R afterwards).
#     Never put the key in this script.
#     Files used, for species codes carchi and bkcchi:
#       <ebirdst_data_dir()>/<year>/<code>/seasonal/<code>_abundance_seasonal_mean_3km_<year>.tif
#       <ebirdst_data_dir()>/<year>/<code>/ranges/<code>_range_smooth_9km_<year>.gpkg
#   US Census 2017 cartographic boundary counties (1:500,000), saved to ./data
#     https://www2.census.gov/geo/tiger/GENZ2017/shp/cb_2017_us_county_500k.zip
#     Missouri = STATEFP 29
#
# Outputs in ./output (rasters stay on the native eBird 3 km Equal Earth grid,
# no resampling; vectors in the same CRS):
#   carchi_abundance_mo.tif, bkcchi_abundance_mo.tif   year-round relative abundance
#   carchi_proportion_mo.tif   CACH / (CACH + BCCH); 1 = all Carolina, 0 = all Black-capped,
#                              NA where neither species is predicted
#   chickadees_mo.gpkg layers:
#     missouri          state outline
#     carchi_range, bkcchi_range   eBird smoothed 9 km ranges, clipped to the study area
#     range_overlap     where the two ranges intersect
#     interface_smoothed    50% line: abundances are Gaussian-smoothed
#                           (sigma SMOOTH_SIGMA_KM) before taking the proportion, and
#                           contour pieces shorter than MIN_PIECE_KM are dropped
#
# The study area is Missouri plus a 50 km buffer so the zone is not cut at the border.
# Uses terra only (no sf). Areas and lengths are geodesic.

suppressMessages({
  library(ebirdst)
  library(terra)
})

SMOOTH_SIGMA_KM <- 9   # Gaussian sigma for the smoothed interface (3 cells); kernel radius 3 sigma
MIN_PIECE_KM <- 50     # drop smoothed 50% contour pieces shorter than this (isolated loops)
BUFFER_M <- 50000      # study area = Missouri + this buffer
SPECIES <- c(carchi = "carchi", bkcchi = "bkcchi")

data_dir <- "data"
out <- "output"
dir.create(data_dir, showWarnings = FALSE)
dir.create(out, showWarnings = FALSE)
gpkg <- file.path(out, "chickadees_mo.gpkg")
if (file.exists(gpkg)) invisible(file.remove(gpkg))
put <- function(v, layer) writeVector(v, gpkg, layer = layer, insert = file.exists(gpkg))

# ---- Input data --------------------------------------------------------------
# eBird Status & Trends (skips files already downloaded)
if (!nzchar(Sys.getenv("EBIRDST_KEY")))
  stop("No eBird access key found. Request one at https://ebird.org/st/request, ",
       "then run ebirdst::set_ebirdst_access_key(\"YOUR_KEY\") and restart R.")
for (sp in SPECIES)
  ebirdst_download_status(sp, download_abundance = TRUE, download_ranges = TRUE,
                          pattern = "abundance_seasonal_mean_3km|range_smooth_9km")
yr <- ebirdst_version()$status_version_year
base <- file.path(ebirdst_data_dir(), yr)

# Census counties
county_shp <- file.path(data_dir, "cb_2017_us_county_500k.shp")
if (!file.exists(county_shp)) {
  zip <- file.path(data_dir, "cb_2017_us_county_500k.zip")
  options(timeout = max(600, getOption("timeout")))
  download.file("https://www2.census.gov/geo/tiger/GENZ2017/shp/cb_2017_us_county_500k.zip",
                zip, mode = "wb")
  unzip(zip, exdir = data_dir)
}

# ---- Study area and abundance -----------------------------------------------
abd <- lapply(SPECIES, function(sp)
  rast(file.path(base, sp, "seasonal", sprintf("%s_abundance_seasonal_mean_3km_%s.tif", sp, yr))))
crs_ee <- crs(abd$carchi)

counties <- vect(county_shp)
mo <- counties[counties$STATEFP == "29", ] |> project(crs_ee) |> makeValid() |> aggregate()
values(mo) <- data.frame(name = "Missouri")
area <- buffer(mo, BUFFER_M)
put(mo, "missouri")

# Abundance, cropped and masked to the study area
abd_mo <- lapply(abd, function(r) mask(crop(r, area, snap = "out"), area))
for (sp in names(abd_mo))
  writeRaster(abd_mo[[sp]], file.path(out, sprintf("%s_abundance_mo.tif", sp)),
              overwrite = TRUE, gdal = "COMPRESS=DEFLATE", names = sp)

# Proportion Carolina; NA where neither is predicted (total 0 or missing)
total <- abd_mo$carchi + abd_mo$bkcchi
prop <- ifel(total > 0, abd_mo$carchi / total, NA)
names(prop) <- "carchi_proportion"
writeRaster(prop, file.path(out, "carchi_proportion_mo.tif"),
            overwrite = TRUE, gdal = "COMPRESS=DEFLATE")

# ---- Smoothed 50% interface -------------------------------------------------
# Smooth each species' abundance (missing = 0) with a Gaussian kernel, then take
# the proportion. Smoothing the abundances rather than the proportion weights
# each cell by how many chickadees it holds and handles gaps.
w <- focalMat(total, c(SMOOTH_SIGMA_KM * 1000, 3 * SMOOTH_SIGMA_KM * 1000), type = "Gauss")
sm <- lapply(abd_mo, function(r) focal(subst(r, NA, 0), w, fun = "sum", na.rm = TRUE))
sm_total <- sm$carchi + sm$bkcchi
sm_prop <- mask(ifel(sm_total > 0, sm$carchi / sm_total, NA), area)
# Lengths are geodesic (measured in lon/lat): Equal Earth preserves area, not
# distance, and planar lengths there are ~10% too long at Missouri's latitude.
geo_km <- function(v) perim(project(v, "EPSG:4326")) / 1000
line <- disagg(as.contour(sm_prop, levels = 0.5))
line$length_km <- geo_km(line)
line <- line[line$length_km >= MIN_PIECE_KM, ]
line <- crop(line, mo)  # keep the part inside Missouri
line$length_km <- round(geo_km(line), 1)
line$carchi_proportion <- 0.5
line$smooth_sigma_km <- SMOOTH_SIGMA_KM
put(line[, c("carchi_proportion", "smooth_sigma_km", "length_km")], "interface_smoothed")

# ---- Ranges and their overlap -----------------------------------------------
rng <- lapply(SPECIES, function(sp) {
  r <- vect(file.path(base, sp, "ranges", sprintf("%s_range_smooth_9km_%s.gpkg", sp, yr)),
            layer = "range")
  crop(makeValid(project(r, crs_ee)), area)
})
for (sp in names(rng)) put(rng[[sp]], sprintf("%s_range", sp))
ov <- crop(aggregate(rng$carchi), aggregate(rng$bkcchi))
values(ov) <- data.frame(name = "CACH x BCCH range overlap")
ov$area_km2 <- expanse(ov, unit = "km")
put(ov, "range_overlap")

# ---- Summary ----------------------------------------------------------------
mo_area <- expanse(mo, unit = "km")
ov_mo <- sum(expanse(crop(ov, mo), unit = "km"))
pv <- values(mask(prop, mo), na.rm = TRUE)[, 1]
cat(sprintf("eBird Status & Trends version year: %s\n", yr))
cat(sprintf("Missouri area: %.0f km2\n", mo_area))
cat(sprintf("Range overlap inside Missouri: %.0f km2 (%.0f%% of state)\n", ov_mo, 100 * ov_mo / mo_area))
cat(sprintf("Missouri 3 km cells with a prediction: %d\n", length(pv)))
cat(sprintf("  mostly Black-capped (prop < 0.25): %.0f%%\n", 100 * mean(pv < 0.25)))
cat(sprintf("  mixed (0.25-0.75):                 %.0f%%\n", 100 * mean(pv >= 0.25 & pv <= 0.75)))
cat(sprintf("  mostly Carolina (prop > 0.75):     %.0f%%\n", 100 * mean(pv > 0.75)))
cat(sprintf("Smoothed 50%% interface in Missouri: %d piece(s), %.0f km total\n",
            nrow(line), sum(line$length_km)))
cat("Wrote:", paste(list.files(out, pattern = "\\.(tif|gpkg)$"), collapse = ", "), "\n")
