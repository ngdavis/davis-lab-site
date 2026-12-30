# Looks up the WWF ecoregion for every photo in data/photopoints.yaml and writes
# data/ecoregions.yaml. Also places each dot on the projected map and writes
# data/dots.yaml. The gallery reads both; do not edit them by hand.
# Run from the site folder (davis-lab-v2).

local({
  site <- if (dir.exists("davis-lab-v2")) "davis-lab-v2" else "." # works from either folder
  wwf_path <- "C:/Users/noahg/OneDrive - Montana State University/Noah_Davis/Research/GIS Layers/WWF Eco/official/wwf_terr_ecos.shp"

  sites <- yaml::read_yaml(file.path(site, "data/photopoints.yaml"), fileEncoding = "UTF-8")

  # A photo's own lat/lon wins over its point's. map_lat/map_lon are ignored.
  photos <- do.call(rbind, lapply(sites, function(site) {
    do.call(rbind, lapply(site$photos, function(p) {
      data.frame(
        image = p$image,
        override = if (is.null(p$ecoregion)) NA_character_ else p$ecoregion,
        elevation = if (is.null(p$elevation)) NA_real_ else as.numeric(p$elevation),
        koppen = if (is.null(p$koppen)) NA_character_ else trimws(p$koppen),
        precip = if (is.null(p$precip)) NA_real_ else as.numeric(p$precip),
        lat = if (is.null(p$lat)) site$lat else p$lat,
        lon = if (is.null(p$lon)) site$lon else p$lon
      )
    }))
  }))

  old_s2 <- sf::sf_use_s2(FALSE)
  on.exit(sf::sf_use_s2(old_s2))

  wwf <- sf::st_read(wwf_path, quiet = TRUE)[, "ECO_NAME"]
  pts <- sf::st_as_sf(photos, coords = c("lon", "lat"), crs = sf::st_crs(wwf))

  hit <- suppressMessages(sf::st_intersects(pts, wwf))
  row <- vapply(hit, function(i) if (length(i)) i[1] else NA_integer_, integer(1))

  # Points just offshore of a simplified coastline take the nearest ecoregion
  missed <- which(is.na(row))
  if (length(missed)) {
    row[missed] <- suppressMessages(sf::st_nearest_feature(pts[missed, ], wwf))
    message("Nearest ecoregion used (check coordinates): ",
            paste(photos$image[missed], collapse = ", "))
  }
  # An "ecoregion:" filled in on the photo replaces the map lookup
  manual <- !is.na(photos$override) & nzchar(trimws(photos$override))
  photos$ecoregion <- ifelse(manual, photos$override, wwf$ECO_NAME[row])
  photos$source <- ifelse(manual, "manual", "map")

  # Elevation: the yaml value, otherwise looked up from the coordinates
  # (needs internet) and rounded to the nearest 100 feet
  blank <- which(is.na(photos$elevation))
  if (length(blank)) {
    # one point at a time, so only a small terrain tile is downloaded for each
    meters <- vapply(blank, function(k) {
      pt <- sf::st_as_sf(photos[k, c("lon", "lat")], coords = c("lon", "lat"), crs = 4326)
      suppressMessages(elevatr::get_elev_point(pt, src = "aws", z = 12))$elevation
    }, numeric(1))
    photos$elevation[blank] <- round(meters * 3.28084, -2)
  }

  # Climate: the yaml value, otherwise read from maps on this computer.
  # Koppen: Beck et al. (2023), 1 km, 1991-2020. Precipitation: WorldClim 2.1,
  # 2.5 minutes, 1970-2000.
  research <- "C:/Users/noahg/OneDrive - Montana State University/Noah_Davis/Research"
  koppen_dir <- file.path(research, "GIS Layers/Climate/Raster")
  legend <- readLines(file.path(koppen_dir, "legend.txt"), encoding = "UTF-8", warn = FALSE)
  legend <- regmatches(legend, regexec("^\\s*([0-9]+):\\s+(\\S+)\\s+(.*?)\\s*\\[", legend, perl = TRUE))
  legend <- do.call(rbind, Filter(length, legend)) # number, code, description

  # Value at each point, or at the nearest land cell within about 20 km
  climate_at <- function(r, k) {
    xy <- as.matrix(photos[k, c("lon", "lat")])
    v <- terra::extract(r, xy)[1, 1]
    if (!is.na(v) && v > 0) return(v)
    near <- terra::crop(r, terra::ext(xy[1] - 0.2, xy[1] + 0.2, xy[2] - 0.2, xy[2] + 0.2))
    cells <- terra::as.data.frame(near, xy = TRUE, na.rm = TRUE)
    cells <- cells[cells[[3]] > 0, ]
    if (!nrow(cells)) stop("No climate data near ", photos$image[k])
    message("Nearest land cell used for climate: ", photos$image[k])
    east <- (cells$x - xy[1]) * cos(xy[2] * pi / 180)
    cells[[3]][which.min(east^2 + (cells$y - xy[2])^2)]
  }

  blank <- which(is.na(photos$koppen) | !nzchar(photos$koppen))
  if (length(blank)) {
    r <- terra::rast(file.path(koppen_dir, "1991_2020/koppen_geiger_0p00833333.tif"))
    levels(r) <- NULL
    value <- vapply(blank, function(k) as.numeric(climate_at(r, k)), numeric(1))
    photos$koppen[blank] <- legend[match(value, as.numeric(legend[, 2])), 3]
  }
  bad <- !photos$koppen %in% legend[, 3]
  if (any(bad)) {
    stop("Unknown Koppen code: ", paste(photos$koppen[bad], "for", photos$image[bad], collapse = "; "))
  }
  koppen_text <- tolower(legend[match(photos$koppen, legend[, 3]), 4])

  blank <- which(is.na(photos$precip))
  if (length(blank)) {
    months <- list.files(
      file.path(research, "South America/Data/climate/climate/wc2.1_2.5m"),
      "prec_[0-9]+\\.tif$", full.names = TRUE
    )
    stopifnot(length(months) == 12)
    mm <- vapply(blank, function(k) {
      spot <- terra::ext(photos$lon[k] - 0.3, photos$lon[k] + 0.3, photos$lat[k] - 0.3, photos$lat[k] + 0.3)
      as.numeric(climate_at(sum(terra::crop(terra::rast(months), spot)), k))
    }, numeric(1))
    photos$precip[blank] <- round(mm / 25.4)
  }

  out <- lapply(seq_len(nrow(photos)), function(k) {
    list(
      ecoregion = photos$ecoregion[k],
      latitude = sprintf("%.2f° %s", abs(photos$lat[k]), if (photos$lat[k] < 0) "S" else "N"),
      elevation = paste(format(photos$elevation[k], big.mark = ",", trim = TRUE), "ft"),
      koppen = sprintf("%s (%s)", photos$koppen[k], koppen_text[k]),
      precip = paste(photos$precip[k], "in annual precipitation")
    )
  })
  names(out) <- photos$image
  out <- out[!duplicated(names(out))]
  writeLines(
    c("# Generated by scripts/photo-ecoregions.R. Do not edit.",
      enc2utf8(yaml::as.yaml(out))),
    file.path(site, "data/ecoregions.yaml"),
    useBytes = TRUE
  )
  # Dot positions, as percentages from the left and top of the map image
  map <- yaml::read_yaml(file.path(site, "data/basemap.yaml"))
  lonlat <- t(vapply(sites, function(s) {
    c(
      if (is.null(s$map_lon)) s$lon else s$map_lon,
      if (is.null(s$map_lat)) s$lat else s$map_lat
    )
  }, numeric(2)))
  source(file.path(site, "scripts/projection.R"), local = TRUE)
  xy <- project_map(lonlat)
  dots <- lapply(seq_along(sites), function(k) {
    list(
      x = round(100 * (xy[k, 1] - map$xmin) / (map$xmax - map$xmin), 3),
      y = round(100 * (map$ymax - xy[k, 2]) / (map$ymax - map$ymin), 3)
    )
  })
  names(dots) <- vapply(sites, function(s) s$name, character(1))
  writeLines(
    c("# Generated by scripts/photo-ecoregions.R. Do not edit.",
      enc2utf8(yaml::as.yaml(dots))),
    file.path(site, "data/dots.yaml"),
    useBytes = TRUE
  )

  print(photos[, c("image", "ecoregion", "source", "elevation", "koppen", "precip")], row.names = FALSE)
})
