# The gallery map projection, shared by make-basemap.R (the land) and
# photo-ecoregions.R (the dots). After changing it, run make-basemap.R.
#
# Each continent gets its own Lambert conformal conic, so both stand upright.
# The two are blended between blend_lats (Central America and the Caribbean),
# where shapes are distorted as a result. This is a custom construction, not a
# named projection.

north_conic <- "+proj=lcc +lat_1=25 +lat_2=55 +lon_0=-100 +R=6371221"
south_conic <- "+proj=lcc +lat_1=-5 +lat_2=-42 +lon_0=-62 +R=6371221"
anchor      <- c(-82, 14) # lon, lat where the two conics are pinned together
blend_lats  <- c(5, 28)   # pure south below the first, pure north above the second

# lonlat: two-column matrix (longitude, latitude). Returns x, y in meters.
project_map <- function(lonlat) {
  conic <- function(ll, p) sf::sf_project("EPSG:4326", p, ll, keep = TRUE, warn = FALSE)
  pin <- matrix(anchor, 1)
  shift <- conic(pin, north_conic) - conic(pin, south_conic)

  # weight of the northern conic: 0 to 1, easing in and out
  t <- pmin(pmax((lonlat[, 2] - blend_lats[1]) / diff(blend_lats), 0), 1)
  w <- t^2 * (3 - 2 * t)

  w * conic(lonlat, north_conic) +
    (1 - w) * sweep(conic(lonlat, south_conic), 2, shift, "+")
}

# The Montana map: a Lambert conic centered on the state, in meters.
montana_crs <- "+proj=lcc +lat_1=45.5 +lat_2=49.5 +lat_0=47 +lon_0=-109.75 +datum=WGS84 +units=m"
project_montana <- function(lonlat) {
  sf::sf_project("EPSG:4326", montana_crs, lonlat)
}
