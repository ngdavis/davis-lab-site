# Builds a Montana-centered ecoregion layer from five published maps.
#
#   Base:   WWF/RESOLVE terrestrial ecoregions, 2017 edition
#   Plains: split at the glacial limit using CEC/EPA Level III
#   Montana mountains, valleys and foothills: EPA Level IV, by level4_rules.csv
#   Mixed Level IV units ("mlra" in that table): decided by the 2006 MLRAs, where
#           44 (Northern Rocky Mountain Valleys) and 46 (Northern Rocky Mountain
#           Foothills) count as valley and foothill grassland
#   NW Montana and northern Idaho valleys: all of MLRA 44, whatever Level IV says
#   SE British Columbia valleys: Canadian ecodistricts (National Ecological
#           Framework, Agriculture and Agri-Food Canada), saved in sources/
#
#
# To change a decision, edit the class column of level4_rules.csv
# (mountain, valley_foothill, plains, or mlra) and run this script again.
# Level IV stops at the border, so Canada uses WWF and Level III, plus the ecodistricts below.
#
# The source maps are read from GIS Layers. Output, in this folder:
# montana_ecoregions.gpkg and montana_ecoregions_preview.png.
# Then run scripts/make-basemap-montana.R to redraw the website map.

library(sf)
library(terra)
library(ggplot2)

gis <- "C:/Users/noahg/OneDrive - Montana State University/Noah_Davis/Research/GIS Layers"
site <- if (dir.exists("davis-lab-v2")) "davis-lab-v2" else "." # works from either folder
out <- file.path(site, "scripts/montana-ecoregions")

crs    <- "+proj=lcc +lat_1=45.5 +lat_2=49.5 +lat_0=47 +lon_0=-109.75 +datum=WGS84 +units=m"
window <- c(xmin = -640000, xmax = 560000, ymin = -400000, ymax = 430000) # meters
cell   <- 500    # grid size used to combine the maps, meters
smallest <- 40   # drop patches smaller than this, square km

# Canadian ecodistricts to treat as valley and foothill grassland.
# 1015 = Southern Rocky Mountain Trench, which continues the Tobacco Plains north
canada_valleys <- c(1015)

# Level IV units kept however small they are: isolated peaks such as the
# Sweetgrass Hills, which the smallest-patch rule would otherwise remove
keep_small <- c("17r")

old_s2 <- sf_use_s2(FALSE)
grid <- rast(ext(window[c("xmin", "xmax", "ymin", "ymax")]), resolution = cell, crs = crs)
frame <- st_as_sfc(st_bbox(window[c("xmin", "ymin", "xmax", "ymax")], crs = st_crs(crs)))

# Read a layer near the window and put one of its fields on the grid
on_grid <- function(path, field) {
  x <- st_read(path, quiet = TRUE)[field]
  x[[field]] <- as.character(x[[field]])
  near <- st_as_sfc(st_bbox(st_transform(st_segmentize(st_buffer(frame, 20000), 20000), st_crs(x))))
  x <- suppressMessages(x[lengths(st_intersects(x, near)) > 0, ])
  x <- st_transform(x, crs)
  r <- rasterize(vect(x), grid, field = field)
  as.character(levels(r)[[1]][match(values(r)[, 1], levels(r)[[1]][, 1]), 2])
}

wwf  <- on_grid(file.path(gis, "WWF Eco/2017/Ecoregions2017.shp"), "ECO_NAME")
l3   <- on_grid(file.path(gis, "NA Ecoregions/CEC_Level3/NA_CEC_Eco_Level3.shp"), "NA_L3NAME")
l4   <- on_grid(file.path(gis, "NA Ecoregions/US_Level4/us_eco_l4_no_st.shp"), "US_L4CODE")
mlra <- on_grid(file.path(gis, "MLRA/MLRA_42_2006/mlra_v42.gpkg"), "MLRARSYM")
ecodistrict <- on_grid(file.path(out, "sources/canada_ecodistricts.gpkg"), "ecodistrict")

north    <- "Northern Rockies conifer forests"
south    <- "South Central Rockies forests"
foothill <- "Montana Valley and Foothill grasslands"
short    <- "Northern Shortgrass prairie"

# Level IV rules apply only where WWF has Rockies, foothills, or northern plains,
# so sagebrush basins and other neighbors keep their WWF class
rules <- read.csv(file.path(out, "level4_rules.csv"))
stopifnot(all(rules$class %in% c("mountain", "valley_foothill", "plains", "mlra")))
rule <- rules$class[match(l4, rules$code)]
rule[!wwf %in% c(north, south, foothill, short)] <- NA

grassy_mlra <- mlra %in% c("44", "46")
level3_mountain <- grepl("^(15|16|17|41)", l4)
mixed <- rule %in% "mlra"
rule[mixed] <- ifelse(grassy_mlra[mixed], "valley_foothill",
                      ifelse(level3_mountain[mixed], "mountain", "plains"))

eco <- wwf
eco[rule %in% "valley_foothill"] <- foothill
eco[rule %in% "plains"] <- short
# Mountains WWF had as grassland join the nearer Rockies class
is_mountain <- rule %in% "mountain" & !wwf %in% c(north, south)
eco[is_mountain] <- ifelse(grepl("^(15|41)", l4[is_mountain]), north, south)

eco[ecodistrict %in% canada_valleys] <- foothill

# All 2006 MLRA 44 (Northern Rocky Mountain Valleys) within the Northern Rockies:
# northern Idaho, the lower Clark Fork, and the valleys near Libby
north_valleys <- mlra %in% "44" & eco %in% north
eco[north_valleys] <- foothill

# Split the northern plains at the glacial limit
plains <- eco %in% short
glaciated <- l3 %in% c("Northwestern Glaciated Plains", "Aspen Parkland/Northern Glaciated Plains")
eco[plains] <- ifelse(glaciated[plains], "Glaciated northern plains", "Unglaciated northern plains")

# Grid to polygons: remove specks, then simplify so shared edges stay shared
r <- grid
key <- sort(unique(eco[!is.na(eco)]))
values(r) <- match(eco, key)
r <- sieve(r, threshold = smallest * 1e6 / cell^2, directions = 4)
small <- (l4 %in% keep_small | north_valleys) & !is.na(eco) # peaks and narrow valleys
r[small] <- match(eco[small], key)
p <- st_as_sf(as.polygons(r, dissolve = TRUE))
names(p)[1] <- "id"
p$ecoregion <- key[p$id]
p <- rmapshaper::ms_simplify(p["ecoregion"], keep = 0.12, weighting = 0.9, keep_shapes = TRUE)
p <- st_make_valid(p)
p$area_km2 <- round(as.numeric(st_area(p)) / 1e6)
st_write(p, file.path(out, "montana_ecoregions.gpkg"), delete_dsn = TRUE, quiet = TRUE)

# Preview
borders <- rnaturalearth::ne_download(
  scale = 50, type = "admin_1_states_provinces_lines",
  category = "cultural", returnclass = "sf"
) |>
  st_transform(crs)
places <- data.frame(
  name = c("Kalispell", "Missoula", "Helena", "Bozeman", "Great Falls", "Lewistown",
           "Havre", "Billings", "Miles City", "Glasgow", "Dillon"),
  lon = c(-114.31, -114.0, -112.03, -111.04, -111.3, -109.43, -109.68, -108.5, -105.84, -106.64, -112.63),
  lat = c(48.2, 46.87, 46.6, 45.68, 47.5, 47.06, 48.55, 45.78, 46.41, 48.2, 45.22)
) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_transform(crs)

main <- c("#5f8a77", "#7da287", "#d9c27a", "#c9d3a0", "#ece0a0")
names(main) <- c(north, south, foothill, "Glaciated northern plains", "Unglaciated northern plains")
others <- setdiff(key, names(main))
fills <- c(main, setNames(hcl.colors(length(others), "Pastel 1"), others))

preview <- ggplot(p) +
  geom_sf(aes(fill = ecoregion), colour = NA) +
  geom_sf(data = borders, colour = "grey20", linewidth = 0.3) +
  geom_sf(data = places, size = 0.8) +
  geom_sf_text(data = places, aes(label = name), size = 2.6, vjust = -0.6) +
  scale_fill_manual(values = fills, name = NULL) +
  coord_sf(xlim = window[c("xmin", "xmax")], ylim = window[c("ymin", "ymax")],
           expand = FALSE, crs = crs) +
  theme_void() +
  theme(legend.position = "bottom", legend.text = element_text(size = 7)) +
  guides(fill = guide_legend(ncol = 3))
ggsave(file.path(out, "montana_ecoregions_preview.png"), preview,
       width = 9, height = 8, dpi = 150, bg = "white")

invisible(sf_use_s2(old_s2))
print(st_drop_geometry(p)[order(-p$area_km2), ], row.names = FALSE)
