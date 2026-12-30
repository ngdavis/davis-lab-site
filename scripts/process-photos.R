# Crop photos to one shape, resize, and save as WebP under 1 MB.
#
# 1. Put original photos in davis-lab-v2/photos-original/
# 2. From the site folder (davis-lab-v2):  source("scripts/process-photos.R")
# 3. Results go to static/images/. Originals are never changed.

library(magick)

site <- if (dir.exists("davis-lab-v2")) "davis-lab-v2" else "." # works from either folder
in_dir    <- file.path(site, "photos-original")
out_dir   <- file.path(site, "static/images")
aspect    <- 3 / 2    # width / height; matches the gallery
max_width <- 1800     # pixels; smaller photos are not enlarged
max_bytes <- 1e6      # 1 MB
overwrite <- FALSE    # TRUE replaces files already in out_dir

# Which part to keep when cropping (default "center"). "north" keeps the top,
# "south" the bottom, "west" the left, "east" the right. Name by original file.
keep <- c(
  # "IMG_1234.jpg" = "south"
)

process_photo <- function(path) {
  name <- tolower(gsub("\\s+", "_", tools::file_path_sans_ext(basename(path))))
  out <- file.path(out_dir, paste0(name, ".webp"))
  if (file.exists(out) && !overwrite) {
    message("Skipped (already exists): ", out)
    return(invisible())
  }

  img <- image_read(path) |> image_orient()
  info <- image_info(img)

  # Largest rectangle of the requested shape that fits in the photo
  w <- min(info$width, round(info$height * aspect))
  h <- round(w / aspect)
  gravity <- if (basename(path) %in% names(keep)) keep[[basename(path)]] else "center"

  img <- img |>
    image_crop(geometry_area(w, h), gravity = gravity) |>
    image_repage()
  if (w > max_width) img <- image_resize(img, paste0(max_width, "x"))
  img <- image_strip(img) # removes metadata, including GPS location

  # Lower the quality, then the size, until the file is small enough
  quality <- 85
  repeat {
    image_write(img, out, format = "webp", quality = quality)
    if (file.size(out) < max_bytes) break
    if (quality > 70) {
      quality <- quality - 5
    } else {
      img <- image_resize(img, "90%")
    }
  }

  final <- image_info(image_read(out))
  message(sprintf("%s: %d x %d, %.0f KB, quality %d",
                  out, final$width, final$height, file.size(out) / 1000, quality))
}

photos <- list.files(in_dir, pattern = "\\.(jpe?g|png|tiff?|webp|heic)$",
                     ignore.case = TRUE, full.names = TRUE)
if (length(photos) == 0) message("No photos found in ", in_dir)
invisible(lapply(photos, process_photo))
