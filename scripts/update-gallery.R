# Run this after adding photos. From the site folder (davis-lab-v2):
#   source("scripts/update-gallery.R")
#
# To add a photo:
#   1. Put the original in photos-original/ and run this script.
#   2. Add the new .webp with its caption and coordinates to data/photopoints.yaml.
#      Add blank "ecoregion:", "elevation:", "koppen:" and "precip:" lines too;
#      fill them in to override.
#      Put *asterisks* around scientific names in captions.
#   3. Run this script again to look up its ecoregion.

site <- if (dir.exists("davis-lab-v2")) "davis-lab-v2" else "." # works from either folder
source(file.path(site, "scripts/process-photos.R"), local = new.env())
source(file.path(site, "scripts/photo-ecoregions.R"), local = new.env())
