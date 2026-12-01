# creating a dataset with depth-only observations thinned to every 1 minute
# Movebank link:
# https://datarepository.movebank.org/entities/datapackage/4c7988df-b55e-48f9-b227-46fbc0004fc8

# Command line to isolate a single individual from large csv
# csvgrep -c "individual-local-identifier" -m "4405883" Sperm\ whales\ Gulf\ of\ California\ 2007-2008-accessory.csv > extract.csv

library(sf)
library(ggplot2)
theme_set(theme_bw())

keep_id <- 4405883

raw1 <- read.csv("Sperm whales Gulf of California 2007-2008-gps.csv")
#raw2 <- read.csv("Sperm whales Gulf of California 2007-2008-accessory.csv/extract.csv")
raw2 <- read.csv("Sperm whales Gulf of California 2007-2008-accessory.csv")

######################
## Process GPS data ##
######################
data1 <- raw1[,c(12, 3, 4, 5, 6)] |>
  na.omit() |>
  setNames(c("ID", "time", "lon", "lat", "hdop")) |>
  subset(ID == keep_id)
data1$time <- as.POSIXct(data1$time, tz = "PST")

# Get Easting-Northing positions (in meters)
points_sf <- st_as_sf(data1, coords = c("lon", "lat"), crs = 4326)
points_utm <- st_coordinates(
  st_transform(points_sf, crs = st_crs("+proj=utm +zone=10")))
data1$x <- points_utm[,1] - min(points_utm[,1])
data1$y <- points_utm[,2] - min(points_utm[,2])

ggplot(data1, aes(lon, lat)) +
  geom_point() +
  geom_path() +
  coord_map()

ggplot(data1, aes(x, y)) +
  geom_point() +
  geom_path() +
  coord_equal()

########################
## Process depth data ##
########################

# Keep only whale 4405883
raw2_whale <- subset(
  raw2,
  individual.local.identifier == keep_id
)

# Keep one depth observation every minute
thin_factor <- 1 * 60

data2 <- raw2_whale[seq(1, nrow(raw2_whale), by = thin_factor), c(8, 3, 4)] |>
  setNames(c("ID", "time", "depth"))
data2$time <- as.POSIXct(data2$time, tz = "PST")

ggplot(data2[1:200, ],aes(time, depth)) +
  geom_point() +
  geom_line()


#######################
## Combine data sets ##
#######################
data <- merge(data1, data2, all = TRUE)
head(data, 50)
data$time <- format(data$time, "%Y-%m-%d %H:%M:%S")
write.csv(x = data, file = "sperm_whale_processed_1MinDepthYMD.csv", row.names = FALSE)
