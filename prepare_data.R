# NYC Hyperlocal Temperature Monitoring, July and August 2018 and 2019
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1) stop("Usage: Rscript prepare_data.R [output_folder]")
out_dir <- if (length(args)) args[1] else "data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(180, getOption("timeout")), digits = 15)

years <- c(2018, 2019)
endpoint <- "https://data.cityofnewyork.us/resource/qdq3-9eqn.csv"
site_fields <- c("sensor_id", "latitude", "longitude", "borough", "ntacode", "install_type")
row_limit <- 50000

summer_url <- function(year) {
  group <- paste(c(site_fields, "day"), collapse = ",")
  # The daily maximum is the highest hourly mean at that sensor.
  select <- c(group, "max(airtemp) as tmax_f", "count(*) as n_rows",
              "count(airtemp) as n_hours", "count(distinct hour) as n_unique_hours")
  date_range <- "day >= '%d-07-01T00:00:00' AND day < '%d-09-01T00:00:00'"
  query <- c("$select" = paste(select, collapse = ","),
             "$where" = sprintf(date_range, year, year),
             "$group" = group, "$limit" = row_limit, "$order" = "sensor_id,day")

  keys <- vapply(names(query), URLencode, character(1), reserved = TRUE)
  values <- vapply(query, URLencode, character(1), reserved = TRUE)
  paste0(endpoint, "?", paste(keys, values, sep = "=", collapse = "&"))
}

read_summer <- function(url) {
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path))
  download.file(url, path, mode = "wb", quiet = TRUE)
  days <- read.csv(path, stringsAsFactors = FALSE)
  required <- c(site_fields, "day", "tmax_f", "n_rows", "n_hours", "n_unique_hours")
  stopifnot(all(required %in% names(days)), nrow(days) > 0, nrow(days) < row_limit)

  # A full day has one nonmissing temperature for each of the 24 hours.
  days$date <- as.Date(substr(days$day, 1, 10))
  days$complete <- with(days, n_rows == 24 & n_hours == 24 &
                              n_unique_hours == 24 & is.finite(tmax_f))
  days
}

urls <- vapply(years, summer_url, character(1))
summers <- lapply(urls, read_summer)
observations <- do.call(rbind, summers)
summer_dates <- function(year) {
  seq(as.Date(paste0(year, "-07-01")), as.Date(paste0(year, "-08-31")), by = "day")
}
calendar <- lapply(years, summer_dates)
dates <- do.call(c, calendar)

# Keep sensors that stayed at the same site and mount for both full summers.
complete_site <- function(days) {
  metadata <- unique(days[site_fields])
  nrow(metadata) == 1 && all(complete.cases(metadata)) &&
    nrow(days) == length(dates) && setequal(days$date, dates) && all(days$complete)
}
by_sensor <- split(observations, observations$sensor_id)
keep <- vapply(by_sensor, complete_site, logical(1))
panel <- observations[observations$sensor_id %in% names(keep)[keep], ]

stations <- unique(panel[site_fields])
stations <- stations[order(stations$sensor_id, method = "radix"), ]
daily <- panel[c("sensor_id", "date", "tmax_f")]
daily <- daily[order(daily$sensor_id, daily$date, method = "radix"), ]
stopifnot(nrow(stations) > 0, !anyDuplicated(stations[c("latitude", "longitude")]),
          !anyDuplicated(daily[c("sensor_id", "date")]),
          nrow(daily) == nrow(stations) * length(dates))

counts <- data.frame(
  year = years,
  source_sensor_ids = vapply(summers, function(x) length(unique(x$sensor_id)), integer(1)),
  source_site_days = vapply(summers, nrow, integer(1)),
  complete_site_days = vapply(summers, function(x) sum(x$complete), integer(1)),
  retained_sites = nrow(stations),
  retained_site_days = nrow(stations) * lengths(calendar)
)
queries <- data.frame(year = years, url = urls)
write.csv(stations, file.path(out_dir, "stations.csv"), row.names = FALSE)
write.csv(daily, file.path(out_dir, "daily_maxima.csv"), row.names = FALSE)
write.csv(counts, file.path(out_dir, "preparation_counts.csv"), row.names = FALSE)
write.csv(queries, file.path(out_dir, "source_queries.csv"), row.names = FALSE)
message(sprintf("Retained %d sites and %d daily maxima.", nrow(stations), nrow(daily)))
