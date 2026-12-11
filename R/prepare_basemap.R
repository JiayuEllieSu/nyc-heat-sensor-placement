args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  source_file <- args[1]
} else {
  source_file <- tempfile(fileext = ".csv")
  download.file("https://data.cityofnewyork.us/resource/gthc-hcne.csv",
                source_file, mode = "wb", quiet = TRUE)
}

boundaries <- read.csv(source_file, stringsAsFactors = FALSE)
stopifnot(nrow(boundaries) == 5, all(c("the_geom", "boroname") %in% names(boundaries)))

# Simplify each shoreline to within about 40 m using Douglas-Peucker.
simplify_ring <- function(lon, lat, tolerance_km = 0.040) {
  coords <- cbind(lon * 111.195 * cos(40.75 * pi / 180), lat * 111.195)
  keep <- rep(FALSE, nrow(coords))

  split_segment <- function(first, last) {
    keep[c(first, last)] <<- TRUE
    if (last - first < 2L) return()

    middle <- seq(first + 1L, last - 1L)
    edge <- coords[last, ] - coords[first, ]
    offset <- sweep(coords[middle, , drop = FALSE], 2, coords[first, ], "-")
    length_squared <- sum(edge^2)
    fraction <- numeric(length(middle))
    if (length_squared > 0) {
      fraction <- (offset[, 1] * edge[1] + offset[, 2] * edge[2]) / length_squared
      fraction <- pmax(0, pmin(1, fraction))
    }

    distance <- sqrt(rowSums((offset - outer(fraction, edge))^2))
    farthest <- which.max(distance)
    # Keep the farthest shoreline point if a straight line would cut too far inland or offshore.
    if (distance[farthest] > tolerance_km) {
      split_at <- middle[farthest]
      split_segment(first, split_at)
      split_segment(split_at, last)
    }
  }

  split_segment(1L, nrow(coords))
  which(keep)
}

outlines <- list()
for (i in order(boundaries$boroname)) {
  # Each innermost set of parentheses in a WKT multipolygon contains one ring.
  shape <- boundaries$the_geom[i]
  rings <- regmatches(shape, gregexpr("\\([^()]+\\)", shape, perl = TRUE))[[1]]
  for (j in seq_along(rings)) {
    values <- scan(text = gsub("[(),]", " ", rings[j], perl = TRUE), quiet = TRUE)
    coords <- matrix(values, ncol = 2, byrow = TRUE)
    keep <- simplify_ring(coords[, 1], coords[, 2])
    if (length(keep) < 4L) next

    outlines[[length(outlines) + 1L]] <- data.frame(
      borough = boundaries$boroname[i],
      ring = j,
      longitude = round(coords[keep, 1], 5),
      latitude = round(coords[keep, 2], 5)
    )
  }
}

dir.create("data", showWarnings = FALSE)
write.csv(do.call(rbind, outlines), "data/borough_outlines.csv", row.names = FALSE)
