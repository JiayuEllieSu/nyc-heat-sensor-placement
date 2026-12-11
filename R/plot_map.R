sites <- read.csv("results/site_roles.csv", stringsAsFactors = FALSE)
outlines <- read.csv("data/borough_outlines.csv", stringsAsFactors = FALSE)
required <- c("sensor_id", "longitude", "latitude", "borough", "role", "placement")
stopifnot(all(required %in% names(sites)),
          all(sites$role %in% c("Core", "Candidate", "Evaluation")),
          all(sites$placement %in% c("None", "Gap", "Error", "Both")))

# Local coordinates in kilometers keep the scale bar and aspect ratio consistent.
project <- function(lon, lat) {
  data.frame(x = (lon + 73.9) * 111.195 * cos(40.75 * pi / 180),
             y = (lat - 40.75) * 111.195)
}

draw_map <- function() {
  xy <- project(sites$longitude, sites$latitude)
  land <- project(outlines$longitude, outlines$latitude)
  xlim <- range(range(xy$x) + c(-2.1, 2.1), project(-73.99, 40.75)$x)
  ylim <- range(range(xy$y) + c(-2.1, 2.1), project(-73.90, 40.623)$y)
  ink <- "#182C37"
  grey <- "#738482"
  colors <- c(Error = "#006C9B", Gap = "#A64518", Both = "#6A4381")
  shapes <- c(Error = 24, Gap = 23, Both = 23)

  layout(matrix(1:2, nrow = 1), widths = c(1.23, 1))
  par(mar = c(.18, .15, .12, .05), family = "sans", fg = ink, xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim, ylim, asp = 1)

  # NA separates rings so islands and water stay distinct.
  for (borough in unique(outlines$borough)) {
    rows <- which(outlines$borough == borough)
    rings <- split(rows, outlines$ring[rows])
    path <- head(unlist(lapply(rings, c, NA_integer_)), -1L)
    polypath(land$x[path], land$y[path], rule = "evenodd", col = "#F0F1ED",
             border = "#B7BDB9", lwd = .55)
  }

  labels <- project(c(-73.830, -73.972, -73.925, -73.820),
                    c(40.855, 40.770, 40.628, 40.734))
  text(labels, labels = c("Bronx", "Manhattan", "Brooklyn", "Queens"),
       col = "#747E79", cex = .74, font = 3)

  points(xy[sites$role == "Candidate", ], pch = 1, col = grey, cex = .52, lwd = .67)
  points(xy[sites$role == "Evaluation", ], pch = 16, col = grey, cex = .48)
  points(xy[sites$role == "Core", ], pch = 22, col = "white", bg = ink, cex = 1.1, lwd = .9)
  for (rule in names(colors)) {
    selected <- xy[sites$placement == rule, , drop = FALSE]
    if (!nrow(selected)) next
    # A white outline keeps the selected site visible in dense clusters.
    points(selected, pch = shapes[rule], col = "white", bg = "white", cex = 2, lwd = 2.2)
    points(selected, pch = shapes[rule], col = ink, bg = colors[rule], cex = 1.68, lwd = .65)
  }

  left <- par("usr")[1] + .85
  bottom <- par("usr")[3] + .85
  ends <- c(left, left + 5)
  segments(left, bottom, left + 5, bottom, col = ink, lwd = 1.3)
  segments(ends, bottom - .18, ends, bottom + .18, col = ink)
  text(left + 2.5, bottom + .38, "5 km", cex = .72, col = ink, adj = c(.5, 0))
  box(col = "#CBCDC7", lwd = .55)

  par(mar = c(.18, .85, .12, .05))
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  text(0, .89, "Study locations", adj = c(0, .5), font = 2, col = ink, cex = 1.04)

  role_y <- c(.78, .68, .58)
  points(rep(.025, 3), role_y, pch = c(22, 1, 16), cex = c(1.2, .88, .78),
         col = c(ink, grey, grey), bg = c(ink, NA, NA), lwd = .78)
  text(.10, role_y, c("Initial sensors", "Candidate sites", "Evaluation sites"),
       adj = c(0, .5), cex = .92, col = ink)

  segments(0, .493, .89, .493, col = "#C9CFCB", lwd = .6)
  text(0, .407, "One additional sensor", adj = c(0, .5), font = 2, cex = 1.04, col = ink)
  headings <- c(Gap = "Largest geographic gap", Error = "Largest historical error",
                Both = "Both placement rules")
  rule_y <- c(Gap = .302, Error = .145, Both = .302)
  for (rule in names(headings)) {
    selected <- sites[sites$placement == rule, , drop = FALSE]
    if (!nrow(selected)) next
    y <- rule_y[rule]
    points(.025, y, pch = shapes[rule], bg = colors[rule], col = ink, cex = 1.39, lwd = .78)
    text(.10, y, headings[rule], adj = c(0, .5), cex = .91, col = ink)
    name <- paste(selected$sensor_id, selected$borough, sep = ", ")
    text(.10, y - .073, name, adj = c(0, .5), cex = .78, col = "#465A61")
  }
}

dir.create("results", showWarnings = FALSE)
pdf("results/site_map.pdf", width = 6.4, height = 3.75, pointsize = 10.5,
    useDingbats = FALSE, title = "NYC heat-monitoring locations")
tryCatch(draw_map(), finally = dev.off())
svg("results/site_map.svg", width = 6.4, height = 3.75, pointsize = 10.5)
tryCatch(draw_map(), finally = dev.off())
