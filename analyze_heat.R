invisible(Sys.setlocale("LC_COLLATE", "C"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
dir.create("results", showWarnings = FALSE)

save_table <- function(x, filename) {
  write.csv(x, file.path("results", filename), row.names = FALSE, na = "")
}

stations <- read.csv("data/stations.csv", stringsAsFactors = FALSE)
sites <- stations[stations$install_type == "Street Tree", ]
sites <- sites[order(sites$sensor_id), ]
rownames(sites) <- sites$sensor_id

daily <- read.csv("data/daily_maxima.csv", stringsAsFactors = FALSE)
daily <- daily[daily$sensor_id %in% sites$sensor_id, ]
stopifnot(!anyDuplicated(sites$sensor_id), !anyDuplicated(daily[c("date", "sensor_id")]))

# One row per day and one column per sensor.
summer_temperatures <- function(year) {
  first <- as.Date(paste0(year, "-07-01"))
  last <- as.Date(paste0(year, "-08-31"))
  days <- as.character(seq(first, last, by = "day"))
  records <- daily[daily$date %in% days, ]
  temperatures <- matrix(NA_real_, length(days), nrow(sites),
                         dimnames = list(days, sites$sensor_id))
  day_index <- match(records$date, days)
  site_index <- match(records$sensor_id, sites$sensor_id)
  temperatures[cbind(day_index, site_index)] <- records$tmax_f
  stopifnot(all(is.finite(temperatures)))
  temperatures
}

train <- summer_temperatures(2018)
test <- summer_temperatures(2019)
hot_cutoff <- 90
min_hot_days <- 5L

# Haversine distances between sensors, in kilometers.
lat <- sites$latitude * (pi / 180)
lon <- sites$longitude * (pi / 180)
a <- sin(outer(lat, lat, "-") / 2)^2 +
     outer(cos(lat), cos(lat)) * sin(outer(lon, lon, "-") / 2)^2
km <- 2 * 6371.0088 * asin(sqrt(a))
dimnames(km) <- list(sites$sensor_id, sites$sensor_id)
stopifnot(all(km[upper.tri(km)] > 0))

# Start with the most central sampled site in each borough.
boroughs <- split(sites$sensor_id, sites$borough)
central_sites <- vapply(boroughs, function(ids) {
  ids[which.min(rowMeans(km[ids, ids, drop = FALSE]))]
}, character(1))

estimate_temps <- function(temperatures, active, targets) {
  distances <- km[active, targets, drop = FALSE]
  stopifnot(all(distances > 0))
  # A sensor twice as far away gets one quarter of the weight.
  weights <- 1 / distances^2
  weights <- sweep(weights, 2, colSums(weights), "/")
  temperatures[, active, drop = FALSE] %*% weights
}

choose_network <- function(seed, random_start = FALSE) {
  set.seed(seed)
  core <- central_sites
  if (random_start) {
    core <- vapply(boroughs, function(ids) sample(ids, 1), character(1))
  }

  # Split within each borough so both rules are tested on the same withheld sites.
  candidates <- character()
  for (ids in boroughs) {
    remaining <- setdiff(ids, core)
    candidates <- c(candidates, sample(remaining, length(remaining) %/% 2))
  }
  candidates <- sort(candidates)
  evaluation <- setdiff(sites$sensor_id, c(core, candidates))

  measured <- train[, candidates, drop = FALSE]
  hot <- measured >= hot_cutoff
  error <- abs(estimate_temps(train, core, candidates) - measured)
  # Score each candidate only on days that reached 90°F at that site.
  error[!hot] <- NA_real_
  scores <- data.frame(
    sensor_id = candidates,
    nearest_core_km = apply(km[core, candidates, drop = FALSE], 2, min),
    training_hot_days = colSums(hot),
    hot_day_mae_f = colMeans(error, na.rm = TRUE),
    row.names = NULL
  )
  eligible <- scores[scores$training_hot_days >= min_hot_days, ]
  stopifnot(nrow(eligible) > 0)

  # Candidates are sorted by ID, which breaks ties in either ranking.
  gap_site <- eligible$sensor_id[which.max(eligible$nearest_core_km)]
  error_site <- eligible$sensor_id[which.max(eligible$hot_day_mae_f)]
  list(core = unname(core), candidates = candidates, evaluation = evaluation,
       gap_site = gap_site, error_site = error_site, scores = scores)
}

predict_network <- function(network, temperatures = test, targets = network$evaluation) {
  active <- list(Baseline = network$core,
                 Gap = c(network$core, network$gap_site),
                 Error = c(network$core, network$error_site))
  lapply(active, function(ids) estimate_temps(temperatures, ids, targets))
}

score_network <- function(measured, predictions, cutoff) {
  hot <- measured >= cutoff
  hot_days <- sum(hot)
  cool_days <- sum(!hot)
  rows <- lapply(names(predictions), function(method) {
    estimate <- predictions[[method]]
    flagged <- estimate >= cutoff
    misses <- sum(hot & !flagged)
    false_alarms <- sum(!hot & flagged)
    data.frame(
      method = method, threshold_f = cutoff, site_days = length(measured),
      observed_hot = hot_days, observed_cool = cool_days,
      hits = sum(hot & flagged), misses = misses, false_alarms = false_alarms,
      correct_negatives = sum(!hot & !flagged),
      miss_pct = 100 * misses / hot_days, false_alarm_pct = 100 * false_alarms / cool_days,
      mae_f = mean(abs(measured - estimate))
    )
  })
  do.call(rbind, rows)
}

network <- choose_network(2026)
predictions <- predict_network(network)
measured <- test[, network$evaluation, drop = FALSE]

roles <- sites
roles$role <- "Evaluation"
roles[network$core, "role"] <- "Core"
roles[network$candidates, "role"] <- "Candidate"
roles$placement <- "None"
roles[network$gap_site, "placement"] <- "Gap"
roles[network$error_site, "placement"] <- "Error"
if (network$gap_site == network$error_site) roles[network$gap_site, "placement"] <- "Both"
save_table(roles, "site_roles.csv")
save_table(merge(network$scores, sites, by = "sensor_id"), "candidate_scores.csv")

metrics <- lapply(c(hot_cutoff, 88, 92), function(cutoff) {
  score_network(measured, predictions, cutoff)
})
metrics <- do.call(rbind, metrics)
stopifnot(all(metrics$hits + metrics$misses == metrics$observed_hot),
          all(metrics$false_alarms + metrics$correct_negatives == metrics$observed_cool))
save_table(metrics, "event_metrics.csv")

paired <- expand.grid(date = rownames(measured), sensor_id = colnames(measured),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
paired$observed_f <- as.vector(measured)
for (method in names(predictions)) {
  paired[[paste0(tolower(method), "_f")]] <- as.vector(predictions[[method]])
}
save_table(paired, "heldout_predictions.csv")

hot <- measured >= hot_cutoff
observed_hot <- rowSums(hot)
misses_by_day <- sapply(predictions, function(estimate) rowSums(hot & estimate < hot_cutoff))
save_table(data.frame(date = rownames(measured), observed_hot, misses_by_day), "daily_misses.csv")

# Keep all sites together in each seven-day bootstrap block.
n_days <- nrow(measured)
block_length <- 7L
set.seed(202612L)
bootstrap_days <- replicate(2000, {
  starts <- sample.int(n_days, ceiling(n_days / block_length), replace = TRUE)
  blocks <- outer(seq_len(block_length) - 1L, starts - 1L, "+")
  (blocks[seq_len(n_days)] %% n_days) + 1L
})

compare_misses <- function(first, second) {
  difference <- misses_by_day[, first] - misses_by_day[, second]
  draws <- apply(bootstrap_days, 2, function(days) {
    denominator <- sum(observed_hot[days])
    if (denominator == 0) return(NA_real_)
    100 * sum(difference[days]) / denominator
  })
  bounds <- quantile(draws, c(.025, .975), na.rm = TRUE, names = FALSE)
  data.frame(first = first, second = second, difference_pp = 100 * sum(difference) / sum(observed_hot),
             low_pp = bounds[1], high_pp = bounds[2], valid_draws = sum(is.finite(draws)))
}
intervals <- rbind(compare_misses("Error", "Gap"), compare_misses("Error", "Baseline"),
                   compare_misses("Gap", "Baseline"))
save_table(intervals, "paired_intervals.csv")

# Repeat both placement rules with 50 different starting networks.
layouts <- lapply(seq_len(50), function(seed) {
  layout <- choose_network(seed, random_start = TRUE)
  observed <- test[, layout$evaluation, drop = FALSE]
  scores <- score_network(observed, predict_network(layout), hot_cutoff)
  rownames(scores) <- scores$method
  data.frame(
    seed = seed, core = paste(layout$core, collapse = " | "),
    gap_site = layout$gap_site, error_site = layout$error_site,
    observed_hot = scores["Baseline", "observed_hot"],
    baseline_misses = scores["Baseline", "misses"], gap_misses = scores["Gap", "misses"],
    error_misses = scores["Error", "misses"], gap_false_alarms = scores["Gap", "false_alarms"],
    error_false_alarms = scores["Error", "false_alarms"],
    difference_pp = scores["Error", "miss_pct"] - scores["Gap", "miss_pct"]
  )
})
layouts <- do.call(rbind, layouts)
save_table(layouts, "alternate_layouts.csv")

# Match the baseline's 2018 false-alarm rate using the unselected candidates.
cal_sites <- setdiff(network$candidates, c(network$gap_site, network$error_site))
cal_predictions <- predict_network(network, train, cal_sites)
cool <- train[, cal_sites, drop = FALSE] < hot_cutoff
target_count <- sum(cal_predictions$Baseline[cool] >= hot_cutoff)
stopifnot(target_count > 0, target_count < sum(cool))

cutoffs <- vapply(cal_predictions, function(estimate) {
  ranked <- sort(estimate[cool], decreasing = TRUE)
  # Put the cutoff halfway between the last flagged estimate and the next one.
  mean(ranked[c(target_count, target_count + 1L)])
}, numeric(1))
cutoffs["Baseline"] <- hot_cutoff

calibrated <- lapply(names(predictions), function(method) {
  cutoff <- cutoffs[[method]]
  flagged <- predictions[[method]] >= cutoff
  data.frame(
    method = method, observed_cutoff_f = hot_cutoff, prediction_cutoff_f = cutoff,
    training_false_alarm_pct = 100 * mean(cal_predictions[[method]][cool] >= cutoff),
    misses = sum(hot & !flagged), false_alarms = sum(!hot & flagged),
    miss_pct = 100 * mean(!flagged[hot]), false_alarm_pct = 100 * mean(flagged[!hot])
  )
})
save_table(do.call(rbind, calibrated), "calibrated_metrics.csv")
writeLines(capture.output(sessionInfo()), "results/R_session.txt")

print(roles[roles$placement != "None", ])
print(metrics[metrics$threshold_f == hot_cutoff, ])
print(intervals)
print(table(error_minus_gap = sign(layouts$difference_pp)))
