# Build the `thompson_full` and `thompson` datasets shipped with the
# package.
#
# Source: the Water Survey of Canada field-visit record for station
# 08LF051, Thompson River near Spences Bridge, as received from the Water
# Survey (field visits are not published on its Water Level and Flow
# website). The CSV is kept as received, with bilingual headers, except
# for one cell: the uncertainty of the 2018-11-01 gauging read 0.0226 and
# was changed by hand to 2.26. Leigh Sinclair (Water Survey) confirmed that
# the field record reads 2.26% and that 0.0226 was an entry error.
#
# `thompson_full` has every field visit to 2024-11-14; `thompson` is its
# discharge measurements, with the columns a rating curve needs.
#
#   Rscript data-raw/thompson.R

raw_csv <- file.path("data-raw", "08LF0051 field_visits.csv")
raw <- utils::read.csv(
  raw_csv,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM",
  na.strings = "",
  stringsAsFactors = FALSE
)

# English half of a bilingual "English/French" value, in lower case.
english <- function(x) tolower(sub("/.*", "", x))

stopifnot(
  ncol(raw) == 21,
  all(raw[[1]] == "08LF051"),
  all(raw[[3]] == -8),
  # a visit records either a gauge height or a mean gauge height
  all(xor(is.na(raw[[5]]), is.na(raw[[6]])))
)

thompson_full <- tibble::tibble(
  datetime = as.POSIXct(raw[[2]], format = "%Y-%m-%dT%H:%M:%S", tz = "UTC"),
  activity = english(raw[[4]]),
  stage = ifelse(is.na(raw[[5]]), raw[[6]], raw[[5]]),
  discharge = as.numeric(raw[[7]]),
  uncertainty_pct = as.numeric(raw[[21]]),
  rating_table = as.character(raw[[8]]),
  shift = raw[[9]],
  deviation_base = raw[[10]],
  deviation_shifted = raw[[11]],
  control_condition = trimws(raw[[12]]),
  control_remarks = trimws(raw[[13]]),
  remarks = trimws(raw[[14]]),
  width = raw[[15]],
  area = raw[[16]],
  velocity = raw[[17]],
  air_temp = raw[[18]],
  water_temp = raw[[19]],
  approval = english(raw[[20]])
)

# Visits after the first export are left out: many are still provisional.
thompson_full <- thompson_full[
  as.Date(thompson_full$datetime) <= as.Date("2024-11-14"),
]
thompson_full <- thompson_full[order(thompson_full$datetime), ]

# 2002-08-23: an earlier export recorded 635 m^3/s for this gauging, and
# this one records 634. The Water Survey confirmed 634 (December 2026).
#
# Three days have two discharge measurements: 2011-12-13, 2013-05-29 and
# 2019-08-12. The Water Survey confirmed that each is a measurement in its
# own right (December 2026), made by a different method or boat, so
# `thompson` keeps them all.
gauging <- thompson_full$activity == "discharge" &
  thompson_full$discharge > 0
thompson <- tibble::tibble(
  date = as.Date(thompson_full$datetime[gauging]),
  stage = thompson_full$stage[gauging],
  discharge = thompson_full$discharge[gauging],
  uncertainty_pct = thompson_full$uncertainty_pct[gauging],
  rating_table = thompson_full$rating_table[gauging],
  approval = thompson_full$approval[gauging]
)

stopifnot(
  setequal(thompson_full$activity, c("stage", "discharge")),
  setequal(thompson_full$approval, c("final", "provisional")),
  !anyNA(thompson_full$datetime),
  !anyNA(thompson_full$stage),
  nrow(thompson) == 93,
  thompson$discharge[thompson$date == as.Date("2002-08-23")] == 634,
  !anyNA(thompson$discharge)
)

save(
  thompson_full,
  file = file.path("data", "thompson_full.rda"),
  compress = "bzip2"
)
save(thompson, file = file.path("data", "thompson.rda"), compress = "bzip2")
cat(
  "wrote", nrow(thompson_full), "visits and", nrow(thompson), "gaugings\n"
)
