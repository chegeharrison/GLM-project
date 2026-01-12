# Load necessary libraries
library(dplyr)
library(readr)

# Read the original data
data <- read_csv("Documents/project/data/telematics_syn-032021.csv")

# Select the 11 traditional variables
traditional_vars <- c(
  "Duration", "Insured.age", "Insured.sex", "Car.age", "Marital",
  "Car.use", "Credit.score", "Region", "Annual.miles.drive",
  "Years.noclaims", "Territory"
)

# Aggregate telematics features
data_agg <- data %>%
  mutate(
    Annualized.pct.time.road = Annual.pct.driven,
    Total.miles.driven = Total.miles.driven,
    Avg.pct.drive.week = rowMeans(select(., starts_with("Pct.drive."))[c("Pct.drive.mon", "Pct.drive.tue", "Pct.drive.wed", "Pct.drive.thr", "Pct.drive.fri")], na.rm = TRUE),
    Avg.pct.drive.4hrs = Pct.drive.4hrs,
    Avg.pct.drive.wkday = Pct.drive.wkday,
    Avg.pct.drive.wkend = Pct.drive.wkend,
    Avg.pct.drive.rush = rowMeans(select(., `Pct.drive.rush am`, `Pct.drive.rush pm`), na.rm = TRUE),
    Mean.days.used.week = Avgdays.week,
    Avg.sudden.accel.per.1000mi = rowMeans(select(., starts_with("Accel.")), na.rm = TRUE),
    Avg.sudden.brakes.per.1000mi = rowMeans(select(., starts_with("Brake.")), na.rm = TRUE),
    Avg.turns.per.1000mi.int.8.12 = rowMeans(select(., starts_with("Left.turn.intensity"), starts_with("Right.turn.intensity"))[c("Left.turn.intensity08", "Left.turn.intensity09", "Left.turn.intensity10", "Left.turn.intensity11", "Left.turn.intensity12",
                                                                                                                                  "Right.turn.intensity08", "Right.turn.intensity09", "Right.turn.intensity10", "Right.turn.intensity11", "Right.turn.intensity12")], na.rm = TRUE)
  ) %>%
  select(all_of(traditional_vars),
         Annualized.pct.time.road,
         Total.miles.driven,
         Avg.pct.drive.week,
         Avg.pct.drive.4hrs,
         Avg.pct.drive.wkday,
         Avg.pct.drive.wkend,
         Avg.pct.drive.rush,
         Mean.days.used.week,
         Avg.sudden.accel.per.1000mi,
         Avg.sudden.brakes.per.1000mi,
         Avg.turns.per.1000mi.int.8.12,
         NB_Claim, AMT_Claim)

# Save to new CSV
write_csv(data_agg, "aggregated_telematics_24vars.csv")
View(data_agg)
write_csv(data_agg, "/home/harrry/Documents/project/data/aggregated_telematics_24vars.csv")

