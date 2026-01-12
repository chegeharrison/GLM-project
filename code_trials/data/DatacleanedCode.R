# =========================================================
# 📦 Step 1: Load Libraries and Data
# =========================================================
library(dplyr)
library(CASdatasets)

# Load the dataset
data(catelematic13)
df <- catelematic13
view(df)
str(df)
# 📘 Step 2: Define Traditional Variables
# =========================================================
traditional_vars <- c(
  "Duration", "Insured.age", "Insured.sex", "Car.age", "Marital",
  "Car.use", "Credit.score", "Region", "Annual.miles.drive",
  "Total.miles.driven", "Annual.pct.driven", "Years.noclaims"
)

# =========================================================
# 📗 Step 3: Create Telematics Summary Variables
# =========================================================
df_summary <- df %>%
  mutate(
    # 1️⃣ Weekly driving intensity (average % driven per day)
    Avg.weekly.drive = rowMeans(select(., Pct.drive.mon:Pct.drive.sun), na.rm = TRUE),
    
    # 2️⃣ Night driving behavior (average % of trips between 2–4 hours)
    Night.drive = rowMeans(select(., Pct.drive.2hrs:Pct.drive.4hrs), na.rm = TRUE),
    
    # 3️⃣ Rush hour exposure (average % of driving in rush hours)
    Rush.hour.drive = rowMeans(select(., Pct.drive.rush.am, Pct.drive.rush.pm), na.rm = TRUE),
    
    # 4️⃣ Aggressiveness index (average accelerations + brakings)
    Agg.behavior = rowMeans(select(., starts_with("Accel.")), na.rm = TRUE) +
      rowMeans(select(., starts_with("Brake.")), na.rm = TRUE),
    
    # 5️⃣ Turning intensity (average left and right turn intensity)
    Turning.intensity = rowMeans(
      select(., starts_with("Left.turn.intensity"), starts_with("Right.turn.intensity")),
      na.rm = TRUE
    )
  )

# =========================================================
# 📘 Step 4: Select Key Variables + Responses
# =========================================================
df_final <- df_summary %>%
  select(all_of(traditional_vars),Avg.weekly.drive,
          Night.drive, Rush.hour.drive,
         Agg.behavior, Turning.intensity,
         NB_Claim, AMT_Claim)

# =========================================================
# 📘 Step 5: Handle Missing Values and Create Aggregate Claim
# =========================================================
df_final <- df_final %>%
  mutate(
    NB_Claim = ifelse(is.na(NB_Claim), 0, NB_Claim),
    AMT_Claim = ifelse(is.na(AMT_Claim), 0, AMT_Claim),
    Aggregate_Claim = AMT_Claim / Duration
  ) %>%
  mutate(Aggregate_Claim = ifelse(!is.finite(Aggregate_Claim), 0, Aggregate_Claim))

# =========================================================
# 📊 Step 6: Quick Sanity Check
# =========================================================
summary(df_final$Aggregate_Claim)
cat("✅ Proportion of zero claims:", round(mean(df_final$AMT_Claim == 0) * 100, 2), "%\n")

# =========================================================
# 📁 Step 7: Export Clean Dataset for Modeling
# =========================================================
write.csv(df_final, "cleaned_telematics_claims.csv", row.names = FALSE)
cat("🎯 Clean dataset saved as 'cleaned_telematics_claims.csv'\n")
