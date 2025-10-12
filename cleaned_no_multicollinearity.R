# =========================================================
# 📦 Step 1: Load required libraries
# =========================================================
library(dplyr)
library(car)
library(corrplot)
library(readr)

data <- read_csv("/home/harrry/Documents/project/data/cleaned_telematics_claims.csv", show_col_types = FALSE)
# =========================================================
# 📘 Step 2: Prepare your data
# =========================================================
# Assuming your dataset is called 'data'
df_vif <- data %>%
  mutate(across(c(Insured.sex, Marital, Car.use, Region), as.factor))

# Convert factors into dummy variables for numeric VIF check
df_vif_numeric <- df_vif %>%
  select(-NB_Claim, -AMT_Claim) %>%   # exclude response variables
  mutate(across(where(is.factor), as.numeric))

# =========================================================
# 📊 Step 3: Correlation matrix for numeric variables
# =========================================================
num_vars <- df_vif_numeric %>% select(where(is.numeric))
cor_matrix <- cor(num_vars, use = "pairwise.complete.obs")

# Visualize correlations
corrplot(cor_matrix, method = "color", tl.cex = 0.6, number.cex = 0.6, type = "upper")

# =========================================================
# 📈 Step 4: Fit linear model to compute VIF
# =========================================================
# We use AMT_Claim as the dependent variable
lm_all <- lm(
  AMT_Claim ~ .,
  data = df_vif %>% select(-NB_Claim)  # exclude claim count
)

# Check for aliasing first
alias(lm_all)

# Compute Variance Inflation Factors
vif_values <- car::vif(lm_all)

cat("\n📊 Variance Inflation Factors (VIF):\n")
print(round(vif_values, 2))

# Identify variables with potential multicollinearity
high_vif <- names(vif_values[vif_values > 5])
if (length(high_vif) > 0) {
  cat("\n⚠️ Variables with possible multicollinearity (VIF > 5):\n")
  print(high_vif)
} else {
  cat("\n✅ No severe multicollinearity detected (all VIF < 5)\n")
}

# =========================================================
# 📁 Step 5: Save clean variable set (if desired)
# =========================================================
# Drop any high-VIF variables (if found)
if (length(high_vif) > 0) {
  df_clean <- df_vif %>% select(-all_of(high_vif))
} else {
  df_clean <- df_vif
}

# Save clean dataset
write.csv(df_clean, "cleaned_no_multicollinearity.csv", row.names = FALSE)
cat("\n🎯 Clean dataset saved as 'cleaned_no_multicollinearity.csv'\n")
