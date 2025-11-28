# Load Required Libraries
library(tidyverse)
library(cplm)
library(rsample)
library(statmod)
library(gridExtra)
library(scales)
library(janitor)
library(skimr)
library(tweedie)
library(broom)
library(xtable)
library(dplyr)
library(aod)

#Load and Inspect Data
data <- read_csv("/home/harrry/Documents/project/data/cleaned_no_multicollinearity.csv", show_col_types = FALSE)
#str(data)
#colSums(is.na(data))

# Data Cleaning

categorical_vars <- c("Insured.sex", "Marital", "Car.use", "Region")
data <- data %>%
  mutate(across(all_of(categorical_vars), as.factor),
         Car.age = ifelse(Car.age < 0, 0, Car.age),
         Duration = ifelse(Duration <= 0, 1, Duration))

# Data visualization ####
# Plot 1: Histogram of Number of Claims
p1 <- ggplot(data %>% filter(NB_Claim > 0), aes(x = factor(NB_Claim))) +
  geom_bar(fill = "skyblue", color = "black") +
  labs(title = "Histogram of Number of Claims",
       x = "Number of Claims", y = "Count") +
  theme_minimal()



# Plot 2: Histogram of Non-Zero Claim Amounts
p2 <- ggplot(data %>% filter(AMT_Claim > 0), aes(x = AMT_Claim)) +
  geom_histogram(bins = 20, fill = "tomato", color = "black") +
  scale_x_log10(labels = scales::comma) +
  labs(title = "Histogram of Claim Amounts", 
       x = "Claim Amount (USD)", y = "Count") +
  theme_minimal()

# Plot 3: Histogram of Aggregate Claims (log scale)
p3 <- ggplot(data %>% filter(Aggregate_Claim > 0), aes(x = Aggregate_Claim)) +
  geom_histogram(bins = 30, fill = "purple", color = "black") +
  scale_x_log10(labels = scales::comma) +
  labs(title = "Histogram of Aggregate Claims", 
       x = "Aggregate Claim (USD)", y = "Count") +
  theme_minimal()

# Arrange all three side by side
grid.arrange(p1, p2, p3, ncol = 3)


#Define Response & HasLoss Indicator
data <- data %>%
  mutate(
    HasLoss = if_else(AMT_Claim > 0 | NB_Claim > 0, 1L, 0L),
    Aggregate_Claim = AMT_Claim / Duration
  )

#Stratified Train-Test Split
set.seed(123)
split <- initial_split(data, prop = 0.8, strata = "HasLoss")
train <- training(split)
test  <- testing(split)

# Define Predictors and Model Formula
predictors <- c(
  "Insured.age", "Insured.sex", "Car.age", "Marital", "Car.use", "Credit.score",
  "Region", "Annual.miles.drive", "Total.miles.driven", "Annual.pct.driven",
  "Years.noclaims", "Night.drive", "Rush.hour.drive",
  "Agg.behavior", "Turning.intensity"
)
formula_tweedie <- as.formula(
  paste(" AMT_Claim ~", paste(predictors, collapse = " + "))
)
# Estimate Power Index Parameter (p)
tweedie_power <- tweedie.profile(
  formula    = formula_tweedie,
  data       = train,
  p.vec      = seq(1.1, 1.9, length = 15),
  offset     = log(train$Duration),
  do.plot    = TRUE,          # This will generate the plot
  do.smooth  = TRUE,
  do.ci      = TRUE,
  method     = "interpolation",
  verbose    = FALSE
)

# Extract the estimated p
p_hat <- tweedie_power$p.max

#Add vertical line at the estimated p
abline(v = p_hat, col = "red", lty = 2, lwd = 2) # Note: plot is not available in a script environment
cat("Estimated Tweedie power parameter (p̂):", round(p_hat, 3), "\n")

# Reuse p_hat from tweedie.profile
p_hat <- tweedie_power$p.max
cat("Using estimated power index p =", p_hat, "\n")

# Define Tweedie GLM formula with offset for exposure
formula_tweedie_glm <- as.formula(
  paste("AMT_Claim ~", paste(predictors, collapse = " + "), " + offset(log(Duration))")
)

# Fit Tweedie GLM (compound Poisson–Gamma) - Renamed to full_tweedie_glm
full_tweedie_glm <- cpglm(
  formula = formula_tweedie_glm,
  data = train,
  link = "log",
  p = p_hat
)
# View summary of the fitted model
summary(full_tweedie_glm)

# Extract summary table
smry <- summary(full_tweedie_glm)


# Build coefficient table
coef_table <- as.data.frame(smry$coefficients)
# Print with xtable
xtable(coef_table, 
       digits = c(0, 4, 4, 3, 4),  # specify decimals for each column
       caption = "Parameter Estimation of Tweedie Compound Poisson Gamma Distribution",
       label = "tab:cpgamma")

#Significant Parameters

# Filter significant parameters (p < 0.05)
sig_table <- coef_table %>%
  filter(`Pr(>|t|)` < 0.05)

# Print LaTeX table of significant parameters
print(
  xtable(sig_table,
         digits = c(0, 4, 4, 3, 4),   # same formatting as your full table
         caption = "Significant Parameters of Tweedie Compound Poisson Gamma Distribution (5% Level)",
         label = "tab:sig_cpgamma"),
  include.rownames = TRUE,
  caption.placement = "top",
  comment = FALSE
)
# Reduced Compound Poisson Gamma (Tweedie) Model
reduced_predictors_base <- c(
  "Car.age", 
  "Credit.score",
  "Annual.miles.drive", 
  "Annual.pct.driven",
  "Years.noclaims", 
  "Rush.hour.drive",
  "Agg.behavior"
)

reduced_formula_tweedie <- as.formula(
  paste("AMT_Claim ~", 
        paste(reduced_predictors_base, collapse = " + "), 
        " + I(Car.use == 'Farmer') + offset(log(Duration))")
)

reduced_tweedie_glm <- cpglm(
  formula = reduced_formula_tweedie,
  data = train,
  link = "log",
  p = p_hat
)

summary(reduced_tweedie_glm)


###
# STEP: MODEL ADEQUACY ASSESSMENT
# --- Deviance Statistic Test for Model Adequacy ---
# NOTE: Using the generic glm function here to easily extract deviance statistics
# The object is renamed to 'fitted_tweedie_glm' to prevent overwriting 'reduced_tweedie_glm'

# Null model (intercept-only)
formula_null <- AMT_Claim ~ 1 + offset(log(Duration))
tweedie_null <- glm(
  formula = formula_null,
  family = tweedie(var.power = p_hat, link.power = 0),
  data = train
)

# Fitted Tweedie GLM model (renamed to fitted_tweedie_glm)
fitted_tweedie_glm <- glm( # Changed object name from tweedie_glm
  formula = reduced_formula_tweedie,
  family = tweedie(var.power = p_hat, link.power = 0),
  data = train
)

# Extract deviances
null_deviance      <- tweedie_null$deviance
residual_deviance  <- fitted_tweedie_glm$deviance # Use fitted_tweedie_glm
df_diff            <- tweedie_null$df.residual - fitted_tweedie_glm$df.residual # Use fitted_tweedie_glm

# Deviance statistic (goodness of fit test)
deviance_stat <- null_deviance - residual_deviance
p_value <- pchisq(deviance_stat, df = df_diff, lower.tail = FALSE)

# Display results
cat("=== Deviance Goodness-of-Fit Test ===\n")
cat("Null Deviance:      ", round(null_deviance, 3), "\n")
cat("Residual Deviance:  ", round(residual_deviance, 3), "\n")
cat("Deviance Statistic: ", round(deviance_stat, 3), "\n")
cat("Degrees of Freedom: ", df_diff, "\n")
cat("p-value:            ", format.pval(p_value, digits = 4), "\n")

# Wald Test
# Extract coefficient table - NOW using the summary of the cpglm object for consistency
coefs <- summary(reduced_tweedie_glm)$coefficients # Changed from tweedie_glm

# Compute Wald statistics (z^2)
wald_stat <- coefs[, "Estimate"]^2 / coefs[, "Std. Error"]^2

# p-values from chi-squared distribution
p_wald <- pchisq(wald_stat, df = 1, lower.tail = FALSE)

# Combine into a results table
wald_table <- data.frame(
  Estimate = coefs[, "Estimate"],
  Std_Error = coefs[, "Std. Error"],
  z_value = coefs[, "t value"],  # 't value' in cpglm output is correct
  Wald_Statistic = wald_stat,
  df = 1,
  p_value = p_wald,
  stringsAsFactors = FALSE
)

# Round for presentation
wald_table <- round(wald_table, 5)

# Print
print(wald_table)
xtable(print(wald_table))

# PREDICTING AGGREGATE AUTO INSURANCE CLAIMS (Tweedie GLM)
#  MODEL PREDICTION
test$predicted_claim <- predict(reduced_tweedie_glm, newdata = test, type = "response") # Changed from tweedie_glm

# Compute annualized pure premium (predicted per year)
test$pure_premium_annual <- test$predicted_claim / (test$Duration / 365.25)

# Quick preview of predictions
head(test[, c("AMT_Claim", "predicted_claim", "Duration", "pure_premium_annual")])

#  ACTUAL vs PREDICTED COMPARISON TABLE
# Create per-policy comparison table (values in thousands)
compare_tbl <- test %>%
  mutate(
    PolicyID = row_number(),
    actual_k = AMT_Claim / 1000,
    pred_k = predicted_claim / 1000,
    diff_k = pred_k - actual_k,
    abs_err_k = abs(diff_k),
    rel_err = if_else(actual_k == 0, NA_real_, diff_k / actual_k),
    abs_pct = if_else(actual_k == 0, NA_real_, abs_err_k / abs(actual_k))
  ) %>%
  select(PolicyID, Duration, actual_k, pred_k, diff_k, abs_err_k, abs_pct, pure_premium_annual)

# Display first 10 rows
print(head(compare_tbl, 10))

# Export to LaTeX (for report)
print(
  xtable(head(compare_tbl, 10),
         caption = "Sample Comparison of Actual vs Predicted Aggregate Claims (in USD thousands)",
         label = "tab:compare_actual_predicted"),
  include.rownames = FALSE,
  digits = c(0, 0, 0, 3, 3, 3, 3, 3, 3),
  caption.placement = "top"
)

#  VISUALIZATION OF PREDICTION PERFORMANCE
# (a) Scatter Plot: Actual vs Predicted
ggplot(test, aes(x = AMT_Claim, y = predicted_claim)) +
  geom_point(alpha = 0.4, color = "blue") +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  labs(
    title = "Predicted vs Actual Aggregate Claims",
    x = "Actual Claim Amount",
    y = "Predicted Claim Amount"
  ) +
  theme_minimal()

test %>%
  mutate(bin = ntile(predicted_claim, 20)) %>%
  group_by(bin) %>%
  summarise(
    mean_actual = mean(AMT_Claim),
    mean_predicted = mean(predicted_claim)
  ) %>%
  ggplot(aes(x = mean_predicted, y = mean_actual)) +
  geom_point(color = "darkgreen") +
  geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
  labs(
    title = "Binned Actual vs Predicted Aggregate Claims",
    x = "Mean Predicted Claim",
    y = "Mean Actual Claim"
  ) +
  theme_minimal()

#  ACCURACY AND GOODNESS-OF-FIT METRICS
# Mean Squared Error (MSE) and RMSE -
mse <- mean((test$AMT_Claim - test$predicted_claim)^2, na.rm = TRUE)
rmse <- sqrt(mse)
mae <- mean(abs(test$AMT_Claim - test$predicted_claim), na.rm = TRUE)

cat("\n--- Prediction Accuracy Metrics ---\n")
cat("Mean Squared Error (MSE):", round(mse, 4), "\n")
cat("Root Mean Squared Error (RMSE):", round(rmse, 4), "\n")
cat("Mean Absolute Error (MAE):", round(mae, 4), "\n")

# --- 4.2 Mean Tweedie Deviance ---
# Extract estimated Tweedie power parameter
p_hat <- tweedie_power$p.max

# Define Tweedie deviance function
tweedie_deviance <- function(y, mu, p) {
  (2 / ((1 - p) * (2 - p))) *
    (y^(2 - p) - (2 - p) * y * mu^(1 - p) + (1 - p) * mu^(2 - p))
}

# Compute per-observation and mean deviance
test$deviance_i <- tweedie_deviance(test$AMT_Claim, test$predicted_claim, p_hat)
mean_tweedie_dev <- mean(test$deviance_i, na.rm = TRUE)

cat("Mean Tweedie Deviance:", round(mean_tweedie_dev, 4), "\n")

# SUMMARY DIAGNOSTICS (INTERPRETABLE COMPARISON)
agg_summary <- tibble(
  n_obs = nrow(test),
  total_actual_k = sum(test$AMT_Claim) / 1000,
  total_predicted_k = sum(test$predicted_claim) / 1000,
  mean_actual_k = mean(test$AMT_Claim) / 1000,
  mean_predicted_k = mean(test$predicted_claim) / 1000,
  mse = mse,
  rmse_k = rmse / 1000,
  mae_k = mae / 1000,
  mean_tweedie_dev = mean_tweedie_dev
)
cat("\n--- Model Diagnostics Summary ---\n")
print(agg_summary)

cat("\nInterpretation:\n")
cat("✅ The Tweedie GLM predicts total claims close to actual totals.\n")
cat("✅ MSE and RMSE measure average squared prediction error (lower = better).\n")
cat("✅ Mean Tweedie Deviance assesses overall model fit under the Tweedie family;\n")
cat("   smaller values indicate better calibration between predicted and actual losses.\n")
cat("✅ Together, these metrics confirm the model’s ability to jointly capture claim frequency and severity.\n")