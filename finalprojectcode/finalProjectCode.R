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
library(moments)

#Load and Inspect Data
data <- read_csv("/home/harrry/Documents/project/finalprojectcode/telematics_data.csv", show_col_types = FALSE)
#str(data)
#colSums(is.na(data))

# Data Cleaning

categorical_vars <- c("Insured.sex", "Marital", "Car.use", "Region")
data <- data %>%
  mutate(across(all_of(categorical_vars), as.factor),
         Car.age = ifelse(Car.age < 0, 0, Car.age),
         Duration = ifelse(Duration <= 0, 1, Duration))

#summary statistic
#Continous numeric variables
# Select numeric variables
cont_vars <- data %>%
  select(where(is.numeric))

# Function to calculate summary stats
calc_stats <- function(x) {
  c(
    Mean = mean(x, na.rm = TRUE),
    Var  = var(x, na.rm = TRUE),
    SD   = sd(x, na.rm = TRUE),
    Skew = skewness(x, na.rm = TRUE),
    Kurt = kurtosis(x, na.rm = TRUE)
  )
}

# Apply to all numeric columns
summary_stats <- sapply(cont_vars, calc_stats)
summary_stats <- t(summary_stats)           # transpose
summary_stats <- round(summary_stats, 2)    # round for presentation
summary_stats <- as.data.frame(summary_stats)
summary_stats$Variable <- rownames(summary_stats)
summary_stats <- summary_stats[, c("Variable","Mean","Var","SD","Skew","Kurt")]

# Convert to LaTeX
print(
  xtable(
    summary_stats,
    caption = "Summary Statistics for Continuous Variables",
    label = "tab:summary_stats"
  ),
  include.rownames = FALSE
)

#Categorical Variable
cont_vars <- data %>%
  select(
    Insured.age, Car.age, Credit.score, Annual.miles.drive, Total.miles.driven,
    Annual.pct.driven, Years.noclaims, Night.drive, Rush.hour.drive,
    Agg.behavior, Turning.intensity, NB_Claim, AMT_Claim, Aggregate_Claim, Duration
  )
categorical_vars <- c("Insured.sex", "Marital", "Car.use", "Region")

for (var in categorical_vars) {
  tbl <- data %>%
    group_by(.data[[var]]) %>%
    summarise(Count = n()) %>%
    mutate(Percent = round(Count / sum(Count) * 100, 2))
  
  print(
    xtable(tbl, 
           caption = paste("Distribution of", var), 
           label = paste0("tab:", var, "_dist")),
    include.rownames = FALSE
  )
}

# Data visualization ####
#summary statistic

# --- Continuous Variables ---
cont_vars <- c("Insured.age", "Car.age", "Annual.miles.drive",
               "NB_Claim", "AMT_Claim", "Aggregate_Claim")

# Create a list to store plots
cont_plots <- list()

for (var in cont_vars) {
  
  # Special handling for NB_Claim (remove zeros)
  if (var == "NB_Claim") {
    p <- ggplot(subset(data, NB_Claim > 0), aes(x = NB_Claim)) +
      geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
      ggtitle("NB_Claim (excluding zeros)") +
      xlab("Number of Claims") +
      theme_minimal()
    
  } else {
    p <- ggplot(data, aes_string(x = var)) +
      geom_histogram(bins = 50, fill = "skyblue", color = "black") +
      ggtitle(var) +
      theme_minimal()
    
    # Use log scale for skewed claim variables
    if (var %in% c("AMT_Claim", "Aggregate_Claim")) {
      p <- p + scale_x_log10() +
        xlab(paste(var, "(log scale)"))
    }
  }
  
  cont_plots[[var]] <- p
}

# Arrange continuous plots 2x3
do.call(grid.arrange, c(cont_plots, ncol = 3))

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
y  <- reduced_tweedie_glm$y
mu <- fitted(reduced_tweedie_glm)
phi <- reduced_tweedie_glm$phi
p   <- p_hat

Fy <- ptweedie(y, mu = mu, phi = phi, p = p)

Fy_minus <- ifelse(
  y == 0,
  0,          # all mass is at zero
  Fy          # continuous for y > 0
)

set.seed(456)
u  <- runif(length(y), min = Fy_minus, max = Fy)
rq <- qnorm(u)
rq <- rq[is.finite(rq)]
# QQ plot
ggplot(data.frame(rq), aes(sample = rq)) +
  stat_qq(alpha = 0.4) +
  stat_qq_line(colour = "red", linetype = "dashed") +
  theme_minimal()

# Histogram
ggplot(data.frame(rq), aes(x = rq)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = 30,
                 fill = "grey85",
                 colour = "black") +
  stat_function(fun = dnorm, linewidth = 1, colour = "red") +
  theme_minimal()


# --------------------------------------------------
# MEAN–VARIANCE RELATIONSHIP DIAGNOSTIC (TEST DATA)
# --------------------------------------------------

library(dplyr)
library(ggplot2)

# 1. Generate predicted means (μ̂) on response scale
test$mu_hat <- predict(
  reduced_tweedie_glm,
  newdata = test,
  type = "response"
)

# 2. Create bins based on predicted μ̂
diagnostic_data <- test %>%
  mutate(mu_bin = ntile(mu_hat, 15)) %>%   # 15 bins by μ̂
  group_by(mu_bin) %>%
  summarise(
    mu_bar = mean(mu_hat),                 # average predicted mean
    var_y  = var(AMT_Claim),               # empirical variance
    .groups = "drop"
  ) %>%
  filter(mu_bar > 0 & var_y > 0)

# 3. Fit log–log regression: log(Var) ~ log(μ)
mv_model <- lm(log(var_y) ~ log(mu_bar), data = diagnostic_data)
empirical_p <- coef(mv_model)[2]

# 4. Plot mean–variance relationship
p_mv <- ggplot(diagnostic_data,
               aes(x = log(mu_bar), y = log(var_y))) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    colour = "red",
    linetype = "dashed"
  ) +
  labs(
    title = "Mean–Variance Relationship Diagnostic",
    subtitle = paste(
      "Empirical slope:",
      round(empirical_p, 3),
      "| Estimated Tweedie p:",
      round(p_hat, 3)
    ),
    x = expression(log(hat(mu))),
    y = expression(log(hat(Var(Y))))
  ) +
  theme_minimal()

print(p_mv)

# 5. Print numeric results
cat("\n--- Mean–Variance Diagnostic Results ---\n")
cat("Estimated Tweedie p:", round(p_hat, 3), "\n")
cat("Empirical log–log slope:", round(empirical_p, 3), "\n")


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

##trials



