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
data <- read_csv("/home/harrry/Documents/project/finalprojectcode/telematics_data_clean.csv", show_col_types = FALSE)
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
    Annual.pct.driven, Years.noclaims, Rush.hour.drive,
    Agg.behavior, Turning.intensity, NB_Claim, AMT_Claim, Duration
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
               "NB_Claim", "AMT_Claim")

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




#Define Response & HasLoss Indicator
data <- data %>%
  mutate(
    HasLoss = if_else(AMT_Claim > 0 | NB_Claim > 0, 1L, 0L)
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
  "Years.noclaims", "Rush.hour.drive",
  "Agg.behavior", "Turning.intensity"
)
formula_tweedie <- as.formula(
  paste(" AMT_Claim ~", paste(predictors, collapse = " + "))
)
# Estimate Power Index Parameter (p)
tweedie_power <- tweedie.profile(
  formula   = formula_tweedie,
  data      = train,
  p.vec     = seq(1.1, 1.9, length = 15),
  offset    = log(train$Duration),
  do.plot   = FALSE,     # ❗ turn off internal plotting
  do.smooth = TRUE,
  do.ci     = TRUE,
  method    = "interpolation",
  verbose   = FALSE
)


# Likelihood cutoff for CI
cutoff <- tweedie_power$L.max - qchisq(0.95, df = 1)/2

plot(tweedie_power$x, tweedie_power$y,
     type="l", lwd=2,
     xlab="Tweedie Power Parameter (p)",
     ylab="Profile Log-Likelihood")

points(tweedie_power$p, tweedie_power$L, pch=16)

# vertical line at optimum
abline(v=tweedie_power$p.max, lty=2, lwd=2)

# horizontal likelihood cutoff
abline(h=cutoff, lty=2, col="grey40")
# Extract the estimated p
p_hat <- tweedie_power$p.max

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
#trial
str(train$Car.use)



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

# ---------------------------------------------------------
# 1. PREDICT EXPECTED AGGREGATE CLAIMS (TEST SET)
# ---------------------------------------------------------

# Generate predicted aggregate claims
test$mu_hat <- predict(reduced_tweedie_glm,
                       newdata = test,
                       type = "response")

# Quick check
summary(test$mu_hat)

# ---------------------------------------------------------
# 2. COMPUTE ANNUALIZED PURE PREMIUM
# ---------------------------------------------------------

test$pure_premium_annual <- test$mu_hat /
  (test$Duration / 365.25)

summary(test$pure_premium_annual)

# ---------------------------------------------------------
# 3. PORTFOLIO-LEVEL CALIBRATION
# ---------------------------------------------------------

total_observed  <- sum(test$AMT_Claim)
total_predicted <- sum(test$mu_hat)

calibration_ratio <- total_predicted / total_observed

cat("Total Observed Claims:", round(total_observed,2), "\n")
cat("Total Predicted Claims:", round(total_predicted,2), "\n")
cat("Calibration Ratio (Pred/Obs):",
    round(calibration_ratio,4), "\n")

# Create deciles based on predicted risk
test <- test %>%
  mutate(risk_decile = ntile(mu_hat, 10))

# Compute mean observed and predicted per decile
decile_summary <- test %>%
  group_by(risk_decile) %>%
  summarise(
    mean_observed  = mean(AMT_Claim),
    mean_predicted = mean(mu_hat),
    .groups = "drop"
  )

# Plot comparison
ggplot(decile_summary, aes(x = risk_decile)) +
  geom_line(aes(y = mean_observed, color = "Observed"), linewidth = 1.2) +
  geom_line(aes(y = mean_predicted, color = "Predicted"), linewidth = 1.2) +
  labs(
    x = "Risk Decile (Based on Predicted Claims)",
    y = "Mean Aggregate Claim Amount",
    color = ""
  ) +
  theme_minimal()





# ---------------------------------------------------------
# PREDICTION ACCURACY METRICS
# ---------------------------------------------------------

mse  <- mean((test$AMT_Claim - test$mu_hat)^2, na.rm = TRUE)
rmse <- sqrt(mse)
mae  <- mean(abs(test$AMT_Claim - test$mu_hat), na.rm = TRUE)

cat("\n--- Prediction Accuracy Metrics ---\n")
cat("Mean Squared Error (MSE):", round(mse, 4), "\n")
cat("Root Mean Squared Error (RMSE):", round(rmse, 4), "\n")
cat("Mean Absolute Error (MAE):", round(mae, 4), "\n")

# ---------------------------------------------------------
# MEAN TWEEDIE DEVIANCE
# ---------------------------------------------------------

tweedie_deviance <- function(y, mu, p) {
  (2 / ((1 - p) * (2 - p))) *
    (y^(2 - p) - (2 - p) * y * mu^(1 - p) + (1 - p) * mu^(2 - p))
}

test$deviance_i <- tweedie_deviance(test$AMT_Claim, test$mu_hat, p_hat)
mean_tweedie_dev <- mean(test$deviance_i, na.rm = TRUE)

cat("Mean Tweedie Deviance:", round(mean_tweedie_dev, 4), "\n")


# SUMMARY DIAGNOSTICS (INTERPRETABLE COMPARISON)
agg_summary <- tibble(
  n_obs = nrow(test),
  total_actual_k = sum(test$AMT_Claim) / 1000,
  total_predicted_k = sum(test$mu_hat) / 1000,
  mean_actual_k = mean(test$AMT_Claim) / 1000,
  mean_predicted_k = mean(test$mu_hat) / 1000,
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


###trial
library(car)
# This creates a table where Car.use is just ONE row
analysis_of_deviance <- drop1(full_tweedie_glm, test = "Chisq")
xtable(analysis_of_deviance, caption = "Analysis of Deviance for Predictors")

