#Load libraries####
library(tidyverse)
library(aod)
library(tweedie)
library(statmod)
library(ggplot2)
library(cplm)
library(zoo)
library(readr)
library(performance)  # for model diagnostics
library(mgcv)         # used by tweedie for fitting
library(rsample)
library(gridExtra)
library(xtable)
library(dplyr)
library(knitr)
library(stats)
# Load additional libraries if needed
library(corrplot)
library(naniar)     # For missing data visualization
library(ggthemes)   # Optional for nicer themes
library(broom)

#Read the aggregated data set####
data <- read_csv("/home/harrry/Documents/project/data/aggregated_telematics_24vars.csv")
summary(data)


#Data cleaning & Transformation####
# Check missing values
colSums(is.na(data))

# For Gamma and Inverse Gaussian, filter to positive claims only
positive_data <- data %>% filter(AMT_Claim > 0 | NB_Claim > 0)

# Create Total Claim variable (frequency × severity)
data <- data %>%
  mutate(Total_Claim = NB_Claim * AMT_Claim)

# Step 1: Convert categorical variables to factors
data <- data %>%
  mutate(
    Insured.sex = as.factor(Insured.sex),
    Marital = as.factor(Marital),
    Car.use = as.factor(Car.use),
    Region = as.factor(Region)
  )


# Step 2: Fix negative Car.age values
# Either remove them OR replace with 0 (assume new car). We'll remove here:
data <- data %>%
  filter(Car.age >= 0)

# Cap at 99th percentile
cap <- quantile(positive_data$AMT_Claim, 0.99)
positive_data_trimmed <- positive_data %>% filter(AMT_Claim <= cap)

summary(positive_data_trimmed$AMT_Claim)
boxplot(positive_data_trimmed$AMT_Claim, main = "Boxplot After Trimming Outliers")


# Recheck data after cleaning
summary(data$Car.age)
summary(data$AMT_Claim)

#Data visualization####
# Plot 1: Histogram of Number of Claims
p1 <- ggplot(data, aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
  labs(title = "Histogram of Number of Claims", x = "Number of Claims", y = "Count") +
  theme_minimal()

# Plot 2: Histogram of Non-Zero Claim Amounts
p2 <- ggplot(data %>% filter(AMT_Claim > 0), aes(x = AMT_Claim)) +
  geom_histogram(bins = 20, fill = "tomato", color = "black") +
  scale_x_log10(labels = scales::comma) +
  labs(title = "Histogram of Claim Amounts", x = "Claim Amount", y = "Count") +
  theme_minimal()

# Plot 3: Histogram of Total Claims (log scale)
p3 <- ggplot(data %>% filter(Total_Claim > 0), aes(x = Total_Claim)) +
  geom_histogram(bins = 30, fill = "purple", color = "black") +
  scale_x_log10(labels = scales::comma) +
  labs(title = "Histogram of Total Claims ", x = "Total Claim", y = "Count") +
  theme_minimal()

# Arrange all three side by side
grid.arrange(p1, p2, p3, ncol = 3)

#Data Summary####
# Create claim frequency groups
table_frequecy <- data %>%
  mutate(claim_group = cut(
    NB_Claim,
    breaks = c(-1, 0, 1, 2, 3),
    labels = c("0", "1", "2", "3")
  )) %>%
  group_by(claim_group) %>%
  summarise(
    `Number of Policyholders` = n()
  ) %>%
  mutate(
    `Percentage (%)` = round((`Number of Policyholders` / sum(`Number of Policyholders`)) * 100, 2)
  )

# View result
print(table_frequecy)

# Create claim Amount groups
# Filter to positive claims only
positive_claims <- data %>% filter(AMT_Claim > 0)

# Create summary table
table_amount <- data.frame(
  Statistic = c("Min", "1st Quartile", "Median", "Mean", "3rd Quartile", "Max"),
  `Claim Amount (USD)` = round(c(
    min(positive_claims$AMT_Claim),
    quantile(positive_claims$AMT_Claim, 0.25),
    median(positive_claims$AMT_Claim),
    mean(positive_claims$AMT_Claim),
    quantile(positive_claims$AMT_Claim, 0.75),
    max(positive_claims$AMT_Claim)
  ), 2)
)

# View result
print(table_amount)

# Filter for positive total claims only (if needed)
positive_total_claims <- data %>% filter(Total_Claim > 0)

# Create summary statistics table for Total_Claim
summary_total_claim <- data.frame(
  Statistic = c("Min", "1st Quartile", "Median", "Mean", "3rd Quartile", "Max"),
  `Total Claim Amount (USD)` = round(c(
    min(positive_total_claims$Total_Claim, na.rm = TRUE),
    quantile(positive_total_claims$Total_Claim, 0.25, na.rm = TRUE),
    median(positive_total_claims$Total_Claim, na.rm = TRUE),
    mean(positive_total_claims$Total_Claim, na.rm = TRUE),
    quantile(positive_total_claims$Total_Claim, 0.75, na.rm = TRUE),
    max(positive_total_claims$Total_Claim, na.rm = TRUE)
  ), 2)
)

# View the result
print(summary_total_claim)

#Data Split####
data_split <- initial_split(positive_claims, strata = "Total_Claim", prop = 0.8)
data_train <- training(data_split)
data_test <- testing(data_split)

formula_claim <- Total_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
  Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
  Territory + Annualized.pct.time.road + Total.miles.driven + Avg.pct.drive.week + Avg.pct.drive.4hrs +
  Avg.pct.drive.wkday + Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi +
  Avg.sudden.brakes.per.1000mi + Avg.turns.per.1000mi.int.8.12

models <- list(
  Normal = glm(formula_claim, data = data_train, family = gaussian(link = "identity"), offset = log(Duration)),
  `Compound Poisson Gamma` = cpglm(formula_claim, data = data_train, offset = log(Duration)),
  Gamma = glm(formula_claim, data = data_train, family = Gamma(link = "log"), offset = log(Duration)),
  `Inverse Gaussian` = glm(formula_claim, data = data_train, family = gaussian(link = "log"), offset = log(Duration))
)

### Parameter estimations


##trial
# Load required packages
# Extract coefficients from all models
coef_lists <- lapply(models, coef)

# Convert each model's coefficients into a data frame and tag with model name
coef_tables <- lapply(names(coef_lists), function(name) {
  data.frame(
    term = names(coef_lists[[name]]),
    estimate = as.numeric(coef_lists[[name]]),
    Model = name
  )
})

# Combine all into one long-format data frame
coef_df <- bind_rows(coef_tables)

# Convert to wide format: terms as rows, models as columns
coef_latex_table <- coef_df %>%
  pivot_wider(names_from = Model, values_from = estimate)

# View the table in RStudio
View(coef_latex_table)

# Generate LaTeX table code using xtable
xtable(coef_latex_table, digits = 4)  # You can change 'digits' to control decimal precision

####adequacy of the models
# Pearson Chi-Square GOF for all models
pearson_gof_results <- lapply(names(models), function(name) {
  model <- models[[name]]
  pred <- predict(model, type = "response")  # fitted values
  obs <- data_train$Total_Claim              # observed values
  chi_sq <- sum((obs - pred)^2 / pred)       # Pearson Chi-Square statistic
  df <- length(obs) - length(coef(model))    # degrees of freedom
  p_val <- 1 - pchisq(chi_sq, df)            # p-value
  data.frame(Model = name, Chi_Square = chi_sq, DF = df, P_Value = p_val)
})

# Combine into a single table
pearson_gof_table <- do.call(rbind, pearson_gof_results)

# Round numeric columns
pearson_gof_table[, c("Chi_Square", "P_Value")] <- round(pearson_gof_table[, c("Chi_Square", "P_Value")], 4)

# Print result
print(pearson_gof_table)


#Wald Teest
# Function to compute Wald statistics and filter significant predictors
wald_significant <- function(model, model_name, alpha = 0.05) {
  coefs <- summary(model)$coefficients
  wald_stat <- (coefs[, "Estimate"] / coefs[, "Std. Error"])^2
  p_values <- 1 - pchisq(wald_stat, df = 1)
  
  # Filter by significance level
  significant <- p_values < alpha
  
  # Create dataframe of significant predictors only
  data.frame(
    Model = model_name,
    Variable = rownames(coefs)[significant],
    Estimate = round(coefs[significant, "Estimate"], 4),
    Std_Error = round(coefs[significant, "Std. Error"], 4),
    Wald_Statistic = round(wald_stat[significant], 4),
    P_Value = signif(p_values[significant], 4),
    row.names = NULL
  )
}

# Apply to all models and combine
wald_significant_results <- do.call(rbind, lapply(names(models), function(name) {
  wald_significant(models[[name]], name)
}))

# View the table
print(wald_significant_results)

####Selection of the model
# Calculate AIC and BIC for each model
compare_models_aic_bic <- function(model_list, data) {
  compute_aic_bic <- function(model, data) {
    loglik_val <- as.numeric(logLik(model))
    k <- length(coef(model))
    n <- nrow(data)
    aic <- -2 * loglik_val + 2 * k
    bic <- -2 * loglik_val + k * log(n)
    return(c(AIC = aic, BIC = bic))
  }
  
  results <- lapply(names(model_list), function(name) {
    vals <- compute_aic_bic(model_list[[name]], data)
    data.frame(Model = name, AIC = round(vals["AIC"], 2), BIC = round(vals["BIC"], 2))
  })
  
  # Combine and sort by AIC
  result_df <- do.call(rbind, results)
  result_df <- result_df[order(result_df$AIC), ]
  rownames(result_df) <- NULL
  return(result_df)
}

aic_bic_table <- compare_models_aic_bic(models, data_train)
print(aic_bic_table)

#Parameter Estimates of the Reduced Compound Poisson Gamma Model
# Reduced formula using only significant predictors based on full model results
# Replace the variable names below with the English-formatted significant predictors from your earlier table
reduced_formula <- Total_Claim ~ Car.age + Car.use + Credit.score +
  Years.noclaims + Annualized.pct.time.road + Avg.pct.drive.4hrs +
  Mean.days.used.week + Avg.sudden.accel.per.1000mi + Avg.sudden.brakes.per.1000mi

# Fit the reduced Compound Poisson Gamma model
reduced_cpg_model <- cpglm(reduced_formula, data = data_train, offset = log(Duration))

# View summary of the model
summary(reduced_cpg_model)

# Extract log-likelihood
loglik <- as.numeric(logLik(reduced_cpg_model))  # often correct even if AIC isn't

# Count number of estimated parameters
k <- length(coef(reduced_cpg_model))

# Manual AIC calculation
manual_aic <- -2 * loglik + 2 * k

# Output
cat("Manual AIC for reduced CPG model:", round(manual_aic, 2), "\n")

#--- PREDICTING TOTAL CLAIM COST PER POLICYHOLDER USING TWEEDIE GLM ---#

# Predict on test set using reduced Compound Poisson Gamma model
test_predictions <- data.frame(
  Actual = data_test$Total_Claim,
  Predicted = predict(reduced_cpg_model, newdata = data_test, type = "response")
)

# Add policy ID or create an index for clarity
test_predictions$Policy_ID <- 1:nrow(test_predictions)

# Compute prediction error metrics
mse <- mean((test_predictions$Actual - test_predictions$Predicted)^2)
mae <- mean(abs(test_predictions$Actual - test_predictions$Predicted))

cat("Mean Squared Error (MSE):", round(mse, 2), "\n")
cat("Mean Absolute Error (MAE):", round(mae, 2), "\n")

#Choosing model
model_claim <- models$`Compound Poisson Gamma`

predict_claim <- predict(model_claim, newdata = data_test, type = "response")


#Accuracy####
# Calculate the Mean Squared Error (MSE) 
mse <- mean((reduced_cpg_model$residuals)^2)
mse

# Calculate the Mean Absolute Error (MAE)
mae <- mean(abs(reduced_cpg_model$residuals))
mae

mape <- mean(abs(test_predictions$Actual - test_predictions$Predicted) / test_predictions$Actual) * 100

print(mape)

# Histogram of actual total claim costs
p1 <- ggplot(test_predictions, aes(x = Actual)) +
  geom_histogram(fill = "blue", color = "black", bins = 30, alpha = 0.7) +
  labs(title = "Distribution of Actual Total Claim Costs", x = "Actual Total Claim", y = "Frequency") +
  theme_minimal()

# Histogram of predicted total claim costs
p2 <- ggplot(test_predictions, aes(x = Predicted)) +
  geom_histogram(fill = "green", color = "black", bins = 30, alpha = 0.7) +
  labs(title = "Distribution of Predicted Total Claim Costs", x = "Predicted Total Claim", y = "Frequency") +
  theme_minimal()

# Display side by side
grid.arrange(p1, p2, ncol = 2)

resid(reduced_cpg_model, type = "response")
mae <- mean(abs(resid(reduced_cpg_model, type = "response")))
print(mae)


# Compute summary statistics for claim frequency (N)
summary_freq <- data.frame(
  Variable = "N",
  Min = min(data$NB_Claim),
  Q1 = quantile(data$NB_Claim, 0.25),
  Median = median(data$NB_Claim),
  Mean = mean(data$NB_Claim),
  Q3 = quantile(data$NB_Claim, 0.75),
  Max = max(data$NB_Claim),
  Variance = var(data$NB_Claim)
)

summary_total <- data.frame(
  Variable = "S",
  Min = min(data$Total_Claim),
  Q1 = quantile(data$Total_Claim, 0.25),
  Median = median(data$Total_Claim),
  Mean = mean(data$Total_Claim),
  Q3 = quantile(data$Total_Claim, 0.75),
  Max = max(data$Total_Claim),
  Variance = var(data$Total_Claim)
)

summary_table <- bind_rows(summary_freq, summary_total)
summary_table <- summary_table %>%
  mutate(across(where(is.numeric), \(x) round(x, 2)))
print(summary_table)




