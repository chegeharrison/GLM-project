# Load essential libraries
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

#Read the aggregated data set####
data <- read_csv("/home/harrry/Documents/project/data/telematics_data.csv")
summary(data)
#str(data)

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
p1 <- data %>%
  filter(NB_Claim > 0) %>%                         # Remove zeros
  mutate(log_NB_Claim = log(NB_Claim)) %>%         # Take log
  ggplot(aes(x = log_NB_Claim)) +
  geom_histogram(binwidth = 0.5, fill = "skyblue", color = "black") +
  labs(title = "Histogram of Log(No. of Claims)", x = "Log(Number of Claims)",
       y = "Count") + theme_minimal()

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
table_summary <- data %>%
  mutate(claim_group = cut(
    NB_Claim,
    breaks = c(-1, 0, 1, 2, 3, Inf),
    labels = c("0", "1", "2", "3", "4+")
  )) %>%
  group_by(claim_group) %>%
  summarise(
    `Number of Policyholders` = n(),
    `Percentage (%)` = round(n() / nrow(data) * 100, 2),
    `Mean Claim Severity` = round(mean(AMT_Claim[AMT_Claim > 0], na.rm = TRUE), 2)
  )

# Fix 0s: For group "0", mean severity should be 0
table_summary <- table_summary %>%
  mutate(`Mean Claim Severity` = ifelse(claim_group == "0", 0, `Mean Claim Severity`))

# View the final table
print(table_summary)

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

# Create a new variable for claim severity per policyholder
positive_claims <- positive_claims %>%
  mutate(Claim_Severity = AMT_Claim)

# Group by number of claims (frequency) and compute mean severity
severity_by_frequency <- positive_claims %>%
  group_by(NB_Claim) %>%
  summarise(
    Count = n(),
    Mean_Severity = mean(Claim_Severity),
    Median_Severity = median(Claim_Severity),
    SD_Severity = sd(Claim_Severity)
  ) %>%
  arrange(NB_Claim)
# Print the table
print(severity_by_frequency)

# Filter for positive total claims only (if needed)
positive_total_claims <- data %>% filter(Total_Claim > 0)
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

### Parameter estimations
# Extract model
cpglm_model <- models[["Compound Poisson Gamma"]]

# Extract coefficient summary
cpglm_summary <- summary(cpglm_model)

# Convert to clean data frame
cpg_df <- as.data.frame(cpglm_summary$coefficients) %>%
  tibble::rownames_to_column("Variable") %>%
  rename(
    Estimate = Estimate,
    `Std. Error` = `Std. Error`,
    `p-value` = `Pr(>|t|)`
  )

# Filter significant parameters
cpg_significant <- cpg_df %>% 
  filter(`p-value` < 0.05)

# Print LaTeX table (5 columns + 1 = 6 digits entries)
print(
  xtable::xtable(
    cpg_significant,
    caption = "Significant Parameter Estimates for the Compound Poisson Gamma Model (p < 0.05)",
    label = "tab:cpg_significant_params",
    digits = c(0, 0, 4, 4, 4, 4)  # Now 6 values = 1 for rownames + 5 for columns
  ),
  include.rownames = FALSE
)

####adequacy of the models
# Define full model from the model list
full_model <- models[["Compound Poisson Gamma"]]

# Fit null model with only intercept
null_model <- cpglm(Total_Claim ~ 1, data = data_train, offset = log(Duration))

# Residual and null deviances
residual_dev <- deviance(full_model)
null_dev <- deviance(null_model)

# Compare
deviance_diff <- null_dev - residual_dev
df_diff <- null_model$df.residual - full_model$df.residual
p_val <- pchisq(deviance_diff, df = df_diff, lower.tail = FALSE)

# Output results
cat("Null Deviance: ", round(null_dev, 2), "\n")
cat("Residual Deviance: ", round(residual_dev, 2), "\n")
cat("Deviance Difference: ", round(deviance_diff, 2), "\n")
cat("Degrees of Freedom Difference: ", df_diff, "\n")
cat("p-value: ", round(p_val, 4), "\n")

#Wald Teest
# Extract variable names from the model
term_labels <- names(coef(full_model))

# Initialize a list to store test results
wald_results <- lapply(1:length(term_labels), function(term) {
  test <- wald.test(Sigma = vcov(full_model), b = coef(full_model), Terms = term)
  data.frame(
    Term = term_labels[term],
    Chi_Square = round(test$result$chi2[1], 3),
    df = test$result$chi2[2],
    p_value = round(test$result$chi2[3], 4)
  )
})

# Combine into a single data frame
wald_summary <- do.call(rbind, wald_results)
rownames(wald_summary) <- NULL
# Display the summary
print(wald_summary)

# Filter significant variables
wald_significant <- wald_summary %>%
  filter(p_value < 0.05) %>%
  rename(
    `Test Statistic` = Chi_Square,
    `p-value` = p_value
  )

# Ensure degrees of freedom is an integer (if not already)
wald_significant$df <- as.integer(wald_significant$df)

# Print as LaTeX table
print(
  xtable::xtable(
    wald_significant,
    caption = "Wald Test Results for Significant Predictors in the Compound Poisson Gamma Model",
    label = "tab:wald_significant",
    digits = c(0, 0, 4, 0, 4)  # Controls number formatting
  ),
  include.rownames = FALSE
)
# Reduced formula using only significant predictors based on full model results
reduced_formula <- Total_Claim ~ Car.age + Car.use + Credit.score +
  Years.noclaims + Annualized.pct.time.road + Avg.pct.drive.4hrs + Avg.sudden.accel.per.1000mi + Avg.sudden.brakes.per.1000mi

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

#Accuracy####
# Calculate the Mean Squared Error (MSE) 
mse <- mean((reduced_cpg_model$residuals)^2)
mse
# Compute individual Tweedie deviances
p <- summary(reduced_cpg_model)$p
deviances <- tweedie.dev(y = test_predictions$Actual, mu = test_predictions$Predicted, power = p)

# Mean deviance
mean_deviance <- mean(deviances)
print(mean_deviance)




####testing
library(dplyr)
library(e1071)
# Claim Frequency Summary
freq_stats <- data %>%
  summarise(
    Min = min(NB_Claim),
    Q1 = quantile(NB_Claim, 0.25),
    Median = median(NB_Claim),
    Mean = mean(NB_Claim),
    Q3 = quantile(NB_Claim, 0.75),
    Max = max(NB_Claim),
    Variance = var(NB_Claim),
    Skewness = skewness(NB_Claim),
    Kurtosis = kurtosis(NB_Claim)
  )

# Claim Severity Summary (only for non-zero claims)
sev_stats <- data %>%
  filter(AMT_Claim > 0) %>%
  summarise(
    Min = min(AMT_Claim),
    Q1 = quantile(AMT_Claim, 0.25),
    Median = median(AMT_Claim),
    Mean = mean(AMT_Claim),
    Q3 = quantile(AMT_Claim, 0.75),
    Max = max(AMT_Claim),
    Variance = var(AMT_Claim),
    Skewness = skewness(AMT_Claim),
    Kurtosis = kurtosis(AMT_Claim)
  )

agg_stats <- data %>%
  mutate(Aggregate_Claim = NB_Claim * AMT_Claim) %>%
  summarise(
    Min = min(Aggregate_Claim),
    Median = median(Aggregate_Claim),
    Mean = mean(Aggregate_Claim),
    Max = max(Aggregate_Claim),
    Variance = var(Aggregate_Claim),
    Skewness = skewness(Aggregate_Claim),
    Kurtosis = kurtosis(Aggregate_Claim)
  )


freq_stats
sev_stats
agg_stats






