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
library(corrplot)
library(naniar)     # For missing data visualization
library(ggthemes)   # Optional for nicer themes
library(broom)

#Read the aggregated data set####
data <- read_csv("Documents/project/data/aggregated_telematics_24vars.csv")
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
print(coef_latex_table)

# Generate LaTeX table code using xtable
#xtable(coef_latex_table, digits = 4)  # You can change 'digits' to control decimal precision

####adequacy of the models
## Deviance-Based Goodness-of-Fit (GOF) Testing for All Models
## GLM models (Normal, Gamma, Inverse Gaussian) have built-in deviance. However, the
## Compound Poisson Gamma model (`cpglm`) does not have those built in deviance.
## Therefore, we handle it separately.

# Step 1: Specify names of GLM-type models (excluding cpglm)
glm_model_names <- setdiff(names(models), "Compound Poisson Gamma")

# Step 2: Compute deviance-based chi-square test statistics and p-values
# for GLM-type models using: 
gof_deviance_results <- lapply(glm_model_names, function(name) {
  model <- models[[name]]
  
  # Extract deviance components
  null_dev <- model$null.deviance
  resid_dev <- model$deviance
  df <- model$df.null - model$df.residual
  
  # Compute Chi-Square test statistic and p-value
  chisq <- null_dev - resid_dev
  p_val <- pchisq(chisq, df = df, lower.tail = FALSE)
  
  # Return result as a data frame
  data.frame(
    Model = name,
    Chi_Square = round(chisq, 2),
    DF = df,
    P_Value = round(p_val, 4)
  )
})
gof_deviance_table <- do.call(rbind, gof_deviance_results)
## Step 4: Handle Compound Poisson Gamma model separately
## The cpglm object does not contain null.deviance or df.null,
## so we simulate the null model manually and compute the difference
## in deviance between the full and null models.

# Fit null model with only intercept and offset
null_cpg_model <- cpglm(Total_Claim ~ 1, data = data_train, offset = log(Duration))

# Compute deviance-like test statistic
cpg_chisq <- deviance(null_cpg_model) - deviance(models[["Compound Poisson Gamma"]])

# Degrees of freedom = number of predictors in the full model
cpg_df <- length(coef(models[["Compound Poisson Gamma"]])) - 1  # subtract intercept

# Compute p-value
cpg_pval <- pchisq(cpg_chisq, df = cpg_df, lower.tail = FALSE)

# Store result in a consistent format
cpg_result <- data.frame(
  Model = "Compound Poisson Gamma",
  Chi_Square = round(cpg_chisq, 2),
  DF = cpg_df,
  P_Value = round(cpg_pval, 4)
)

## -------------------------------------------------------------------
## Step 5: Combine all results into a single GOF table
## -------------------------------------------------------------------
full_gof_table <- rbind(gof_deviance_table, cpg_result)

# Step 6: Display the table
print(full_gof_table)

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














