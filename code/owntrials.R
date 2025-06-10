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
# Create both plots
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

# Sample size
n <- length(positive_claims$AMT_Claim)

# Sample moments
mean_claims <- mean(positive_claims$AMT_Claim)
var_claims <- var(positive_claims$AMT_Claim)
sd_claims <- sqrt(var_claims)

# -----------------------
# MLEs for each distribution
# -----------------------

# Compound Poisson-Gamma
lambda_mle_compound <- mean_claims^2 / (var_claims - mean_claims)
mean_mle_compound <- mean_claims

# Gamma
shape_mle_gamma <- mean_claims^2 / var_claims
rate_mle_gamma <- mean_claims / var_claims

# Normal
mu_mle_normal <- mean_claims
sigma2_mle_normal <- var_claims

# Inverse Gaussian
mu_mle_ig <- mean_claims
lambda_mle_ig <- mean_claims^3 / var_claims

# ----------------------------
# Estimate Standard Errors (SE) using asymptotic approximations
# ----------------------------

# SE of mean: sd / sqrt(n)
se_mean <- sd_claims / sqrt(n)

# Delta method approximations for SEs
se_lambda_cp <- abs((2 * mean_claims * (var_claims - mean_claims) - mean_claims^2) / (var_claims - mean_claims)^2) * se_mean
se_shape_gamma <- abs(2 * mean_claims / var_claims) * se_mean
se_rate_gamma <- abs(1 / var_claims) * se_mean
se_mu_ig <- se_mean
se_lambda_ig <- abs(3 * mean_claims^2 / var_claims) * se_mean
se_sigma2_normal <- var_claims * sqrt(2 / (n - 1))

# Compute z and p-values
compute_pval <- function(est, se) {
  z <- est / se
  p <- 2 * (1 - pnorm(abs(z)))
  return(round(p, 4))
}

# Create final table
param_table2 <- data.frame(
  Distribution = c(
    rep("Compound Poisson-Gamma", 2),
    rep("Gamma", 2),
    rep("Normal", 2),
    rep("Inverse Gaussian", 2)
  ),
  Parameter = c("λ", "Mean", "Shape (α)", "Rate (β)", "µ", "σ²", "µ", "λ"),
  Estimate = c(
    lambda_mle_compound, mean_claims,
    shape_mle_gamma, rate_mle_gamma,
    mu_mle_normal, sigma2_mle_normal,
    mu_mle_ig, lambda_mle_ig
  ),
  Std_Error = c(
    se_lambda_cp, se_mean,
    se_shape_gamma, se_rate_gamma,
    se_mean, se_sigma2_normal,
    se_mu_ig, se_lambda_ig
  )
)

param_table2$P_value <- mapply(compute_pval, param_table2$Estimate, param_table2$Std_Error)

# Round for display
param_table2$Estimate <- round(param_table2$Estimate, 4)
param_table2$Std_Error <- round(param_table2$Std_Error, 4)

# Show table
print(param_table2)

#Data Split####
data_split <- initial_split(positive_claims, strata = "Total_Claim", prop = 0.8)
data_train <- training(data_split)
data_test <- testing(data_split)

# Define the formula (do NOT include NB_Claim as a predictor)
formula_claim <- Total_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
  Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
  Territory + Annualized.pct.time.road + Total.miles.driven + Avg.pct.drive.week + Avg.pct.drive.4hrs + Avg.pct.drive.wkday + 
  Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi + Avg.sudden.brakes.per.1000mi +
  Avg.turns.per.1000mi.int.8.12 

#Model fitting---- 
# Fit models
models <- list(
  Normal = glm(formula_claim, data = data_train, family = gaussian(link = "identity"), offset=log(Duration)),
  `Compound Poisson Gamma` = cpglm(formula_claim, data = data_train, family = tweedie(var.power = 1.5, link.power = 0), offset=log(Duration)),
  Gamma = glm(formula_claim, data = data_train, family = Gamma(link = "log"), offset=log(Duration)),
  `Inverse Gaussian` = glm(formula_claim, data = data_train, family = gaussian(link = "log"), offset=log(Duration))
)

#### Parameter estimation

###end of paarameter estimation
#Adequacy of the models----
# Compute chi-square test statistics and p-values
chisq_results <- lapply(names(models), function(name) {
  model <- models[[name]]
  null_dev <- model$null.deviance
  resid_dev <- model$deviance
  df <- model$df.null - model$df.residual
  chisq <- null_dev - resid_dev
  p_val <- pchisq(chisq, df = df, lower.tail = FALSE)
  data.frame(Model = name, Chi_Square = chisq, df = df, p_value = p_val)
})

# Combine and print as data frame
result_df <- do.call(rbind, chisq_results)
# Select and rename only the relevant columns
chisq_table <- result_df[, c("Model", "Chi_Square", "p_value")]
colnames(chisq_table) <- c("Distribution", "Statistic", "P_value")


# Load xtable and print LaTeX code
library(xtable)
print(xtable(chisq_table, caption = "Chi-square Goodness-of-Fit Test Results", label = "tab:chi_square_test"), 
      include.rownames = FALSE, 
      caption.placement = "top")


# Assuming `models` is a named list of your four fitted models
wald_results_list <- lapply(model_names, function(name) {
  model <- models[[name]]
  term_ids <- 2:length(coef(model))  # Exclude intercept
  test <- wald.test(Sigma = vcov(model), b = coef(model), Terms = term_ids)
  
  data.frame(
    Model = name,
    Test_Statistic = round(test$result$chi2["chi2"], 3),
    p_value = sprintf("%.4f", test$result$chi2["P"])
  )
})
wald_summary_df <- do.call(rbind, wald_results_list)
rownames(wald_summary_df) <- NULL
print(wald_summary_df)




#Model Selection####
# Define the formula (do NOT include NB_Claim as a predictor)
formula_claim <- Total_Claim ~ Car.age + Credit.score + Years.noclaims + Annualized.pct.time.road + 
  Total.miles.driven + Avg.pct.drive.4hrs + Mean.days.used.week + Avg.sudden.brakes.per.1000mi

models <- list(
  Normal = glm(formula_claim, data = data_train, family = gaussian(link = "identity"), offset=log(Duration)),
  `Compound Poisson Gamma` = cpglm(formula_claim, data = data_train, offset=log(Duration)),
  Gamma = glm(formula_claim, data = data_train, family = Gamma(link = "log"), offset=log(Duration)),
  `Inverse Gaussian` = glm(formula_claim, data = data_train, family = gaussian(link = "log"), offset=log(Duration))
)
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

summary(models$`Compound Poisson Gamma`)
#Choosing model
model_claim <- models$`Compound Poisson Gamma`

predict_claim <- predict(model_claim, newdata = data_test, type = "response")


#Accuracy####
# Calculate the Mean Squared Error (MSE) 
mse <- mean((model$residuals)^2)
mse

# Calculate the Mean Absolute Error (MAE)
mae <- mean(abs(model$residuals))
mae


ggplot(data %>% filter(Total_Claim > 0), aes(x = log(Total_Claim))) +
  geom_histogram(bins = 50, fill = "darkorange", color = "black") +
  labs(title = "Histogram of Non-Zero Total Claims (Log Scale)", 
       x = "Log(Total Claim)", y = "Count")


ggplot(data, aes(x = Total_Claim)) +
  geom_histogram(bins = 90, fill = "seagreen", color = "black") +
  labs(title = "Histogram of Total Claim Amounts (Including Zeros)",
       x = "Total Claim", y = "Count")


ggplot(data %>% filter(Total_Claim > 0), aes(x = log(Total_Claim))) +
  geom_histogram(bins = 50, fill = "purple", color = "black") +
  labs(title = "Histogram of Non-Zero Total Claim Amounts (Log Scale)",
       x = "log(Total Claim)", y = "Count")













