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

#Read the aggregated data set####
data <- read_csv("Documents/project/data/aggregated_telematics_24vars.csv")
glimpse(data)
summary(data)
#View(data)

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
str(data)

#Data visualization####
# Histogram: Number of Claims (NB_Claim)
ggplot(data, aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
  labs(title = "Histogram of Number of Claims", x = "Number of Claims", y = "Count")

# Histogram: Amount of Claims (AMT_Claim)
ggplot(data %>% filter(AMT_Claim > 0), aes(x = AMT_Claim)) +
  geom_histogram(bins = 20, fill = "tomato", color = "black") +
  scale_x_log10(labels = scales::comma) +
  labs(title = "Histogram of Non-Zero Claim Amounts (Log Scale)", x = "Claim Amount (log scale)", y = "Count")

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

#Parameter Estimates####
# Calculate parameter estimates
lambda_mle_poisson <- mean(positive_claims$NB_Claim)

mean_claims <- mean(positive_claims$AMT_Claim)
var_claims <- var(positive_claims$AMT_Claim)

lambda_mle_compound <- mean_claims^2 / (var_claims - mean_claims)

shape_mle_gamma <- mean_claims^2 / var_claims
rate_mle_gamma <- mean_claims / var_claims

mu_mle_inv_gaussian <- mean_claims
lambda_mle_inv_gaussian <- mean_claims^3 / var_claims

mu_mle_normal <- mean_claims
sigma_mle_normal <- sd(positive_claims$AMT_Claim)^2

# Create summary table
param_table <- data.frame(
  Distribution = c(
    "Poisson", 
    "Compound Poisson-Gamma", "",
    "Gamma", "",
    "Normal", "",
    "Inverse Gaussian", ""
  ),
  Parameter = c(
    "λ", 
    "λ", "Mean",
    "Shape (α)", "Rate (β)",
    "µ", "σ²",
    "µ", "λ"
  ),
  Estimate = c(
    lambda_mle_poisson,
    lambda_mle_compound, mean_claims,
    shape_mle_gamma, rate_mle_gamma,
    mu_mle_normal, sigma_mle_normal,
    mu_mle_inv_gaussian, lambda_mle_inv_gaussian
  )
)

# View table
print(param_table)

#Data Split####
data_split <- initial_split(positive_claims, strata = "AMT_Claim", prop = 0.8)
data_train <- training(data_split)
data_test <- testing(data_split)

# Define the formula (do NOT include NB_Claim as a predictor)
formula_claim <- Total_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
  Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
  Territory + Annualized.pct.time.road + Total.miles.driven + Avg.pct.drive.week + Avg.pct.drive.4hrs + Avg.pct.drive.wkday + 
  Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi + Avg.sudden.brakes.per.1000mi +
  Avg.turns.per.1000mi.int.8.12
#formula_freq <- NB_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
 # Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
#Territory + Annualized.pct.time.road + Total.miles.driven + Avg.pct.drive.week + Avg.pct.drive.4hrs + Avg.pct.drive.wkday + 
 # Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi + Avg.sudden.brakes.per.1000mi +
  #Avg.turns.per.1000mi.int.8.12
#Model fitting---- 
# Fit models
models <- list(
  #Poisson = glm(formula_freq, data = data, family = poisson(link = "log")),
  Normal = glm(formula_claim, data = data_train, family = gaussian(link = "identity")),
  `Compound Poisson Gamma` = glm(formula_claim, data = data_train, family = tweedie(var.power = 1.5, link.power = 0)),
  Gamma = glm(formula_claim, data = data_train, family = Gamma(link = "log")),
  `Inverse Gaussian` = glm(formula_claim, data = data_train, family = gaussian(link = "log"))
)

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
print(result_df)

model <- models$`Compound Poisson Gamma`

#Wald test
# Extract variable names from the model
term_labels <- names(coef(model))

# Initialize a list to store test results
wald_results <- lapply(1:length(term_labels), function(term) {
  test <- wald.test(Sigma = vcov(model), b = coef(model), Terms = term)
  data.frame(
    Term = term_labels[term],
    Chi_Square = round(test$result$chi2[1], 3),
    df = test$result$chi2[2],
    p_value = round(test$result$chi2[3], 4)
  )
})

# Combine into a single data frame
wald_summary <- do.call(rbind, wald_results)

# Display the summary
print(wald_summary)

#Model Selection####
# Define the formula (do NOT include NB_Claim as a predictor)
formula_claim <- Total_Claim ~ Car.age + Credit.score + Years.noclaims + Annualized.pct.time.road + 
  Total.miles.driven + Avg.pct.drive.4hrs + Mean.days.used.week + Avg.sudden.brakes.per.1000mi
#formula_freq <- NB_Claim ~ Insured.age + Car.age + Credit.score + Region + Annual.miles.drive + Years.noclaims +
 # Territory + Annualized.pct.time.road + Total.miles.driven + 
#  Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi + Avg.sudden.brakes.per.1000mi +
#  Avg.turns.per.1000mi.int.8.12
# Fit models
models <- list(
  #Poisson = glm(formula_freq, data = data_train, family = poisson(link = "log")),
  Normal = glm(formula_claim, data = data_train, family = gaussian(link = "identity")),
  `Compound Poisson Gamma` = cpglm(formula_claim, data = data_train),
  Gamma = glm(formula_claim, data = data_train, family = Gamma(link = "log")),
  `Inverse Gaussian` = glm(formula_claim, data = data_train, family = gaussian(link = "log"))
)
# Calculate AIC and BIC for each model
aic_bic_results <- lapply(names(models), function(name) {
  model <- models[[name]]
  data.frame(
    Model = name,
    AIC = AIC(model),
    BIC = BIC(model)
  )
})

# Combine results into a single data frame
aic_bic_table <- do.call(rbind, aic_bic_results)

# View the table
print(aic_bic_table)

summary(models$Gamma)
#Choosing model
model_claim <- models$`Compound Poisson Gamma`
#model_freq <- models$Poisson

#Prediction####
#Prediction of Premiums using the Fitted GLM
#predict_freq <- predict.glm(model_freq, data_test, se.fit = FALSE,
#                            scale = NULL, df = Inf, interval = "prediction",
 #                           level = 0.95, type = "response")
predict_claim <- predict.glm(model_claim, data_test, se.fit = FALSE,
                             scale = NULL, df = Inf, interval = "prediction",
                             level = 0.95, type = "response")
#predict_freq_claim <-data.frame(predfreq = round(predict_freq),
#                                predclaim = predict_claim,
#                                actualfreq = data_test$NB_Claim,
#                                actualclaim = data_test$AMT_Claim)
#Accuracy####
# Calculate the Mean Squared Error (MSE) 
mse <- mean((model$residuals)^2)
mse

# Calculate the Mean Absolute Error (MAE)
mae <- mean(abs(model$residuals))
mae

