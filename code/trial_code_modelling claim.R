# Load required libraries
library(tweedie)
library(statmod)
library(ggplot2)
library(MASS)
library(mgcv)  # for GAMs, if needed
library(dplyr)
library(caret)
library(readr)
library(skimr)


# Read the aggregated dataset
data <- read_csv("Documents/project/data/aggregated_telematics_24vars.csv")

str(data)
skim(data)
summary(data$NB_Claim)
summary(data$AMT_Claim)

# Proportion of zeros
mean(data$NB_Claim == 0)
mean(data$AMT_Claim == 0)

# Check distribution
hist(data$NB_Claim, main = "Claim Frequency", xlab = "Number of Claims")
hist(data$AMT_Claim[data$AMT_Claim > 0], main = "Claim Severity", xlab = "Amount of Claims")

# Fit Tweedie GLM for frequency
freq_model <- glm(NB_Claim ~ . - AMT_Claim,
                  data = data,
                  family = tweedie(var.power = 1.2, link.power = 0))

summary(freq_model)

# Filter to only rows with positive claims
severity_data <- filter(data, NB_Claim > 0)

# Fit Tweedie GLM for severity
severity_model <- glm(AMT_Claim ~ . - NB_Claim,
                      data = severity_data,
                      family = tweedie(var.power = 1.5, link.power = 0))

summary(severity_model)

# Filter to only rows with positive claims
severity_data <- filter(data, NB_Claim > 0)

# Fit Tweedie GLM for severity
severity_model <- glm(AMT_Claim ~ . - NB_Claim,
                      data = severity_data,
                      family = tweedie(var.power = 1.5, link.power = 0))

summary(severity_model)

# Pure Premium = expected claim amount = frequency × severity
# We can fit Tweedie on original data directly
premium_model <- glm(AMT_Claim ~ .,
                     data = data,
                     family = tweedie(var.power = 1.7, link.power = 0))  # adjust var.power after testing

summary(premium_model)

# Plot residuals for one model
par(mfrow = c(2, 2))
plot(premium_model)

profile <- tweedie.profile(AMT_Claim ~ ., data = data, do.plot = TRUE)

# Parameter Estimates
# MLE for Poisson distribution
lambda_mle_poisson <- mean(data$NB_Claim)
lambda_mle_poisson
# Mean of claims
mean_claims <- mean(data$AMT_Claim)
# Variance of claims
var_claims <- var(data$AMT_Claim)
# MLE for Compound Poisson (assuming Gamma for severity)
# Assuming a simple case where we know the distribution of claim sizes
lambda_mle_compound <- (mean_claims^2 / (var_claims - mean_claims))
lambda_mle_compound
# Using the method of moments to estimate parameters
shape_mle_gamma <- ((mean(data$AMT_Claim)^2)/var(data$AMT_Claim))
rate_mle_gamma <- (mean(data$AMT_Claim)/var(data$AMT_Claim))
# MLEs for Inverse Gaussian parameters
mu_mle_inv_gaussian <- mean(data$AMT_Claim)
lambda_mle_inv_gaussian <- ((mean(data$AMT_Claim)^3)/var(data$AMT_Claim))
# MLE for Normal distribution
mu_mle_normal <- mean(data$AMT_Claim)
sigma_mle_normal <- sd(data$AMT_Claim)^2

skim(data)


