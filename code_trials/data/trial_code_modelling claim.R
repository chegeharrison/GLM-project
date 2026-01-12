# Load required libraries
library(tweedie)
library(statmod)
library(ggplot2)
library(MASS)
library(mgcv)  # for GAMs, if needed
library(dplyr)
library(caret)


# Read the aggregated dataset
data <- read_csv("Documents/project/data/aggregated_telematics_24vars.csv")

str(data)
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



