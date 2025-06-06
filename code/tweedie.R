library(tidyverse)
library(tweedie)
library(statmod)
library(ggplot2)
library(cplm)
library(readr)
library(performance)  # for model diagnostics
library(mgcv)         # used by tweedie for fitting
library(cplm)

# Read the aggregated dataset
data <- read_csv("Documents/project/data/aggregated_telematics_24vars.csv")
glimpse(data)
summary(data)
#View(data)

# Check missing values
colSums(is.na(data))

# For Gamma and Inverse Gaussian, filter to positive claims only
positive_data <- data %>% filter(AMT_Claim > 0 | NB_Claim > 0)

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

# Histogram: Number of Claims (NB_Claim)
ggplot(data, aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
  labs(title = "Histogram of Number of Claims", x = "Number of Claims", y = "Count")

# Histogram: Amount of Claims (AMT_Claim)
ggplot(positive_data, aes(x = AMT_Claim)) +
  geom_histogram(bins = 20, fill = "tomato", color = "black") +
  scale_x_log10(labels = scales::comma) +
  labs(title = "Histogram of Non-Zero Claim Amounts (Log Scale)", x = "Claim Amount (log scale)", y = "Count")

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

# Define the formula (do NOT include NB_Claim as a predictor)
formula_claim <- AMT_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
  Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
  Territory + Annualized.pct.time.road + Total.miles.driven 
formula_freq <- NB_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
  Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
  Territory + Annualized.pct.time.road + Total.miles.driven 
# Fit models on full data (including zeros)
# Fit an initial Tweedie Poisson model with all variables
poisson_model <- glm(formula_freq, data = positive_claims, family = poisson(link = "log"))
# Fit a Tweedie Compound Poisson model with all variables
# tweedie_model <- cpglm(formula_freq, data = positive_claims)
# Fit the Tweedie Normal Model (p = 0)
normal_model  <- glm(formula_claim, data = positive_claims, family = gaussian(link = "identity"))
# Fit a Tweedie Poisson model (p = 1)
# poisson_model <- glm(formula_claim, data = data, family = poisson(link = "log"))
# Fit a Tweedie Compound Poisson model with all variables
tweedie_model <- cpglm(formula_claim, data = positive_claims)
# Fit the Tweedie Gamma Model (p = 2)
gamma_model <- glm(formula_claim, data = positive_claims, family = Gamma(link = "log"))
# Fit the Tweedie Inverse Gaussian Model (p = 3)
invgauss_model <- glm(formula_claim, data = positive_claims, family = inverse.gaussian(link = "log"))


# Model comparison (AIC/BIC)
model_comparison <- tibble(
  Model = c("Normal", "Poisson", "Tweedie", "Gamma", "Inverse Gaussian"),
  AIC   = c(AIC(normal_model), AIC(poisson_model), AIC(tweedie_model), AIC(gamma_model), AIC(invgauss_model)),
  BIC   = c(BIC(normal_model), BIC(poisson_model), BIC(tweedie_model), BIC(gamma_model), BIC(invgauss_model))
)

model_comparison 


tweedie_model <- stepAIC(tweedie_model, direction = "both")

# Calculate the chi−square statistic
observed_values <- 
expected_values <- predict(model, type= "response")
chi_sq_test <- chisq.test(as.table(rbind(observed_values, expected_values)))
print(chi_sq_test)

# Wald test for overall model significance
wald.test(Sigma = vcov(model), b = coef(model), Terms = 1)
wald.test(Sigma = vcov(model), b = coef(model), Terms = 2)
wald.test(Sigma = vcov(model), b = coef(model), Terms = 3)
wald.test(Sigma = vcov(model), b = coef(model), Terms = 4)
wald.test(Sigma = vcov(model), b = coef(model), Terms = 5)
wald.test(Sigma = vcov(model), b = coef(model), Terms = 6)
wald.test(Sigma = vcov(model), b = coef(model), Terms = 7)

#Prediction of Premiums using the Fitted GLM
predict_freq <- predict.glm(model_freq, data_test, se.fit = FALSE,
                       scale = NULL, df = Inf, interval = "prediction",
                       level = 0.95, type = "response")
predict_claim <- predict.glm(model_claim, data_test, se.fit = FALSE,
                       scale = NULL, df = Inf, interval = "prediction",
                       level = 0.95, type = "response")
actualvspredicted_freq = data.frame(pred = predict_freq,
                                     actual = data_test$NB_Claim)
actualvspredicted_claim = data.frame(pred = predict_claim,
                                  actual = data_test$AMT_Claim)

# Calculate the Mean Squared Error (MSE)
mse <- mean((model$residuals)^2)
mse
# Calculate the Mean Absolute Error (MAE)
mae <- mean(abs(model$residuals))
mae

##trials 1
# Tweedie using glm with specified p
tweedie_glm <- glm(formula_claim, data = data,
                   family = tweedie(var.power = 1.5, link.power = 0))  # log-link

model_comparison <- tibble(
  Model = c("Normal", "Poisson", "Tweedie", "Gamma", "Inverse Gaussian"),
  AIC   = c(AIC(normal_model), AIC(poisson_model), AIC(tweedie_glm), AIC(gamma_model), AIC(invgauss_model)),
  BIC   = c(BIC(normal_model), BIC(poisson_model), BIC(tweedie_glm), BIC(gamma_model), BIC(invgauss_model))
)

model_comparison 
library(cplm)
tweedie_model <- cpglm(formula_claim, data = data)
AIC(tweedie_model)
#trials 2
# Use same dataset
positive_data <- data %>% filter(AMT_Claim > 0, Car.age >= 0)

# Define formula
formula_claim <- AMT_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
  Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
  Territory + Annualized.pct.time.road + Total.miles.driven

# Fit models
normal_model  <- glm(formula_claim, data = positive_data, family = gaussian())
gamma_model   <- glm(formula_claim, data = positive_data, family = Gamma(link = "log"))
invgauss_model <- glm(formula_claim, data = positive_data, family = inverse.gaussian(link = "log"))

# Fit Tweedie using cpglm (robust)
library(cplm)
tweedie_model <- cpglm(formula_claim, data = positive_data)

# Compare (only interpret Tweedie AIC loosely)
model_comparison <- tibble(
  Model = c("Normal", "Gamma", "Inverse Gaussian", "Tweedie"),
  AIC   = c(AIC(normal_model), AIC(gamma_model), AIC(invgauss_model), AIC(tweedie_model))
)

model_comparison


