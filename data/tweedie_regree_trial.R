# Loading libraries
library(tidyverse)
library(MASS)
library(tweedie)
library(statmod)
library(car)
library(DT)
library(e1071)
claims_data <- read.csv("/home/harrry/Documents/project/data/aggregated_telematics_24vars.csv")
summary(claims_data)
tr(claims_data)
# Plotting a histogram of claim frequency
ggplot(claims_data, aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black") +
  ggtitle("Claim Frequency Histogram") +
  xlab("Claim Frequency") +
  ylab("Count")
# Plotting a histogram of claim severity
ggplot(claims_data, aes(x = AMT_Claim)) +
  geom_histogram(fill = "steelblue", color = "black") +
  ggtitle("Claim severity Histogram") +
  xlab("Claim severity") +
  ylab("count")
# summary table frequeny
one <- claims_data %>% group_by(NB_Claim %in%c(1:5)) %>%
  summarize(total = n())
two <- claims_data %>% group_by(NB_Claim == 0) %>%
  summarize(total = n())
three <- claims_data %>% group_by(NB_Claim %in%c(5:10)) %>%
  summarize(total = n())
four <- claims_data %>% group_by(NB_Claim %in% c(10:15)) %>%
  summarize(total = n())
five <- claims_data %>% group_by(NB_Claim %in% c(15:20)) %>%
  summarize(total = n())
six <- claims_data %>% group_by(NB_Claim %in% c(20:25)) %>%
  summarize(total = n())
seven <- claims_data %>% group_by(NB_Claim %in% c(25:30))%>%
  summarize(total = n())
table <- data.frame(one, two, three, four, five, six, seven)
table
# Calculate skewness
skewness_value <- skewness(claims_data$AMT_Claim, na.rm = TRUE)
skewness_frequency <- skewness(claims_data$AMT_Claim, na.rm = TRUE)
# Calculate kurtosis
kurtosis_value <- kurtosis(claims_data$AMT_Claim, na.rm = TRUE)
kurtosis_frequency <- kurtosis(claims_data$AMT_Claim, na.rm = TRUE)
# Print the results
print(paste("Skewness:", skewness_value))
print(paste("Kurtosis:", kurtosis_value))
# Parameter Estimates
# MLE for Poisson distribution
lambda_mle_poisson <- mean(claims_data$NB_Claim)
lambda_mle_poisson
# Mean of claims
mean_claims <- mean(claims_data$AMT_Claim)
# Variance of claims
var_claims <- var(claims_data$AMT_Claim)
# MLE for Compound Poisson (assuming Gamma for severity)
# Assuming a simple case where we know the distribution of claim sizes
lambda_mle_compound <- mean_claims^2 / (var_claims - mean_claims)

lambda_mle_compound
# Using the method of moments to estimate parameters
shape_mle_gamma <- (mean(claims_data$AMT_Claim)^2) /
  var(claims_data$AMT_Claim)
rate_mle_gamma <- mean(claims_data$AMT_Claim) /
  var(claims_data$AMT_Claim)
# MLEs for Inverse Gaussian parameters
mu_mle_inv_gaussian <- mean(claims_data$AMT_Claim)
lambda_mle_inv_gaussian <- (mean(claims_data$AMT_Claim)^3) /
  var(claims_data$AMT_Claim)
# MLE for Normal distribution
mu_mle_normal <- mean(claims_data$AMT_Claim)
sigma_mle_normal <- sd(claims_data$AMT_Claim)^2
# Fit an initial Tweedie Poisson model with all variables
initial_model <- glm(NB_Claim ~ . - AMT_Claim, 
                     data = claims_data, 
                     family = poisson(link = "log"))

# Stepwise model selection

# Perform stepwise model selection (backward/forward selection) to
best_poisson_model <- stepAIC(initial_model, direction = "both")
# View the summary of the selected model
summary(best_poisson_model)
# Step 1: Fit the Compound Poisson Tweedie Model (p > 1, p < 2)
compound_poisson_model <- glm(claim_frequency ~ age + sex + weight + bmi
                              + hereditary_diseases + no_of_dependents + smoker + city + bloodpressure
                              + diabetes + regular_ex + job_title, data = claims_data,
                              family = tweedie(var.power = 1.5, link.power = 0))
# Step 2: Predict claim frequency
predicted_frequency <- predict(compound_poisson_model, type = "response")
# Step 3: Calculate Deviance and Mean Absolute Error (MAE)
deviance_compound_poisson <- deviance(compound_poisson_model)
# Mean Absolute Error (MAE)
mae <- mean(abs(predicted_frequency - claims_data$claim_frequency))
# The poisson model
poisson_model <- glm(formula = claim_frequency ~ age + weight
                     + hereditary_diseases + smoker + city + diabetes + job_title,
                     family = poisson(link = "log"), data = claims_data)
predicted_poisson_frequency <- predict(poisson_model, type = "response")
test <- sum(observed_frequency ^ 2) + sum(predicted_poisson_frequency ^ 2)
- 2*sum(observed_frequency * predicted_claim_freq)
chisq_poisson_statistic <- test / sum(predicted_poisson_frequency)
# degress of freedom
df <- 8
p_value_poisson <- 1 - pchisq(chisq_poisson_statistic, df =
                                degrees_of_freedom)
cat("poisson P-Value:", p_value_poisson, "\n")
# Fit the full model using all predictors for claim severity
full_model <- glm(claim_severity ~ age + sex + weight + bmi
                  + hereditary_diseases + no_of_dependents + smoker + city bloodpressure
                  + diabetes + regular_ex + job_title,
                  data = claims_data,
                  family = gaussian(link = "identity"))
# Step 1: Stepwise selection based on AIC
stepwise_model <- stepAIC(full_model, direction = "both")
# Print the selected model
summary(stepwise_model)
# Fit the Tweedie Normal Model (p = 0)
normal_tweedie_model <- glm(claim_severity ~ age + weight + bmi
                            + hereditary_diseases + no_of_dependents + smoker,
                            data = claims_data, family = tweedie(var.power = 0, link.power = 0))
summary(normal_tweedie_model)
# Fit the Tweedie Gamma Model (p = 2)
gamma_tweedie_model <- glm(claim_severity ~ age + weight + bmi
                           + hereditary_diseases + no_of_dependents + smoker,
                           data = claims_data, family = tweedie(var.power = 2, link.power = 1))
summary(gamma_tweedie_model)
# Fit the Tweedie Inverse Gaussian Model (p = 3)
inverse_gaussian_tweedie_model <- glm(claim_severity ~ age + weight + bmi
                                      + hereditary_diseases + no_of_dependents + smoker,
                                      data = claims_data, family = gaussian(link = "identity"))
summary(inverse_gaussian_tweedie_model)
# checking the adequacy of the gamma model
predicted_gamma_severity <- pmin(pmax(expected_values, lower_bound),
                                 upper_bound)
observed_severity <- claims_data$claim_severity
test <- sum(observed_severity ^ 2) + sum(predicted_gamma_severity ^ 2)
- 2 * sum(observed_severity * predicted_gamma_severity)
chisq_gamma_statistic <- test / sum(predicted_gamma_severity) - mul
# degress of freedom
df <- 8
p_value_poisson <- 1 - pchisq(chisq_gamma_statistic, df = degrees_of_freedom)
#checking adequacy of the normal
#Extract the fitted (expected) values from the model
predicted_normal_severity <- predict(normal_tweedie_model, type = "response")
test <- sum(observed_severity ^ 2) + sum(predicted_normal_severity ^ 2)
- 2 * sum(observed_severity * predicted_normal_severity)
chisq_normal_statistic <- test / sum(predicted_gamma_severity)
# Calculate the p-value using the Chi-Square distribution
p_value_normal <- 1 - pchisq(chisq_normal_statistic, df = 8)
# Inverse gaussian model adequacy
predicted_inv_gaussian_severity <- predict(inverse_gaussian_tweedie_model,
                                           type = "response")
test <- sum(observed_severity ^ 2) + sum(predicted_inv_gaussian_severity ^ 2)Appendix. R Program Codes
- 2 * sum(observed_severity * predicted_inv_gaussian_severity)
chisq_inverse_gaussian_statistic <- test /
  sum(predicted_inv_gaussian_severity)
p_value_inverse_gaussian <- 1 - pchisq(chisq_inverse_gaussian_statistic,
                                       df = 8)
# Predict the claim severity using the fitted Tweedie Gamma model
predicted_severity <- predicted_gamma_severity
# Calculate Mean Absolute Error (MAE)
mae <- mean(abs(observed_severity - predicted_severity))
print(paste("Mean Absolute Error (MAE):", mae))
# Extract residual deviance from the model
residual_deviance <- gamma_tweedie_model$deviance
print(paste("Residual Deviance:", residual_deviance))

~/Documents/project/tweedie_regree_trial.R