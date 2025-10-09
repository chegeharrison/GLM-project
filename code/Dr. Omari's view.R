# Load essential libraries
library(tidyverse)   # data manipulation and visualization
library(cplm)        # Compound Poisson Gamma GLM
library(rsample)     # train-test split
library(xtable)      # for LaTeX export
library(broom)       # for model tidying
library(purrr)       # for mapping
library(aod)         # for Wald test
library(numDeriv)    # for derivatives in Wald test
library(gridExtra)
library(tweedie)
library(MASS)
library(gamlss)

#Read the aggregated data set####
data <- read_csv("/home/harrry/Documents/project/data/telematics_data.csv")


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
p1 <- ggplot(data %>% filter(NB_Claim > 0), aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
  labs(title = "Histogram of Number of Claims", 
       x = "Number of Claims", y = "Count") +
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



# Create claim Amount groups
# Filter to positive claims only
positive_claims <- data %>% filter(AMT_Claim > 0)


# Create a new variable for claim severity per policyholder
positive_claims <- positive_claims %>%
  mutate(Claim_Severity = AMT_Claim)


# Filter for positive total claims only (if needed)
positive_total_claims <- data %>% filter(Total_Claim > 0)
#Data Split####
data_split <- initial_split(positive_claims, strata = "Total_Claim", prop = 0.8)
data_train <- training(data_split)
data_test <- testing(data_split)

# === Step 1: Define predictor set ===
predictors <- paste(
  "Insured.age", "Insured.sex", "Car.age", "Marital",
  "Car.use", "Credit.score", "Region", "Annual.miles.drive", "Years.noclaims",
  "Territory", "Annualized.pct.time.road", "Total.miles.driven",
  "Avg.pct.drive.week", "Avg.pct.drive.4hrs", "Avg.pct.drive.wkday",
  "Avg.pct.drive.rush", "Mean.days.used.week", "Avg.sudden.accel.per.1000mi",
  "Avg.sudden.brakes.per.1000mi", "Avg.turns.per.1000mi.int.8.12",
  sep = " + "
)

# Build formula objects
form_gamma   <- as.formula(paste("Total_Claim ~", predictors))  # aggregate Gamma
form_freq    <- as.formula(paste("NB_Claim ~", predictors))     # frequency part
form_sevfull <- as.formula(paste("AMT_Claim ~", predictors))    # full severity
form_sevsm   <- as.formula("AMT_Claim ~ Insured.age + Car.age + Car.use + Credit.score")  # reduced severity


# === Step 2: Fit Aggregate Models ===

# 1. Compound Poisson Gamma (direct aggregate model)
cp_gamma <- cpglm(
  form_gamma,
  data = data_train,
  offset = log(Duration),
  link = "log"
)

# 2. Compound Poisson Lognormal (freq × severity)
cp_freq <- glm(form_freq, data = data_train,
              family = poisson(link = "log"),
              offset = log(Duration))

cp_sev_lognorm <- gamlss(form_sevfull,
                        data = subset(data_train, AMT_Claim > 0),
                        family = LOGNO)

# expected loglikelihood approx: logLik(freq) + logLik(severity)
loglik_lognorm <- as.numeric(logLik(cp_freq)) + as.numeric(logLik(cp_sev_lognorm))
k_lognorm <- attr(logLik(cp_freq), "df") + attr(logLik(cp_sev_lognorm), "df")
n_lognorm <- nobs(cp_freq)  # sample size from frequency
AIC_lognorm <- -2*loglik_lognorm + 2*k_lognorm
BIC_lognorm <- -2*loglik_lognorm + log(n_lognorm)*k_lognorm

# 3. Compound Poisson Inverse Gaussian (freq × severity)
cp_sev_ig <- gamlss(form_sevsm,
                   data = subset(data_train, AMT_Claim > 0),
                   family = IG)

loglik_ig <- as.numeric(logLik(cp_freq)) + as.numeric(logLik(cp_sev_ig))
k_ig <- attr(logLik(cp_freq), "df") + attr(logLik(cp_sev_ig), "df")
n_ig <- nobs(cp_freq)
AIC_ig <- -2*loglik_ig + 2*k_ig
BIC_ig <- -2*loglik_ig + log(n_ig)*k_ig

# 4. Compound Poisson Exponential (Gamma with shape=1)
cp_sev_exp <- glm(form_sevsm,
                 data = subset(data_train, AMT_Claim > 0),
                 family = Gamma(link = "log"))

loglik_exp <- as.numeric(logLik(cp_freq)) + as.numeric(logLik(cp_sev_exp))
k_exp <- attr(logLik(cp_freq), "df") + attr(logLik(cp_sev_exp), "df")
n_exp <- nobs(cp_freq)
AIC_exp <- -2*loglik_exp + 2*k_exp
BIC_exp <- -2*loglik_exp + log(n_exp)*k_exp

# === Step 3: Collect results in a comparison table ===
results <- data.frame(
  Model = c("Compound Poisson Gamma", "Compound Poisson Lognormal",
            "Compound Poisson IG", "Compound Poisson Exponential"),
  AIC = c(AIC(cp_gamma), AIC_lognorm, AIC_ig, AIC_exp),
  BIC = c(BIC(cp_gamma), BIC_lognorm, BIC_ig, BIC_exp)
)

print(results)
xtable(print(results))

####Parameter estimation of Compound Poisson Gamma Distribution##
# Extract summary
smry <- summary(cp_gamma)

# Build coefficient table
coef_table <- as.data.frame(smry$coefficients)
# Print with xtable
xtable(coef_table, 
       digits = c(0, 4, 4, 3, 4),  # specify decimals for each column
       caption = "Parameter Estimation of Compound Poisson Gamma Distribution",
       label = "tab:cpgamma")

##Reduce Compound Poisson Gamma Model
form_reduced <- Total_Claim ~ Car.age + Car.use + Credit.score +
  Years.noclaims + Annualized.pct.time.road + Total.miles.driven +
  Avg.pct.drive.4hrs + Avg.sudden.accel.per.1000mi + 
  Avg.sudden.brakes.per.1000mi
cp_gamma_reduced <- cpglm(
  form_reduced,
  data = data_train,
  offset = log(Duration),
  link = "log"
)

reduced_smry <- summary(cp_gamma_reduced)

# Build coefficient table
coef_table <- as.data.frame(reduced_smry$coefficients)
# Print with xtable
xtable(coef_table, 
       digits = c(0, 4, 4, 3, 4),  # specify decimals for each column
       caption = "Parameter Estimation of Reduced Compound Poisson Gamma Distribution",
       label = "tab:reduced_cpgamma")


####adequacy of the models
# === Deviance Test for cpglm ===

# Fit null (intercept-only) model
cp_gamma_null <- cpglm(
  Total_Claim ~ 1,
  data = data_train,
  offset = log(Duration),
  link = "log"
)

# Log-likelihoods
ll_full <- logLik(cp_gamma)        # fitted model
ll_null <- logLik(cp_gamma_null)   # null model

# Deviance statistic = 2*(LL_full - LL_null)
dev_stat <- 2 * (ll_full - ll_null)

# Degrees of freedom = difference in # of parameters
df_diff <- attr(ll_full, "df") - attr(ll_null, "df")

# p-value
p_val <- pchisq(dev_stat, df = df_diff, lower.tail = FALSE)

# Print results
cat("LogLik (null model):", round(ll_null, 2), "\n")
cat("LogLik (full model):", round(ll_full, 2), "\n")
cat("Deviance statistic:", round(dev_stat, 2), "\n")
cat("Degrees of freedom:", df_diff, "\n")
cat("p-value:", format.pval(p_val, digits = 4), "\n")

#Wald Teest
# Extract variable names from the model
term_labels <- names(coef(cp_gamma))

# Initialize a list to store test results
wald_results <- lapply(1:length(term_labels), function(term) {
  test <- wald.test(Sigma = vcov(cp_gamma), b = coef(cp_gamma), Terms = term)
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
print(p)
# Mean deviance
mean_deviance <- mean(deviances)
print(mean_deviance)



# --- Compute Prediction Accuracy on Test Data ---

# Extract actual and predicted values
y_true <- test_predictions$Actual
y_pred <- test_predictions$Predicted

# 1. Mean Squared Error (MSE) - test set
mse <- mean((y_true - y_pred)^2)

# 2. Mean Tweedie Deviance - use model's estimated p
p <- summary(reduced_cpg_model)$p
mean_tweedie_dev <- mean(tweedie.dev(y = y_true, mu = y_pred, power = p))

# Print results
cat("Mean Squared Error (MSE):", round(mse, 4), "\n")
cat("Mean Tweedie Deviance (p =", round(p, 2), "):", round(mean_tweedie_dev, 4), "\n")


# Estimate Tweedie power parameter (p)
# Use Total_Claim as the response variable
# and your selected predictors
p_est <- tweedie.profile(
  Total_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
    Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
    Territory + Annualized.pct.time.road + Total.miles.driven +
    Avg.pct.drive.week + Avg.pct.drive.4hrs + Avg.pct.drive.wkday +
    Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi +
    Avg.sudden.brakes.per.1000mi + Avg.turns.per.1000mi.int.8.12,
  data = data_train,
  p.vec = seq(1.1, 1.9, length = 15),
  do.plot = TRUE,
  do.smooth = TRUE,
  do.ci = FALSE,
  method = "interpolation"
)

# Extract optimal p
best_p <- p_est$p.max
best_p


####
# If AMT_Claim is NA when NB_Claim == 0, replace NA with 0:
data <- data %>%
  mutate(
    AMT_Claim = if_else(is.na(AMT_Claim), 0, AMT_Claim),
    NB_Claim  = if_else(is.na(NB_Claim), 0, NB_Claim),
    Total_Claim = NB_Claim * AMT_Claim
  )

# Quick checks
prop_zero <- mean(data$Total_Claim == 0)
cat("Proportion zero Total_Claim:", round(prop_zero,3), "\n")
summary(data$Total_Claim)

# 2. Keep factor conversions as before
data <- data %>%
  mutate(
    Insured.sex = as.factor(Insured.sex),
    Marital = as.factor(Marital),
    Car.use = as.factor(Car.use),
    Region = as.factor(Region)
  )

# 3. OPTIONAL: If you have an exposure variable (policy duration, e.g. exposure_yrs),
# include it as an offset: offset = log(exposure_yrs). If not, skip offset.

# 4. Create training/test split using the full data (stratify on NB_Claim or a zero/nonzero flag)
data <- data %>% mutate(HasLoss = as.factor(if_else(Total_Claim > 0, "yes", "no")))

set.seed(123)
library(rsample)
data_split <- initial_split(data, prop = 0.8, strata = "HasLoss")
data_train <- training(data_split)
data_test  <- testing(data_split)

# 5. Define formula (same predictors as you used)
my_formula <- as.formula(
  paste("Total_Claim ~",
        paste(c("Insured.age", "Insured.sex", "Car.age", "Marital",
                "Car.use", "Credit.score", "Region", "Annual.miles.drive", "Years.noclaims",
                "Territory", "Annualized.pct.time.road", "Total.miles.driven",
                "Avg.pct.drive.week", "Avg.pct.drive.4hrs", "Avg.pct.drive.wkday",
                "Avg.pct.drive.rush", "Mean.days.used.week", "Avg.sudden.accel.per.1000mi",
                "Avg.sudden.brakes.per.1000mi", "Avg.turns.per.1000mi.int.8.12"),
              collapse = " + "))
)

# 6. Profile p on the training data (include zeros now)
p_est <- tweedie.profile(
  formula = my_formula,
  data = data_train,
  p.vec = seq(1.1, 1.9, length = 15),   # start here
  do.plot = TRUE,
  do.smooth = TRUE,
  do.ci = TRUE,
  method = "interpolation"
)

# If the warning "True maximum possibly not detected" appears, increase range:
if (p_est$p.max == max(p_est$p.vec) | p_est$p.max == min(p_est$p.vec)) {
  p_est <- tweedie.profile(my_formula, data = data_train,
                           p.vec = seq(1.0, 2.2, length = 25),
                           do.plot = TRUE, do.smooth = TRUE, do.ci = TRUE,
                           method = "interpolation")
}

best_p <- p_est$p.max
cat("Estimated p:", best_p, "\n")


library(cplm)
tweedie_glm <- cpglm(
  Total_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
    Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
    Territory + Annualized.pct.time.road + Total.miles.driven +
    Avg.pct.drive.week + Avg.pct.drive.4hrs + Avg.pct.drive.wkday +
    Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi +
    Avg.sudden.brakes.per.1000mi + Avg.turns.per.1000mi.int.8.12 +
    offset(log(Duration)),
  data = data_train,
  link = "log",
  p = best_p
)
summary(tweedie_glm)

str(data)
