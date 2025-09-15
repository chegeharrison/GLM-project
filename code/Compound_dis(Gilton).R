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

# === 1. Compound Poisson Gamma ===
cp_gamma <- cpglm(
  Total_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
    Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
    Territory + Annualized.pct.time.road + Total.miles.driven + Avg.pct.drive.week + Avg.pct.drive.4hrs +
    Avg.pct.drive.wkday + Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi +
    Avg.sudden.brakes.per.1000mi + Avg.turns.per.1000mi.int.8.12,
  data = data_train,
  offset = log(Duration),
  link = "log"
)

# === 2. Compound Poisson Lognormal ===
freq_model <- glm(
  NB_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
    Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
    Territory + Annualized.pct.time.road + Total.miles.driven + Avg.pct.drive.week + Avg.pct.drive.4hrs +
    Avg.pct.drive.wkday + Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi +
    Avg.sudden.brakes.per.1000mi + Avg.turns.per.1000mi.int.8.12,
  data = data_train,
  family = poisson(link = "log"),
  offset = log(Duration)
)
sev_lognorm <- gamlss(
  AMT_Claim ~ Insured.age + Insured.sex + Car.age + Marital +
    Car.use + Credit.score + Region + Annual.miles.drive + Years.noclaims +
    Territory + Annualized.pct.time.road + Total.miles.driven + Avg.pct.drive.week + Avg.pct.drive.4hrs +
    Avg.pct.drive.wkday + Avg.pct.drive.rush + Mean.days.used.week + Avg.sudden.accel.per.1000mi +
    Avg.sudden.brakes.per.1000mi + Avg.turns.per.1000mi.int.8.12,
  data = subset(data_train, AMT_Claim > 0),
  family = LOGNO
)

# === 3. Compound Poisson Inverse Gaussian ===
sev_ig <- gamlss(
  AMT_Claim ~ Insured.age + Car.age + Car.use + Credit.score,
  data = subset(data_train, AMT_Claim > 0),
  family = IG
)

# === 4. Compound Poisson Exponential ===
# Severity: Exponential is Gamma(shape=1) → GLM with Gamma(link="log") works
sev_exp <- glm(
  AMT_Claim ~ Insured.age + Car.age + Car.use + Credit.score,
  data = subset(data_train, AMT_Claim > 0),
  family = Gamma(link = "log")
)

# === AIC/BIC helper ===
get_ic <- function(model, n, type = c("glm", "cpglm", "gamlss")) {
  type <- match.arg(type)
  
  if (type == "glm" || type == "gamlss") {
    k  <- attr(logLik(model), "df")
  } else if (type == "cpglm") {
    k  <- length(coef(model))
  }
  ll <- as.numeric(logLik(model))
  aic <- 2 * k - 2 * ll
  bic <- log(n) * k - 2 * ll
  return(c(AIC = aic, BIC = bic))
}

n <- nrow(data_train)

ic_gamma <- get_ic(cp_gamma, n, type = "cpglm")
ic_log   <- get_ic(freq_model, n, "glm") + get_ic(sev_lognorm, n, "gamlss")
ic_ig    <- get_ic(freq_model, n, "glm") + get_ic(sev_ig, n, "gamlss")
ic_exp   <- get_ic(freq_model, n, "glm") + get_ic(sev_exp, n, "glm")

comparison <- data.frame(
  Model = c("Compound Poisson Gamma", "Compound Poisson Lognormal", "Compound Poisson Inverse Gaussian", "Compound Poisson Exponential"),
  AIC   = c(ic_gamma["AIC"], ic_log["AIC"], ic_ig["AIC"], ic_exp["AIC"]),
  BIC   = c(ic_gamma["BIC"], ic_log["BIC"], ic_ig["BIC"], ic_exp["BIC"])
)

print(comparison)


####adequacy of the models
# Chi-Square GOF
cpglm_model <- cp_gamma

# Residual deviance and df
res_dev <- deviance(cpglm_model)
df_res <- length(cpglm_model$fitted.values) -1 - cpglm_model$df.residual

# p-value for goodness-of-fit test
p_val_dev <- pchisq(res_dev, df = df_res, lower.tail = FALSE)

# Print results
cat("Chi-Square statistic:", round(res_dev, 2), "\n")
cat("Degrees of Freedom:", df_res, "\n")
cat("p-value:", round(p_val_dev, 4), "\n")

#Wald Teest
# Extract variable names from the model
term_labels <- names(coef(cpglm_model))

# Initialize a list to store test results
wald_results <- lapply(1:length(term_labels), function(term) {
  test <- wald.test(Sigma = vcov(cpglm_model), b = coef(cpglm_model), Terms = term)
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
  Years.noclaims + Annualized.pct.time.road + Total.miles.driven +
  Avg.pct.drive.4hrs + Avg.sudden.accel.per.1000mi + 
  Avg.sudden.brakes.per.1000mi

# Fit the reduced Compound Poisson Gamma model
# Fit reduced model
reduced_cpg_model <- cpglm(reduced_formula, data = data_train, offset = log(Duration))

# Extract coefficients
coef_df <- as.data.frame(summary(reduced_cpg_model)$coefficients)

# Format p-values: round to 4 decimals, force small values to 0.0000
coef_df$`Pr(>|t|)` <- ifelse(
  coef_df$`Pr(>|t|)` < 0.0001, 
  "0.0000", 
  formatC(round(coef_df$`Pr(>|t|)`, 4), format = "f", digits = 4)
)

# Export to LaTeX
library(xtable)
print(
  xtable(coef_df, caption = "Parameter Estimates for the Reduced Compound Poisson-Gamma Model"),
  include.rownames = TRUE,
  digits = c(0, 4, 4, 4, 4),   # keeps 4 decimals for numeric cols
  sanitize.text.function = identity,
  comment = FALSE
)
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

# Extract coefficients table
coef_table <- summary(cp_gamma)$coefficients

# Convert to a data frame
coef_df <- as.data.frame(coef_table)

# Send to xtable with 4 sig figs for p-values (last column)
print(
  xtable(
    coef_df,
    caption = "Parameter Estimates for the Compound Poisson-Gamma Model",
    digits = c(0, 4, 4, 4, 4) # Intercept, Std.Error, t-value, p-value
  ),
  include.rownames = TRUE,
  comment = FALSE
)

str(data)