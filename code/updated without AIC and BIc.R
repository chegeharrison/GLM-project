########################################
# 📘 Load Required Libraries
########################################
library(tidyverse)
library(cplm)
library(rsample)
library(statmod)
library(gridExtra)
library(scales)
library(janitor)
library(skimr)
library(tweedie)
library(broom)
library(xtable)
library(dplyr)
library(aod)

########################################
# 📂 Step 1: Load and Inspect Data
########################################
data <- read_csv("/home/harrry/Documents/project/data/cleaned_no_multicollinearity.csv", show_col_types = FALSE)
str(data)
colSums(is.na(data))

########################################
# 🧩 Step 2: Data Cleaning
########################################
categorical_vars <- c("Insured.sex", "Marital", "Car.use", "Region")
data <- data %>%
  mutate(across(all_of(categorical_vars), as.factor),
         Car.age = ifelse(Car.age < 0, 0, Car.age),
         Duration = ifelse(Duration <= 0, 1, Duration))


############################################
# Visulations
##########################################
# Data visualization ####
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
  labs(title = "Histogram of Claim Amounts", 
       x = "Claim Amount (USD)", y = "Count") +
  theme_minimal()

# Plot 3: Histogram of Aggregate Claims (log scale)
p3 <- ggplot(data %>% filter(Aggregate_Claim > 0), aes(x = Aggregate_Claim)) +
  geom_histogram(bins = 30, fill = "purple", color = "black") +
  scale_x_log10(labels = scales::comma) +
  labs(title = "Histogram of Aggregate Claims", 
       x = "Aggregate Claim (USD)", y = "Count") +
  theme_minimal()

# Arrange all three side by side
grid.arrange(p1, p2, p3, ncol = 3)

########################################
# 🧮 Step 3: Define Response & HasLoss Indicator
########################################
data <- data %>%
  mutate(
    HasLoss = if_else(AMT_Claim > 0 | NB_Claim > 0, 1L, 0L),
    Aggregate_Claim = AMT_Claim / Duration
  )

########################################
# ✂️ Step 4: Stratified Train-Test Split
########################################
set.seed(123)
split <- initial_split(data, prop = 0.8, strata = "HasLoss")
train <- training(split)
test  <- testing(split)

########################################
# ⚙️ Step 5: Define Predictors and Model Formula
########################################
predictors <- c(
  "Insured.age", "Insured.sex", "Car.age", "Marital", "Car.use", "Credit.score",
  "Region", "Annual.miles.drive", "Total.miles.driven", "Annual.pct.driven",
  "Years.noclaims", "Night.drive", "Rush.hour.drive",
  "Agg.behavior", "Turning.intensity"
)
formula_tweedie <- as.formula(
  paste(" AMT_Claim ~", paste(predictors, collapse = " + "))
)

########################################
# 🧠 Step 6: Estimate Power Index Parameter (p)
########################################
tweedie_power <- tweedie.profile(
  formula    = formula_tweedie,
  data       = train,
  p.vec      = seq(1.1, 1.9, length = 15),
  offset     = log(train$Duration),
  do.plot    = TRUE,          # This will generate the plot
  do.smooth  = TRUE,
  do.ci      = TRUE,
  method     = "interpolation",
  verbose    = FALSE
)

########################################
# Extract the estimated p
p_hat <- tweedie_power$p.max
# ✅ Add vertical line at the estimated p
abline(v = p_hat, col = "red", lty = 2, lwd = 2)
cat("Estimated Tweedie power parameter (p̂):", round(p_hat, 3), "\n")



########################################
# 📘 Fit Tweedie GLM with estimated p
########################################

# Reuse p_hat from tweedie.profile
p_hat <- tweedie_power$p.max
cat("Using estimated power index p =", p_hat, "\n")

# Define Tweedie GLM formula with offset for exposure
formula_tweedie_glm <- as.formula(
  paste("AMT_Claim ~", paste(predictors, collapse = " + "), " + offset(log(Duration))")
)

# Fit Tweedie GLM (compound Poisson–Gamma)
tweedie_glm <- cpglm(
  formula = formula_tweedie_glm,
  data = train,
  link = "log",
  p = p_hat
)
# View summary of the fitted model
summary(tweedie_glm)



# Extract summary table
smry <- summary(tweedie_glm)


# Build coefficient table
coef_table <- as.data.frame(smry$coefficients)
# Print with xtable
xtable(coef_table, 
       digits = c(0, 4, 4, 3, 4),  # specify decimals for each column
       caption = "Parameter Estimation of Tweedie Compound Poisson Gamma Distribution",
       label = "tab:cpgamma")

#########################
#Significant Parameters
#########################
# ✅ Filter significant parameters (p < 0.05)
sig_table <- coef_table %>%
  filter(`Pr(>|t|)` < 0.05)

# ✅ Print LaTeX table of significant parameters
print(
  xtable(sig_table,
         digits = c(0, 4, 4, 3, 4),   # same formatting as your full table
         caption = "Significant Parameters of Tweedie Compound Poisson Gamma Distribution (5% Level)",
         label = "tab:sig_cpgamma"),
  include.rownames = TRUE,
  caption.placement = "top",
  comment = FALSE
)

#####
#reduce
#-----------------------------------------------#
# Reduced Compound Poisson Gamma (Tweedie) Model
#-----------------------------------------------#


reduced_predictors <- c(
  "Car.age", "Car.use", "Credit.score", 
  "Annual.miles.drive", "Annual.pct.driven",
  "Years.noclaims", "Rush.hour.drive",
  "Agg.behavior"
)

reduced_formula_tweedie <- as.formula(
  paste("AMT_Claim ~", paste(reduced_predictors, collapse = " + "), "+ offset(log(Duration))")
)

reduced_tweedie_glm <- cpglm(
  formula = reduced_formula_tweedie,
  data = train,
  link = "log",
  p = p_hat
)

summary(reduced_tweedie_glm)


###
# STEP: MODEL ADEQUACY ASSESSMENT
# --- Deviance Statistic Test for Model Adequacy ---

# Null model (intercept-only)
formula_null <- AMT_Claim ~ 1 + offset(log(Duration))
tweedie_null <- glm(
  formula = formula_null,
  family = tweedie(var.power = p_hat, link.power = 0),
  data = train
)

# Fitted Tweedie GLM model
tweedie_glm <- glm(
  formula = reduced_formula_tweedie,
  family = tweedie(var.power = p_hat, link.power = 0),
  data = train
)

# Extract deviances
null_deviance      <- tweedie_null$deviance
residual_deviance  <- tweedie_glm$deviance
df_diff            <- tweedie_null$df.residual - tweedie_glm$df.residual

# Deviance statistic (goodness of fit test)
deviance_stat <- null_deviance - residual_deviance
p_value <- pchisq(deviance_stat, df = df_diff, lower.tail = FALSE)


# Display results
cat("=== Deviance Goodness-of-Fit Test ===\n")
cat("Null Deviance:      ", round(null_deviance, 3), "\n")
cat("Residual Deviance:  ", round(residual_deviance, 3), "\n")
cat("Deviance Statistic: ", round(deviance_stat, 3), "\n")
cat("Degrees of Freedom: ", df_diff, "\n")
cat("p-value:            ", format.pval(p_value, digits = 4), "\n")

####
#Wald Test
####

# Extract coefficient table
coefs <- summary(tweedie_glm)$coefficients

# Compute Wald statistics (z^2)
wald_stat <- coefs[, "Estimate"]^2 / coefs[, "Std. Error"]^2

# p-values from chi-squared distribution
p_wald <- pchisq(wald_stat, df = 1, lower.tail = FALSE)

# Combine into a results table
wald_table <- data.frame(
  Estimate = coefs[, "Estimate"],
  Std_Error = coefs[, "Std. Error"],
  z_value = coefs[, "t value"],  # 't value' in glm output is actually z for large n
  Wald_Statistic = wald_stat,
  df = 1,
  p_value = p_wald,
  stringsAsFactors = FALSE
)

# Round for presentation
wald_table <- round(wald_table, 5)

# Print
print(wald_table)


####
#Prediction






