#Load Required Libraries
########################################
library(tidyverse)
library(cplm)
library(rsample)
library(statmod)   # for tweedie.profile
library(gridExtra)
library(scales)

#Read the aggregated data set####
data <- read_csv("/home/harrry/Documents/project/data/telematics_data.csv")


 #Data Preparation
########################################

# Replace missing values and compute Aggregate Claim
data <- data %>%
  mutate(
    AMT_Claim = if_else(is.na(AMT_Claim), 0, AMT_Claim),
    NB_Claim  = if_else(is.na(NB_Claim), 0, NB_Claim),
    Aggregate_Claim = NB_Claim * AMT_Claim,
    HasLoss = as.factor(if_else(Aggregate_Claim > 0, "yes", "no"))
  )

# Convert categorical variables
data <- data %>%
  mutate(
    Insured.sex = as.factor(Insured.sex),
    Marital     = as.factor(Marital),
    Car.use     = as.factor(Car.use),
    Region      = as.factor(Region)
  )

# Filter out invalid car ages
data <- data %>% filter(Car.age >= 0)

########################################
# 2. Exploratory Visualizations
########################################

# Number of claims distribution (include zeros)
# 1. Claim frequency WITH zeros
p1 <- ggplot(data, aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black") +
  labs(title = "Claim Frequency (with zeros)",
       x = "Number of Claims", y = "Count") +
  theme_minimal()

# 2. Claim frequency WITHOUT zeros
p2 <- ggplot(subset(data, NB_Claim > 0), aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "tomato", color = "black") +
  labs(title = "Claim Frequency (without zeros)",
       x = "Number of Claims", y = "Count") +
  theme_minimal()

# 3. Aggregate claim distribution (without zeros)
# Plot 3: Histogram of Aggreagate Claims (log scale)
p3 <- ggplot(data %>% filter(Aggregate_Claim > 0), aes(x = Aggregate_Claim)) +
  geom_histogram(bins = 30, fill = "purple", color = "black") +
  scale_x_log10(labels = scales::comma) +
  labs(title = "Histogram of Aggregate Claims ", x = "Aggregate Claim", y = "Count") +
  theme_minimal()


# Arrange the three plots side by side
grid.arrange(p1, p2, p3, ncol = 3)

########################################
# 3. Split Data into Training and Testing Sets
########################################
set.seed(123)
data_split <- initial_split(data, prop = 0.8, strata = "HasLoss")
data_train <- training(data_split)
data_test  <- testing(data_split)

########################################
# 4. Model Specification
########################################

# Define model formula (with Duration offset)
my_formula <- as.formula(
  paste("Aggregate_Claim ~",
        paste(c(
          "Insured.age", "Insured.sex", "Car.age", "Marital",
          "Car.use", "Credit.score", "Region", "Annual.miles.drive",
          "Years.noclaims", "Territory", "Annualized.pct.time.road",
          "Total.miles.driven", "Avg.pct.drive.week", "Avg.pct.drive.4hrs",
          "Avg.pct.drive.wkday", "Avg.pct.drive.rush", "Mean.days.used.week",
          "Avg.sudden.accel.per.1000mi", "Avg.sudden.brakes.per.1000mi",
          "Avg.turns.per.1000mi.int.8.12", "offset(log(Duration))"
        ), collapse = " + "))
)

########################################
# 5. Estimate Tweedie Power Parameter (p)
########################################

withCallingHandlers({
  suppressWarnings({
    p_est <- tweedie.profile(
      formula = my_formula,
      data = data_train,
      p.vec = seq(1.1, 1.7, length = 13),
      do.plot = TRUE,
      do.smooth = TRUE,
      do.ci = TRUE,
      method = "series"
    )
  })
}, warning = function(w) {
  if (any(grepl("glm.fit: algorithm did not converge|step size truncated|non-list contrasts", w$message))) {
    invokeRestart("muffleWarning")
  }
})

best_p <- p_est$p.max
cat("Estimated Tweedie power parameter (p):", round(best_p, 4), "\n")

########################################
# 6. Fit Final Tweedie GLM
########################################

final_model <- cpglm(
  formula = my_formula,
  data = data_train,
  link = "log",
  p = best_p
)

summary(final_model)

########################################
# Distribution of Claim Frequency (NB_Claim)
########################################

# (a) Including zeros — overall frequency
p_freq_all <- ggplot(data, aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
  labs(
    title = "Distribution of Claim Frequency (Including Zeros)",
    x = "Number of Claims per Policy",
    y = "Count"
  ) +
  theme_minimal()

# (b) Excluding zeros — conditional on having a claim
p_freq_pos <- ggplot(data %>% filter(NB_Claim > 0), aes(x = NB_Claim)) +
  geom_histogram(binwidth = 1, fill = "tomato", color = "black") +
  labs(
    title = "Distribution of Claim Frequency (Nonzero Only)",
    x = "Number of Claims (for Claiming Policies)",
    y = "Count"
  ) +
  theme_minimal()

grid.arrange(p_freq_all, p_freq_pos, ncol = 2)


