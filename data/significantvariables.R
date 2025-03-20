# Load necessary libraries
library(readr)
library(dplyr)
library(ggplot2)
library(caret)
library(glmnet)
library(randomForest)
library(ranger)

# Load dataset
df <- read_csv("Downloads/drivers project/telematics_syn-032021.csv")

# Rename columns to remove spaces and special characters
colnames(df) <- make.names(colnames(df))

# Convert categorical variables to factors
df <- df %>%
  mutate(across(where(is.character), as.factor))

# Define 5 traditional risk factors (manually selected)
traditional_vars <- c("Insured.age", "Credit.score", "Car.age", "Annual.miles.drive", "Years.noclaims")

# Filter only telematics variables for feature selection
telematics_df <- df %>%
  select(-all_of(traditional_vars), -NB_Claim)  # Remove traditional vars and target variable

# Subset the dataset (Take a random sample of 10,000 rows for faster processing)
set.seed(123)  # Ensure reproducibility
df_sample <- df %>% sample_n(10000)

# Run Random Forest only on telematics variables
rf_model <- ranger(NB_Claim ~ ., data = df_sample %>% select(all_of(names(telematics_df)), NB_Claim),
                   importance = "impurity", num.trees = 50, mtry = 10)

# Get top 15 telematics-based variables
rf_importance <- importance(rf_model)
telematics_vars <- names(sort(rf_importance, decreasing = TRUE))[1:15]  # Top 15 telematics variables

# Combine traditional + telematics variables
final_vars <- unique(c(traditional_vars, telematics_vars))
print(final_vars)  # Display selected variables

# Subset the dataset with selected variables
df_selected <- df %>% select(all_of(final_vars), NB_Claim)

# Save the selected dataset for further analysis
write_csv(df_selected, "selected_telematics_data.csv")

# Plot Variable Importance from Random Forest (Only for telematics variables)
barplot(sort(rf_importance, decreasing = TRUE)[1:15], las = 2, col = "blue", main = "Top 15 Telematics Features Importance")
