library(tidyverse)
library(tweedie)
library(statmod)
library(ggplot2)
library(performance)  # for model diagnostics
library(mgcv)         # used by tweedie for fitting

# Read the aggregated dataset
data <- read_csv("Documents/project/data/aggregated_telematics_24vars.csv")

