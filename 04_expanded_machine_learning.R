library(tidyverse)
library(randomForest)

molecule_data <- read.csv("data/processed/jak2_expanded_descriptor_data.csv")

# prepare machine learning dataset
# select molecular descriptors and target variable 
ml_data <- molecule_data %>%
  select(
    pIC50,
    Molecular_Weight,
    LogP,
    TPSA,
    HBD,
    HBA,
    Rotatable_Bonds,
    Ring_Count,
    Aromatic_Rings,
    Fraction_CSP3,
    Heavy_Atom_Count,
    QED
  )

# train random forest regression model
set.seed(123)

# randomly select 80% of observations for training
train_indices <- sample(
  seq_len(nrow(ml_data)),
  size = floor(0.8 * nrow(ml_data))
)

# create training and testing datasets
train_data <- ml_data[train_indices, ]

test_data <- ml_data[-train_indices, ]

# train using original, unscaled predictors (using train_data rather than train_data_scaled), no need for standardizing
# test different mtry values using out-of-bag error
set.seed(123)

# controls the number of randomly selected predictors considered as candidates at each split in a tree
# then chooses the best split from the predictors it considered
tuning_results <- tuneRF(
  x = train_data %>% select(-pIC50), # predictor variables, 11 descriptors
  y = train_data$pIC50,
  ntreeTry = 500, # builds 500 trees for each tested mtry value
  stepFactor = 1.5, # changes mtry by a factor of 1.5 when searching
  improve = 0.01, # requires at least 1% relative OOB error improvement to continue searching
  trace = TRUE,
  plot = TRUE
)

# select the mtry value with the lowest OOB error
best_mtry <- tuning_results[
  which.min(tuning_results[, "OOBError"]),
  "mtry"
]

# test different nodesize values
nodesize_values <- c(1, 3, 5, 10, 15)

nodesize_results <- data.frame(
  nodesize = nodesize_values,
  OOB_Error = NA
)

for (i in seq_along(nodesize_values)) {
  
  set.seed(123)
  
  model <- randomForest(
    pIC50 ~ .,
    data = train_data,
    ntree = 500,
    mtry = best_mtry,
    nodesize = nodesize_values[i]
  )
  
  nodesize_results$OOB_Error[i] <- tail(model$mse, 1)
}

# select nodesize value with the lowest OOB error
best_nodesize <- nodesize_results$nodesize[
  which.min(nodesize_results$OOB_Error)
]

print(nodesize_results)
print(best_mtry)
print(best_nodesize)

# train optimized Random Forest model
set.seed(123)

rf_model <- randomForest(
  pIC50 ~ .,
  data = train_data,
  ntree = 500,
  mtry = best_mtry,
  nodesize = best_nodesize,
  importance = TRUE
)

print(rf_model)

# generate predictions
rf_predictions <- predict(
  rf_model,
  newdata = test_data
)

rf_results <- data.frame(
  Actual_pIC50 = test_data$pIC50,
  Predicted_pIC50 = rf_predictions
)

head(rf_results)

# evaluate random forest performance
# calculate RMSE
rf_rmse <- sqrt(
  mean((rf_results$Actual_pIC50 -
          rf_results$Predicted_pIC50)^2)
)

# calculate MAE
rf_mae <- mean(
  abs(rf_results$Actual_pIC50 -
        rf_results$Predicted_pIC50)
)

# calculate R-squared based on testing data, not training r-squared from summary(linear_model)
rf_r_squared <- 1 - 
  sum((rf_results$Actual_pIC50 - rf_results$Predicted_pIC50)^2) /
  sum((rf_results$Actual_pIC50 - mean(rf_results$Actual_pIC50))^2)

# much better! r squared = 0.49
rf_performance <- data.frame(
  Model = "Random Forest",
  R_squared = rf_r_squared,
  RMSE = rf_rmse,
  MAE = rf_mae
)

rf_performance # better but still kind of bad especially r squared of around .34

rf_plot <- ggplot(
  rf_results,
  aes(x = Actual_pIC50, y = Predicted_pIC50)
) +
  geom_point(alpha = 0.4) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  labs(
    title = "Expanded Random Forest Regression: Actual vs. Predicted pIC50",
    x = "Actual pIC50",
    y = "Predicted pIC50"
  ) +
  theme_minimal()

rf_plot

ggsave(
  "figures/jak2_expanded_randomforest-regression_actual-vs-predicted.png",
  plot = rf_plot,
  width = 8,
  height = 5,
  dpi = 300
)

# feature importance
importance(rf_model)

# open PNG graphics device
png(
  "figures/jak2_expanded_importance.png",
  width = 2400,
  height = 1500,
  res = 300
)

# generate feature importance plot
varImpPlot(
  rf_model,
  main = "Expanded Random Forest: Molecular Descriptor Importance"
)

# close graphics device and save image
dev.off()