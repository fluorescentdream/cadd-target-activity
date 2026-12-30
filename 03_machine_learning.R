install.packages("randomForest")
library(tidyverse)
library(randomForest)

molecule_data <- read.csv("data/processed/jak2_molecule_and_descriptor_data.csv")

# prepare machine learning dataset
# select molecular descriptors and target variable 
ml_data <- molecule_data %>%
  select(
    pIC50,
    Molecular_Weight,
    LogP,
    TPSA
  )

# inspect prepared dataset
glimpse(ml_data)
head(ml_data)

# check for missing values
colSums(is.na(ml_data))

# split dataset into training and testing sets
# makes the random split reproducible
set.seed(123)

# randomly select 80% of observations for training
train_indices <- sample(
  seq_len(nrow(ml_data)),
  size = floor(0.8 * nrow(ml_data))
)

# create training and testing datasets
train_data <- ml_data[train_indices, ]

test_data <- ml_data[-train_indices, ]

# inspect dataset dimensions
dim(train_data)
dim(test_data)

#standardize molecular descriptors: put all three molecular descriptors on a comparable numerical scale
# calculate means and std deviations from training data
descriptor_means <- sapply( # apply function to each column
  train_data %>% select(-pIC50), # exclude ic50 bc thats what we're trying to predict
  mean
)

descriptor_sds <- sapply(
  train_data %>% select(-pIC50),
  sd
)

# copy to standardize
train_data_scaled <- train_data

# standardize training predictors
train_data_scaled[, -1] <- as.data.frame(
  scale(
    train_data %>% select(-pIC50),
    center = descriptor_means,
    scale = descriptor_sds
  )
)

# standardize testing predictors using training statistics
test_data_scaled <- test_data

test_data_scaled[, -1] <- as.data.frame(
  scale(
    test_data %>% select(-pIC50),
    center = descriptor_means,
    scale = descriptor_sds
  )
)

summary(train_data_scaled)


# calculate standardized mean and SD
mean(train_data_scaled$Molecular_Weight)

sd(train_data_scaled$Molecular_Weight)

# train multiple linear regression model
# fit model using training data
linear_model <- lm(
  pIC50 ~ Molecular_Weight + LogP + TPSA,
  data = train_data_scaled
)

summary(linear_model)

# predict pic50 using testing data
# generate predictions
linear_predictions <- predict(
  linear_model,
  newdata = test_data_scaled
)

# compare actual and predicted pIC50
prediction_results <- data.frame(
  Actual_pIC50 = test_data_scaled$pIC50,
  Predicted_pIC50 = linear_predictions
)

head(prediction_results)

# look at model performance
# calculate RMSE
rmse <- sqrt(
  mean((prediction_results$Actual_pIC50 -
          prediction_results$Predicted_pIC50)^2)
)

# calculate MAE
mae <- mean(
  abs(prediction_results$Actual_pIC50 -
        prediction_results$Predicted_pIC50)
)

# calculate R-squared based on testing data, not training r-squared from summary(linear_model)
r_squared <- 1 - 
  sum((prediction_results$Actual_pIC50 - prediction_results$Predicted_pIC50)^2) /
  sum((prediction_results$Actual_pIC50 - mean(prediction_results$Actual_pIC50))^2)

model_performance <- data.frame(
  Model = "Multiple Linear Regression",
  R_squared = r_squared,
  RMSE = rmse,
  MAE = mae
)

model_performance

# visualizing model predictions 
linear_plot <- ggplot(
  prediction_results,
  aes(x = Actual_pIC50, y = Predicted_pIC50)
) +
  geom_point(alpha = 0.4) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  labs(
    title = "Multiple Linear Regression: Actual vs. Predicted pIC50",
    x = "Actual pIC50",
    y = "Predicted pIC50"
  ) +
  theme_minimal()

ggsave(
  "figures/jak2_multiple-linear-regression_actual-vs-predicted.png",
  plot = linear_plot,
  width = 8,
  height = 5,
  dpi = 300
)

# this was lowkey bad, so move on to RANDOM FOREST MODEL ---->>>

# train random forest regression model
set.seed(123)

# train using original, unscaled predictors (using train_data rather than train_data_scaled), no need for standardizing
rf_model <- randomForest(
  pIC50 ~ Molecular_Weight + LogP + TPSA,
  data = train_data,
  ntree = 500,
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
    title = "Random Forest Regression: Actual vs. Predicted pIC50",
    x = "Actual pIC50",
    y = "Predicted pIC50"
  ) +
  theme_minimal()

rf_plot

ggsave(
  "figures/jak2_randomforest-regression_actual-vs-predicted.png",
  plot = linear_plot,
  width = 8,
  height = 5,
  dpi = 300
)

# compare model performance
model_comparison <- bind_rows(
  model_performance,
  rf_performance
)

model_comparison # random forest definitely favorable

# feature importance
importance(rf_model)

# open PNG graphics device
png(
  "figures/jak2_importance.png",
  width = 2400,
  height = 1500,
  res = 300
)

# generate feature importance plot
varImpPlot(
  rf_model,
  main = "Random Forest: Molecular Descriptor Importance"
)

# close graphics device and save image
dev.off()