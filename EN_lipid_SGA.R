# ============================================================
# Reproducible Elastic Net for SGA with Parallel CV
# ============================================================

# Load packages
library(pROC)
library(glmnet)
library(parallel)
library(xlsx)
library(caret)
# Reproducibility settings
RNGkind("L'Ecuyer-CMRG")
set.seed(234)

# --------------------- Load Data ---------------------
data <- read.csv("Lipid_mom_SGA.csv")

# Handle missing values
data$Multiple.Birth[is.na(data$Multiple.Birth)] <- 0

# Convert to factor
data$Sex <- as.factor(data$Sex)
data$Multiple.Birth <- as.factor(data$Multiple.Birth)


#############
# --------------------- Remove Low-Variance Features ---------------------
feature_matrix <- data[, 11:(ncol(data) - 1)]  # Initial feature matrix
numeric_vars <- sapply(feature_matrix, is.numeric)

# Keep only numeric features and compute variances
variances <- apply(feature_matrix[, numeric_vars], 2, var, na.rm = TRUE)

# Define a variance threshold — adjust as needed (e.g., 0.001 for omics data)
var_thresh <- quantile(variances, 0.35)
keep_vars <- names(variances[variances > var_thresh])

# Filter features
X_feature <- as.matrix(feature_matrix[, keep_vars])




# Design matrix
# X_feature <- as.matrix(data[, 11:(ncol(data)-1)])
age <- data$AgeDelivery
age[age > 60] <- 20 #mean(age[age<60]) # Cap implausibly high maternal ages (>60) by replacing with mean age of plausible range
bmi <- data$BMI
GAUltrasound <- data$GAUltrasound

# Dummy coding
dummy_sex <- model.matrix(~ Sex - 1, data)
dummy_multi_birth <- model.matrix(~ Multiple.Birth - 1, data)

# Final X and y
y <- data$SGA_weight
X <- cbind(age, bmi, dummy_sex, dummy_multi_birth, GAUltrasound, X_feature)
colnames(X) <- make.names(colnames(X))  # Ensure safe column names

# --------------------- Parameters ---------------------
n_trials <- 100
alphas <- seq(0, 1, by = 0.1)
AUCs <- numeric(n_trials)
feature_frequency <- numeric(ncol(X))
best_alphas <- numeric(n_trials)


penalty.vec <- c(rep(0, 4), rep(1, 3), rep(0, 1), rep(1, ncol(X) - 8))
# --------------------- Monte Carlo Loop ---------------------
for (trial in 1:n_trials) {
  
  # Set reproducible seed per trial
  set.seed(1000 + trial)
  
  train.index <- createDataPartition(y, p = 0.80, list = FALSE)
  
  # CV for different alphas
  set.seed(2000 + trial)
  cv_results <- mclapply(alphas, function(alpha) {
    result <- NULL
    while (is.null(result)) {
      tryCatch({
        cvfit <- cv.glmnet(X[train.index, ], y[train.index], family = "binomial", alpha = alpha,
                           type.measure = "auc", nfolds = 3,
                           penalty.factor = penalty.vec,
                           nlambda = 10, 
                           thresh = 1e-3
                           )
        result <- max(cvfit$cvm)
      }, error = function(e) result <<- NULL)
    }
    return(result)
  }, mc.cores = 4)
  
  best_alpha <- alphas[which.max(unlist(cv_results))]
  best_alphas[trial] <- best_alpha
  
  # Fit final model
  # Retry cv.glmnet in case of occasional convergence error
  cvfit <- NULL 
  while (is.null(cvfit)) {
    tryCatch({
      cvfit <- cv.glmnet(X[train.index, ], y[train.index], family = "binomial",
                         alpha = best_alpha, type.measure = "auc",
                         nfolds = 3,
                         penalty.factor =penalty.vec  ,
                         thresh = 1e-3
                         )
    }, error = function(e) cvfit <<- NULL)
  }
  
  model <- glmnet(X[train.index, ], y[train.index], family = "binomial",
                  alpha = best_alpha, lambda = cvfit$lambda.min,
                  thresh = 1e-3,
                  penalty.factor = penalty.vec 
                  )
  
  # Update feature selection frequency
  selected <- coef(model)[-1] != 0 # Get non-zero coefficients (selected features) from model, excluding intercept
  feature_frequency <- feature_frequency + as.numeric(selected)
  
  # Predict on test set
  prob <- predict(model, newx = X[-train.index, ], type = "response")[, 1]
  
  roc_curve <- suppressMessages(roc(y[-train.index], prob))
  auc_value <- auc(roc_curve)
  AUCs[trial] <- auc_value
  
  cat("Trial", trial, "AUC:", round(auc_value, 4), "\n")
}

# --------------------- Output AUC Summary ---------------------
mean_auc <- mean(AUCs)
sd_auc <- sd(AUCs)
n <- length(AUCs)
z_crit <- qnorm(0.975) # Compute 95% confidence interval using normal approximation (z-based)
margin <- z_crit * (sd_auc / sqrt(n))

cat("Average AUC:", round(mean_auc, 4), "\n")
cat("Z-based 95% CI: (", round(mean_auc - margin, 4), ",", round(mean_auc + margin, 4), ")\n")

# --------------------- Save Results ---------------------
write.xlsx(data.frame(AUC = AUCs), "EN_Lipid_SGA_AUCs.xlsx")

# Top features with means
feature_names <- colnames(X)
selected_features_data <- data.frame(
  Feature = feature_names[feature_frequency > 0],
  Frequency = feature_frequency[feature_frequency > 0]
)

selected_features_data$mean_0 <- NA
selected_features_data$mean_1 <- NA

for (i in 1:nrow(selected_features_data)) {
  j <- which(feature_names == selected_features_data$Feature[i])
  selected_features_data$mean_0[i] <- mean(as.numeric(X[y == 0, j])) # Compute mean of feature j among controls (y == 0)
  selected_features_data$mean_1[i] <- mean(as.numeric(X[y == 1, j]))
}

selected_features_data <- selected_features_data[order(-selected_features_data$Frequency), ]
write.xlsx(selected_features_data, "EN_Lipid_features_SGA.xlsx")

# Save alpha selection
write.xlsx(data.frame(Trial = 1:n_trials, Best_Alpha = best_alphas),
           "EN_Best_alphas_SGA.xlsx")


