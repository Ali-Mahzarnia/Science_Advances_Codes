# ============================================================
# Reproducible Elastic Net for Lipid + Metabolome: PTB
# ============================================================

# Load libraries
library(pROC)
library(glmnet)
library(parallel)
library(xlsx)

# --------------------- Reproducibility Setup ---------------------
RNGkind("L'Ecuyer-CMRG")
set.seed(234)

# --------------------- Load Data ---------------------
data <- read.csv("Lipid_Metabolome_mom_PTB.csv")

# Handle categorical variables
data$Multiple.Birth[is.na(data$Multiple.Birth)] <- 0
data$Sex <- as.factor(data$Sex)
data$Multiple.Birth <- as.factor(data$Multiple.Birth)

# --------------------- Design Matrix ---------------------
X_feature <- as.matrix(data[, 11:(ncol(data) - 1)])
age <- data$AgeDelivery
age[age > 60] <- 20
bmi <- data$BMI
GAUltrasound <- data$GAUltrasound

dummy_sex <- model.matrix(~ Sex - 1, data)
dummy_multi_birth <- model.matrix(~ Multiple.Birth - 1, data)

X <- cbind(age, bmi, dummy_sex, dummy_multi_birth, GAUltrasound, X_feature)
colnames(X) <- make.names(colnames(X))
y <- data$PTB

# --------------------- Parameters ---------------------
n_trials <- 100
alphas <- seq(0, 1, by = 0.1)
AUCs <- numeric(n_trials)
feature_frequency <- numeric(ncol(X))
best_alphas <- numeric(n_trials)

# Penalize all lipid/metabolome features; not clinical covariates
# penalty.vec <- c(rep(0, 4), rep(1, 3), rep(0, 1), rep(1, ncol(X) - 8))

# --------------------- Monte Carlo Trials ---------------------
for (trial in 1:n_trials) {
  set.seed(1000 + trial)
  train.index <- sample(seq_along(y), floor(0.8 * length(y)), replace = FALSE)
  
  
  set.seed(2000 + trial)
  cv_results <- mclapply(alphas, function(alpha) {
    result <- NULL
    while (is.null(result)) {
      tryCatch({
        cvfit <- cv.glmnet(X[train.index, ], y[train.index],
                           family = "binomial", alpha = alpha,
                           type.measure = "auc", nfolds = 3,
                           # penalty.factor = penalty.vec,
                           nlambda = 10, thresh = 1e-3)
        result <- max(cvfit$cvm)
      }, error = function(e) result <<- NULL)
    }
    return(result)
  }, mc.cores = 4)
  
  best_alpha <- alphas[which.max(unlist(cv_results))]
  best_alphas[trial] <- best_alpha
  
  # Final model fit with selected alpha
  cvfit <- NULL
  while (is.null(cvfit)) {
    tryCatch({
      cvfit <- cv.glmnet(X[train.index, ], y[train.index],
                         family = "binomial", alpha = best_alpha,
                         type.measure = "auc", nfolds = 5,
                         # penalty.factor = penalty.vec
                         )
    }, error = function(e) cvfit <<- NULL)
  }
  
  model <- glmnet(X[train.index, ], y[train.index],
                  family = "binomial", alpha = best_alpha,
                  lambda = cvfit$lambda.min,
                  # penalty.factor = penalty.vec
                  )
  
  selected_features <- coef(model)[-1] != 0
  feature_frequency <- feature_frequency + as.numeric(selected_features)
  
  prob <- predict(model, newx = X[-train.index, ], type = "response")[, 1]
  roc_curve <- suppressMessages(roc(y[-train.index], prob))
  AUCs[trial] <- auc(roc_curve)
  
  cat("Trial", trial, "AUC:", round(AUCs[trial], 4), "\n")
}

# --------------------- AUC Summary ---------------------
mean_auc <- mean(AUCs)
sd_auc <- sd(AUCs)
n <- length(AUCs)
z_crit <- qnorm(0.975)
margin <- z_crit * sd_auc / sqrt(n)

cat("Average AUC:", round(mean_auc, 4), "\n")
cat("Z-based 95% CI: (", round(mean_auc - margin, 4), ",", round(mean_auc + margin, 4), ")\n")

percentiles <- quantile(AUCs, probs = c(0.025, 0.975))
cat("Percentile 95% CI: (", round(percentiles[1], 4), ",", round(percentiles[2], 4), ")\n")

# --------------------- Export AUC Results ---------------------
write.xlsx(data.frame(AUC = AUCs), file = "EN_Lipid_Metabolome_PTB_AUCs.xlsx")

# --------------------- Feature Frequency Summary ---------------------
feature_names <- colnames(X)
selected_features_data <- data.frame(
  Feature = feature_names[feature_frequency > 0],
  Frequency = feature_frequency[feature_frequency > 0]
)

selected_features_data$mean_0 <- NA
selected_features_data$mean_1 <- NA

for (i in 1:nrow(selected_features_data)) {
  j <- which(colnames(X) == selected_features_data$Feature[i])
  selected_features_data$mean_0[i] <- mean(as.numeric(X[y == 0, j]))
  selected_features_data$mean_1[i] <- mean(as.numeric(X[y == 1, j]))
}

# Identify metabolome columns
colnames_metabolome <- colnames(X)[which(colnames(X) == "M75T402_2_POS_RPLC"):ncol(X)]

# Split into Lipid and Metabolome
lipids_features <- selected_features_data[!selected_features_data$Feature %in% colnames_metabolome, ]
metabolome_features <- selected_features_data[selected_features_data$Feature %in% colnames_metabolome, ]

# Order by frequency
lipids_features <- lipids_features[order(-lipids_features$Frequency), ]
metabolome_features <- metabolome_features[order(-metabolome_features$Frequency), ]

# --------------------- Export Features ---------------------
write.xlsx(lipids_features, file = "EN_Lipid_Metabolome_features_PTB.xlsx", sheetName = "Lipids", row.names = FALSE)
write.xlsx(metabolome_features, file = "EN_Lipid_Metabolome_features_PTB.xlsx", sheetName = "Metabolome", row.names = FALSE, append = TRUE)

# --------------------- Export Best Alphas ---------------------
write.xlsx(data.frame(Trial = 1:n_trials, Best_Alpha = best_alphas),
           file = "EN_Best_alphas_PTB.xlsx")


# 
# # ============================================================
# # Clinical-Only Elastic Net for PTB (Penalized vs Unpenalized)
# # ============================================================
# 
# library(pROC)
# library(glmnet)
# library(caret)
# 
# # --------------------- Clinical X & y ---------------------
# # Assumes X and y already defined in your session
# X_clin <- X[, 1:8]      # Clinical covariates: age, bmi, sex, GA, multibirth
# y_clin <- y             # PTB outcome
# 
# # --------------------- Penalized Version (glmnet) ---------------------
# run_clinical_penalized <- function(label = "Penalized (glmnet)") {
#   AUCs <- numeric(100)
#   best_alphas <- numeric(100)
#   alphas <- seq(0, 1, by = 0.1)
#   penalty_vec <- rep(1, 8)
# 
#   set.seed(999)
# 
#   for (t in 1:100) {
#     train.idx <- createDataPartition(y_clin, p = 0.80, list = FALSE)
# 
#     # alpha search
#     cv_auc <- sapply(alphas, function(a) {
#       cv <- cv.glmnet(X_clin[train.idx, ], y_clin[train.idx],
#                       family = "binomial",
#                       alpha = a,
#                       type.measure = "auc",
#                       nfolds = 3,
#                       nlambda = 10,
#                       thresh = 1e-3,
#                       penalty.factor = penalty_vec)
#       max(cv$cvm)
#     })
#     best_alpha <- alphas[which.max(cv_auc)]
#     best_alphas[t] <- best_alpha
# 
#     # final model
#     cv_best <- cv.glmnet(X_clin[train.idx, ], y_clin[train.idx],
#                          family = "binomial",
#                          alpha = best_alpha,
#                          type.measure = "auc",
#                          nfolds = 3,
#                          nlambda = 10,
#                          thresh = 1e-3,
#                          penalty.factor = penalty_vec)
# 
#     model <- glmnet(X_clin[train.idx, ], y_clin[train.idx],
#                     family = "binomial",
#                     alpha = best_alpha,
#                     lambda = cv_best$lambda.min,
#                     thresh = 1e-3,
#                     penalty.factor = penalty_vec)
# 
#     p <- predict(model, newx = X_clin[-train.idx, ], type = "response")[,1]
#     AUCs[t] <- as.numeric(auc(roc(y_clin[-train.idx], p)))
# 
#     cat(sprintf("[%s] Trial %3d | α = %.1f | AUC = %.4f\n", label, t, best_alpha, AUCs[t]))
#   }
# 
#   mu <- mean(AUCs)
#   sd <- sd(AUCs)
#   ci <- qnorm(0.975) * sd / sqrt(100)
# 
#   cat(sprintf("\n[%s] Clinical-Only AUC: %.4f (95%% CI: %.4f – %.4f)\n\n",
#               label, mu, mu - ci, mu + ci))
# 
#   return(invisible(AUCs))
# }
# 
# # --------------------- Unpenalized Version (glm) ---------------------
# run_clinical_unpenalized_glm <- function(label = "Unpenalized (glm)") {
#   AUCs <- numeric(100)
#   set.seed(999)
# 
#   for (t in 1:100) {
#     train.idx <- createDataPartition(y_clin, p = 0.80, list = FALSE)
#     df_train <- data.frame(y = y_clin[train.idx], X_clin[train.idx, ])
#     df_test  <- data.frame(y = y_clin[-train.idx], X_clin[-train.idx, ])
# 
#     model <- glm(y ~ ., data = df_train, family = binomial)
#     p <- predict(model, newdata = df_test, type = "response")
#     AUCs[t] <- as.numeric(auc(roc(df_test$y, p)))
# 
#     cat(sprintf("[%s] Trial %3d | AUC = %.4f\n", label, t, AUCs[t]))
#   }
# 
#   mu <- mean(AUCs)
#   sd <- sd(AUCs)
#   ci <- qnorm(0.975) * sd / sqrt(100)
# 
#   cat(sprintf("\n[%s] Clinical-Only AUC: %.4f (95%% CI: %.4f – %.4f)\n\n",
#               label, mu, mu - ci, mu + ci))
# 
#   return(invisible(AUCs))
# }
# 
# # --------------------- Run Both Versions ---------------------
# 
# auc_penalized   <- run_clinical_penalized("Penalized (glmnet)")
# auc_unpenalized <- run_clinical_unpenalized_glm("Unpenalized (glm)")
