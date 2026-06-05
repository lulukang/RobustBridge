# RealData_Credit_Worker_Updated.R
library(glmnet)
source("MMD_func.R")

# 1. Load Data
data_raw <- na.omit(read.csv("default_credit_card.csv", header = TRUE))
y_all <- data_raw[, 25]
X_all <- as.matrix(data_raw[, 2:24])

# 2. Get Task ID and Set Seed for unique split
s = as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
set.seed(s + 3000)

# 3. Sampling Design
# Identify class indices
idx_0 <- which(y_all == 0)
idx_1 <- which(y_all == 1)
global_ratio_1 <- length(idx_1) / length(y_all)

# (1) Stratified Training Data (n=2000)
n_train <- 2000
n1_train <- floor(n_train * global_ratio_1)
n0_train <- n_train - n1_train

train_idx_1 <- sample(idx_1, n1_train)
train_idx_0 <- sample(idx_0, n0_train)
train_idx   <- c(train_idx_0, train_idx_1)

# (2) Random Testing Data (m=500) from the remaining pool
remaining_idx <- setdiff(1:nrow(data_raw), train_idx)
test_idx      <- sample(remaining_idx, 500)

y_train <- y_all[train_idx]; X_train <- X_all[train_idx, ]
y_test  <- y_all[test_idx];  X_test  <- X_all[test_idx, ]

# 4. Selective Standardization (X1, X5, X12-X23)
scale_cols <- c(1, 5, 12:23)
means <- apply(X_train[, scale_cols], 2, mean)
sds   <- apply(X_train[, scale_cols], 2, sd)

X_train[, scale_cols] <- scale(X_train[, scale_cols], center = means, scale = sds)
X_test[, scale_cols]  <- scale(X_test[, scale_cols], center = means, scale = sds)

# Safety check for constant columns
X_train[is.na(X_train)] <- 0
X_test[is.na(X_test)]   <- 0

# Add Intercept for MMD and Prediction Logic
X_train_f <- cbind(1, X_train)
X_test_f  <- cbind(1, X_test)
p <- ncol(X_train_f)

# CV Setup
nfold <- 5
cv.group <<- sample(rep(1:nfold, length.out = n_train))
tuning_lambda = seq(1e-4, 0.1, length.out = 20)
h_y <- sqrt(2)/2
h_x <- median(as.numeric(dist(X_train[sample(1:nrow(X_train), 1000), ])))

# 5. Benchmark: Standard Logistic Lasso
cv_lasso <- cv.glmnet(X_train, y_train, family="binomial", nfolds=5)
prob_lasso <- 1 / (1 + exp(-X_test_f %*% as.vector(coef(cv_lasso, s="lambda.min"))))
pe_lasso <- mean(abs(ifelse(prob_lasso > 0.5, 1, 0) - y_test)) * 100

# 6. Proposed: Prop_tilde (O(n))
cv_tilde <- cv.ADMM_MMD_logistic(X_train_f, y_train, tuning_lambda, nfold=5, obj_type="R", h_y, h_x)
theta_tilde <- ADMM_MMD_logistic(X_train_f, y_train, cv_tilde$opt.lambda, obj_type="R", h_y, h_x)
prob_tilde <- 1 / (1 + exp(-X_test_f %*% theta_tilde))
pe_tilde <- mean(abs(ifelse(prob_tilde > 0.5, 1, 0) - y_test)) * 100

# 7. Proposed: Prop_hat (O(n^2)) - Now manageable with n=2000
cv_hat <- cv.ADMM_MMD_logistic(X_train_f, y_train, tuning_lambda, nfold=5, obj_type="F", h_y, h_x)
theta_hat <- ADMM_MMD_logistic(X_train_f, y_train, cv_hat$opt.lambda, obj_type="F", h_y, h_x)
prob_hat <- 1 / (1 + exp(-X_test_f %*% theta_hat))
pe_hat <- mean(abs(ifelse(prob_hat > 0.5, 1, 0) - y_test)) * 100

# 8. Save
res <- data.frame(Split = s, Lasso = pe_lasso, Prop_hat = pe_hat, Prop_tilde = pe_tilde)
if(!dir.exists("results_credit_new")) dir.create("results_credit_new")
write.csv(res, paste0("results_credit_new/split_", s, ".csv"), row.names = FALSE)

setwd("~/Library/CloudStorage/Dropbox/Research_Active/MMD_GLM/Codes/results_credit")
files <- list.files(pattern = "split_.*.csv")
all_mspe <- do.call(rbind, lapply(files, read.csv))

boxplot(all_mspe[,2:4], 
        main="ME on Credit Card Data (50 Simulations)",
        ylab="Misclassification Error (%)",
        col=c("bisque", "lightblue", "lightgreen"),
        names=c("Logistic Lasso", expression(hat(theta)), expression(tilde(theta))))
