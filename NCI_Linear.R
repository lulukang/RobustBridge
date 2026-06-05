# RealData_Worker.R
library(robustHD)
library(glmnet)
source("MMD_func.R")

# 1. Load and Pre-process Data (Full set screening)
data("nci60")
y_all <- protein[, 92]
correlations <- apply(gene, 2, corHuber, y_all)
keep <- partialOrder(abs(correlations), 100, decreasing = TRUE)
X_all <- gene[, keep]
X_all <- cbind(1, X_all) # Add intercept column
rho=1

n <- nrow(X_all)
p<- ncol(X_all)

# 2. Get Task ID and Set Seed for unique but reproducible split
s = as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))
set.seed(s + 2024) # Ensure every array task gets a different but stable split

# 3. Random Split: 45 for Training, 15 for Testing
train_idx <- sample(1:n_total, 45)
X_train <- X_all[train_idx, ]
y_train <- y_all[train_idx]
X_test  <- X_all[-train_idx, ]
y_test  <- y_all[-train_idx]

# Define cross-validation folds for the training set (size 45)
nfold <- 5
group_vec <- rep(1:nfold, length.out = 45)
cv.group <<- sample(group_vec) 

# Set bandwidths via median heuristic on training data
h_y <- median(as.numeric(dist(y_train)))
h_x <- median(as.numeric(dist(X_train[,-1])))

# 4. Benchmark: sparseLTS
# We use try() because sparseLTS can fail on certain small-n splits
fit_lts <- try(sparseLTS(as.matrix(X_train[,-1]), as.vector(y_train), 
                         lambda = seq(0.01, 0.5, length.out=10), 
                         mode="fraction", crit="PE"), silent=TRUE)

mspe_lts <- NA
if(!inherits(fit_lts, "try-error")) {
  pred_lts <- predict(fit_lts, as.matrix(X_test[,-1]))
  mspe_lts <- mean((y_test - pred_lts)^2)
}

# 5. Proposed: Prop_hat (O(n^2))
# Adjust tuning_lambda if necessary to match the scale of gene expression
tuning_lambda_real = seq(1e-3, 15, length.out = 50) 
cv_hat <- cv.tuning(X_train, y_train, tuning_lambda_real, nfold=5, 
                    obj_type="F", type="ADMM", h_y, h_x)
theta_hat <- ADMM_MMD(X_train, y_train, cv_hat$opt.lambda, 
                      obj_type="F", h_y, h_x)
mspe_hat <- mean((y_test - X_test %*% theta_hat)^2)

# 6. Proposed: Prop_tilde (O(n))
cv_tilde <- cv.tuning(X_train, y_train, tuning_lambda_real, nfold=5, 
                      obj_type="R", type="ADMM", h_y, h_x)
theta_tilde <- ADMM_MMD(X_train, y_train, cv_tilde$opt.lambda, 
                        obj_type="R", h_y, h_x)
mspe_tilde <- mean((y_test - X_test %*% theta_tilde)^2)

# 7. Save result row
res_row <- data.frame(Split = s, 
                      sparseLTS = mspe_lts, 
                      Prop_hat = mspe_hat, 
                      Prop_tilde = mspe_tilde)

if(!dir.exists("real_data_results")) dir.create("real_data_results")
write.csv(res_row, paste0("real_data_results/split_", s, ".csv"), row.names = FALSE)

### Generate Plot

setwd("~/Library/CloudStorage/Dropbox/Research_Active/MMD_GLM/Codes/real_data_results")
files <- list.files(pattern = "split_.*.csv")
all_mspe <- do.call(rbind, lapply(files, read.csv))

boxplot(all_mspe[,2:4], 
        main="MSPE on NCI-60 Dataset (50 Splits)",
        ylab="Mean Square Prediction Error",
        col=c("bisque", "lightblue", "lightgreen"),
        names=c("sparseLTS", expression(hat(theta)), expression(tilde(theta))))
