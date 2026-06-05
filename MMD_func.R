## generate cov matrix with AR structure
## p: dimension of cov matrix generated
AR = function(r, p)
{
	cov_design = array(0, dim = c(p,p))
	for(i in 1:p)
	{
		for(j in 1:i)
      	{
   			cov_design[i,j] = r^(abs(i-j))
			if(abs(cov_design[i,j]) < 1e-3)
			{
				cov_design[i,j] = 0
			}
			cov_design[j,i] = cov_design[i,j]
      	}
	}
	return(cov_design)
}


FPFN = function(true, estimate)
{
	FP = 0
	FN = 0
	for(i in 1:length(true))
	{
		if(estimate[i] != 0 & true[i] == 0){FP = FP + 1}
		if(estimate[i] == 0 & true[i] != 0){FN = FN + 1}
	}
	return(list(FP = FP, FN = FN, FSL = FP+FN))
}


## data_x, data_y: data
## return: Loh 2017's estimate
PGM = function(data_x, data_y, lamda)
{
	nSam = nrow(data_x)
	p = ncol(data_x)

	# compute leveraging weights
    	levWit = apply(data_x, 1, function(x) sum(x*x))
    	levWit = 9 / levWit
    	levWit[levWit > 1] = 1

	beta = Variable(p) 
	obj = sum(huber(levWit*(data_y - data_x %*% beta), 1.345)) + lamda*sum(abs(beta))
	prob = Problem(Minimize(obj))
	result = solve(prob)
	phi = result$getValue(beta)
	return(as.numeric(phi))
}


## use cv to choose the optimal tuning parameter
## X: data matrix including intercept
## y: response data
## tuning_lambd: a vector
## nfold: nfold cv
## obj_type: take two values: "F" and "R"
## type: "ADMM", "Loh"
## return: the optimal tuning parameter
##         cv mse for each tuning parameter
cv.tuning = function(X, y, tuning_lambda, nfold, obj_type=NULL, type,h_y, h_x)
{
	cv.mse = rep(0, length(tuning_lambda)) 		## record mse value for each tuning parameter
	for(k in 1:length(tuning_lambda))
	{
		cv.theta_hat = matrix(0, nrow=nfold, ncol=ncol(X))	## record estimate of theta for each fold
		for(i in 1:nfold)
		{
			index = which(cv.group == i)
			cv.validate.y = y[index]
			cv.validate.X = X[index,]
			cv.train.y = y[-index]
			cv.train.X = X[-index,]

			if(type == "Loh")
			{
				theta_temp = PGM(cv.train.X, cv.train.y, tuning_lambda[k])
			}
			if(type == "ADMM")
			{
				theta_temp = ADMM_MMD(cv.train.X, cv.train.y, tuning_lambda[k], obj_type = obj_type, h_y,h_x)
			}
			theta_temp[abs(theta_temp)<0.1] = 0
			cv.theta_hat[i,] = theta_temp
			cv.mse[k] = cv.mse[k] + mean((cv.validate.y - cv.validate.X %*% theta_temp)^2)
		}
		## if all the estimates of theta except intercept are zeros, then for loop terminates.
		if(sum(cv.theta_hat[,-1] != 0) == 0)
		{
			break
		}
	}
	cv.mse.trim = cv.mse[1:k]				## discard cv.mse that is not computed due to termination of for loop
	opt.lambda = tuning_lambda[which.min(cv.mse.trim)]
	return(list(opt.lambda = opt.lambda, cv.mse = cv.mse.trim))
}



## Generate random data for Gaussian linear model
## true_sigma: the variance of error term in linear model
## tao: percent of contamination
## error_dist: the distribution of error term. Norm = 1, Laplace = 2,  t_df5 = 3
## contam_type: X1 = 1, X2 = 2，y = 3
data_gen_Normal = function(m,n,p,true_theta,true_covX,true_sigma,tao,error_dist,contam_type)
{
	sim_data = array(data=NA, dim=c(n, p+1, m))
	for(w in 1:m)
	{
		X_temp = mvrnorm(n, rep(0,p-1), true_covX)
		X = cbind(rep(1,n), X_temp)
		y = as.numeric(X %*% true_theta) + rnorm(n, 0, true_sigma)
		if(error_dist == 2)
		{
			y = as.numeric(X %*% true_theta) + rlaplace(n, 0, true_sigma)
		}
		if(error_dist == 3)
		{
			y = as.numeric(X %*% true_theta) + rt(n, 5)
		}

		if(tao != 0)
		{
			contam_n = floor(n * tao)
			index = sample(n, contam_n)
			if(contam_type == 1)
			{
				X[index,2] = rnorm(contam_n, 5, 1)
			}
			if(contam_type == 2)
			{
				X[index,2] = rnorm(contam_n, 5, 1)
				X[index,5] = rnorm(contam_n, 5, 1)
			}
			if(contam_type == 3)
			{
				y[index] = rnorm(contam_n, 10, 1)
			}
		}
		sim_data[,,w] = cbind(y, X)                          
	}
	return(sim_data)
}

## derivative of objective for Gaussian linear case for reduced model
## D_X, D_y: data

g_R = function(D_X, D_y, theta, sigma2, gamma, eta_new,h_y)
{
	e = as.numeric(D_y - D_X %*% theta)
	temp3 = e * exp(-0.5 * e^2 / (sigma2 + h_y^2))
	temp4 = colSums(temp3 * D_X)
	value = -2*h_y / (nrow(D_X)*(sigma2 + h_y^2)^(3/2)) * temp4 + gamma + rho*(theta - eta_new)
	return(as.numeric(value))
}


#g_F = function(D_X, D_y, theta, sigma2, gamma, eta_new)
#{
#	e = as.numeric(D_y - D_X %*% theta)
#	temp3 = e * exp(-0.5 * e^2 / (sigma2 + h^2))
#	temp4 = colSums(temp3 * D_X)
#	value = -2*h / (nrow(D_X)*(sigma2 + h^2)^(3/2)) * temp4 + gamma + rho*(theta - eta_new)
#	value = value - 2*h / (nrow(D_X)*(2*sigma2 + h^2)^(1/2)) * colSums(e * D_X)
#	return(as.numeric(value))
#}

g_F = function(D_X, D_y, theta, sigma2, gamma, eta_new,h_y,h_x) {
  n = nrow(D_X)
  V1 = 2 * sigma2 + h_y^2
  V2 = sigma2 + h_y^2
  
  # Precompute Kx matrix if n is not too large, or compute on the fly
  # Here we use the kernel formula: exp(-0.5 * ||xi - xj||^2/h_x^2)
  # 
  dist_mat = as.matrix(dist(D_X[,-1])) # Distances excluding intercept
  Kx = exp(-0.5 * dist_mat^2/h_x^2)
  
  grad_total = rep(0, length(theta))
  
  # Terms for Term 1 (Pairwise interaction of X)
  for(i in 1:n) {
    # Term 1 Gradient
    diff_X = t(t(D_X) - D_X[i,]) 
    theta_diff_X = as.numeric(diff_X %*% theta)
    T1_factors = -h_y / (V1^(3/2)) * theta_diff_X * exp(-0.5 * theta_diff_X^2 / V1)
    
    # Term 2 Gradient (Residuals)
    resids = as.numeric(D_y[i] - D_X %*% theta)
    T2_factors = (2 * h_y / V2^(3/2)) * resids * exp(-0.5 * resids^2 / V2)
    
    # Weight by Kx
    grad_i = colSums(Kx[i,] * (T1_factors * diff_X - T2_factors * D_X))
    grad_total = grad_total + grad_i
  }
  
  value = (1/n^2) * grad_total + gamma + rho * (theta - eta_new)
  return(as.numeric(value))
}

## derivative of objective for Guassian linear case for full model
## D_X, D_y: data
#g_F = function(D_X, D_y, theta, sigma2, gamma, eta_new,h_y)
#{
#	for(i in 1:nrow(D_X))
#	{
#		Xj_i = t(t(D_X) - D_X[i,])
#		temp3_1 = as.numeric(Xj_i %*% theta)
#		temp3_2 = temp3_1 * exp(-0.5 * temp3_1^2 / (2*sigma2 + h_y^2)) / (2*sigma2 + h_y^2)^(3/2)
#
#		e = as.numeric(D_y[i] - D_X %*% theta)
#		temp3_3 = 2 * e * exp(-0.5 * e^2 / (sigma2 + h_y^2)) / (sigma2 + h_y^2)^(3/2)
#
#		temp4_1 = temp3_2 * Xj_i + temp3_3 * D_X
#
#		kernel = exp(-100 * rowSums((Xj_i)^2)) 		# kernel function of X
#		temp4 = colSums(kernel * temp4_1)
#	}
#	value = -h_y * temp4 / nrow(D_X) + gamma + rho*(theta - eta_new)
#	return(as.numeric(value))
#}


## D_X, D_y: data
## theta_old: initial value of coef. parameters, a vector
## sigma2_old: initial value of the variance of error term, a scalar
## obj_type: take two values: "F" and "R"
## gamma: Lagrangian multiplier in ADMM
## eta_new: eta in ADMM
## rate: learning rate
Adagrad = function(D_X, D_y, theta_old, sigma2_old, obj_type, gamma, eta_new, h_y, h_x, rate = 0.1, maxIter = 500, tolerance = 1e-4)
{
	diff.adagrad = 1
	count.adagrad = 0
	G = rep(0, p)
	while(diff.adagrad > tolerance & count.adagrad <= maxIter)
	{
		temp5 = rep(0,p)
		if(obj_type == "R")
		{
			temp5 = g_R(D_X, D_y, theta_old, sigma2_old, gamma, eta_new,h_y)
		}
		if(obj_type == "F")
		{
			temp5 = g_F(D_X, D_y, theta_old, sigma2_old, gamma, eta_new,h_y, h_x)
		}
		G = G + temp5^2
		theta_new = theta_old - rate / sqrt(G + 1e-12) * temp5
		sigma2_new = mean((D_y - D_X %*% theta_new)^2)

		## stopping criteria
		diff.adagrad = mean(abs(theta_new - theta_old))
		theta_old = as.numeric(theta_new)
		sigma2_old = sigma2_new
		count.adagrad = count.adagrad + 1
	}
	return(list(theta_est = theta_old, sigma2_est=sigma2_old))
}



## D_X, D_y: data
## lambda: tuning parameters, a scalar
## obj_type: take two values: "F" and "R"
## gamma: Lagrangian multiplier
## return: the estimate of theta by ADMM via data D_X and D_y
ADMM_MMD = function(D_X, D_y, lambda, obj_type, h_y, h_x, gamma = 0, maxIter = 200, tol = 1e-3)
{
	if(lambda < 0)	
	{  
		print("lambda cannot be negative")
		break
	}

	if(gamma == 0)
	{
		gamma = rep(0,p)
	}

	## compute initial value for coef. parameter
	glmmod = glmnet(D_X[,-1], D_y, family = 'gaussian', alpha = 1)
	theta_old = as.vector(coef(glmmod, s = (cv.glmnet(D_X[,-1], D_y, nfolds = 5, alpha = 1)$lambda.min)))
	sigma2_old = mean((D_y - D_X %*% theta_old)^2)

	eta_old = rep(0,p)
	diff = 1
	count = 0
	while(diff > tol & count <= maxIter)
	{
		#print(c(count, diff))

		## step1: update eta
		temp1 = theta_old + gamma / rho
		temp2 = abs(temp1) - lambda / rho
		temp2[temp2<0] = 0
		eta_new = sign(temp1) * temp2
		

		## step2: update theta using adagrad algorithm
		ada_result = Adagrad(D_X, D_y, theta_old, sigma2_old, obj_type = obj_type, gamma, eta_new,h_y, h_x)
		theta_new = ada_result$theta_est
		sigma2_old = ada_result$sigma2_est


		## step 3: update gamma
		gamma = gamma + rho*(theta_new - eta_new)

		## stopping criteria
		diff1 = sqrt(mean((eta_new - eta_old)^2))
		diff2 = sqrt(mean((theta_old - eta_new)^2))
		diff = max(diff1, diff2)

		theta_old = theta_new
		eta_old = eta_new
		count = count + 1
	}
	return(theta_old)
}


## Generate random data for logistic model
## tao: percent of contamination
## contam_type: 1, 2, 3, 4
data_gen_logistic = function(m,n,p,true_theta,true_covX,tao,contam_type)
{
	p_a = sum(true_theta != 0)
	sim_data = array(data=NA, dim=c(n, p+1, m))
	for(w in 1:m)
	{
		X_temp = mvrnorm(n, rep(0,p-1), true_covX)
		X = cbind(rep(1,n), X_temp)
		prob = as.numeric(1 / (1 + exp(-X %*% true_theta)))
		y = rbinom(n,1,prob)

		if(tao != 0)
		{
			contam_n = floor(n * tao)
			index = sample(n, contam_n)
			if(contam_type == 1)
			{
				X[index,2] = rnorm(contam_n, 20, 1)
				X[index,5] = rnorm(contam_n, 20, 1)
			}
			if(contam_type == 2)
			{
				for(i in 1:p_a)
				{
					X[index,i] = rnorm(contam_n, 20, 1)
				}
			}
			if(contam_type == 3)
			{
				for(i in 1:p_a)
				{
					X[index,i] = rnorm(contam_n, 20, 1)
				}
				y[index] = 1 - y[index]
			}
			if(contam_type == 4)
			{
				for(i in 1:p_a)
				{
					X[index,i] = rnorm(contam_n, 20, 1)
				}
				index = sample(n, contam_n)
				y[index] = 1 - y[index]
			}
		}
		sim_data[,,w] = cbind(y, X)                          
	}
	return(sim_data)
}


## derivative of objective for logistic regression case
## D_X, D_y: data
#g_R_logistic = function(D_X, D_y, theta, gamma, eta_new)
#{
#	index = which(D_y == 1)
#	X_y1 = D_X[index,]
#	X_y0 = D_X[-index,]
#	temp3_0 = as.numeric(exp(X_y0 %*% theta))
#	temp3_1 = as.numeric(exp(X_y1 %*% theta))

#	temp4_0 = colSums((temp3_0 / (1 + temp3_0))*(temp3_0 / (1 + temp3_0)^2) * X_y0)  # to avoid Inf value
#	temp4_1 = colSums((temp3_1 / (1 + temp3_1))* (1 / (1 + temp3_1)^2) * X_y1)	# to avoid Inf value

#	value = 2/nrow(D_X) * (temp4_0 - temp4_1) + gamma + rho*(theta - eta_new)
#	return(as.numeric(value))
#}
## Revised derivative for logistic O(n) estimator
g_R_logistic = function(D_X, D_y, theta, gamma, eta_new) {
  # Calculate pi_i safely
  eta_vec = as.numeric(D_X %*% theta)
  pi_vec = 1 / (1 + exp(-eta_vec))
  
  # Based on derivation: grad = 2 * pi^2 * (1-pi) * x if y=0
  # grad = -2 * (1-pi)^2 * pi * x if y=1
  # We can combine these:
  grad_factors = ifelse(D_y == 0, 
                        2 * pi_vec^2 * (1 - pi_vec), 
                        -2 * (1 - pi_vec)^2 * pi_vec)
  
  loss_grad = colMeans(grad_factors * D_X)
  
  value = loss_grad + gamma + rho * (theta - eta_new)
  return(as.numeric(value))
}


## derivative of objective for logistic regression case
## D_X, D_y: data
## Note that this function need modification
#g_F_logistic = function(D_X, D_y, theta, gamma, eta_new)
#{
#	index = which(D_y == 1)
#	X_y1 = D_X[index,]
#	X_y0 = D_X[-index,]
#	temp3_0 = as.numeric(exp(X_y0 %*% theta))
#	temp3_1 = as.numeric(exp(X_y1 %*% theta))

#	temp4_0 = colSums(temp3_0^2 / (1 + temp3_0)^3 * X_y0)
#	temp4_1 = colSums(temp3_1 / (1 + temp3_1)^3 * X_y1)

#	value = 2/nrow(D_X) * (temp4_0 - temp4_1) + gamma + rho*(theta - eta_new)
#	return(as.numeric(value))
#}

g_F_logistic = function(D_X, D_y, theta, gamma, eta_new, h_y, h_x) {
  n = nrow(D_X)
  p = length(theta)
  
  # 1. Calculate pi_i and gradient components
  eta_vec = as.numeric(D_X %*% theta)
  pi_vec = 1 / (1 + exp(-eta_vec))
  pi_grad = pi_vec * (1 - pi_vec)  # This is pi_k(1 - pi_k)
  pi_diff = 2 * pi_vec - 1         # This is (2*pi_k - 1)
  
  # 2. Compute Input Kernel Matrix Kx (n x n)
  # dist() uses X[,-1] to exclude intercept as per your notes
  dist_mat = as.matrix(dist(D_X[,-1]))
  Kx = exp(-0.5 * dist_mat^2 / h_x^2)
  
  grad_sum = rep(0, p)
  
  # 3. Double Sum loop (Vectorized over j for speed)
  for(i in 1:n) {
    # --- Pre-calculate Term 2 constant for this i ---
    # [(1-hy)^(1-yi) - (1-hy)^yi]
    y_term_const = (1 - h_y)^(1 - D_y[i]) - (1 - h_y)^D_y[i]
    
    # --- Weight vectors for the j-sum (length n) ---
    # We want to calculate: Sum_j Kx_ij * pi_j(1-pi_j) * x_j
    # We use matrix multiplication: (1 x n) %*% (n x p) = (1 x p)
    weight_j = Kx[i, ] * pi_grad
    sum_xj_weighted = as.numeric(weight_j %*% D_X)
    
    # --- Term 1 Gradient ---
    # Part A (the x_i component): 0.5 * hy^2 * pi_i(1-pi_i) * x_i * [Sum_j Kx_ij * (2*pi_j - 1)]
    sum_Kx_pi_diff = sum(Kx[i, ] * pi_diff)
    grad_T1_A = (0.5 * h_y^2 * pi_grad[i] * sum_Kx_pi_diff) * D_X[i, ]
    
    # Part B (the x_j component): 0.5 * hy^2 * (2*pi_i - 1) * [Sum_j Kx_ij * pi_j(1-pi_j) * x_j]
    grad_T1_B = (0.5 * h_y^2 * pi_diff[i]) * sum_xj_weighted
    
    # --- Term 2 Gradient ---
    # hy * y_term_const * [Sum_j Kx_ij * pi_j(1-pi_j) * x_j]
    grad_T2 = (h_y * y_term_const) * sum_xj_weighted
    
    # Accumulate i-th contribution
    grad_sum = grad_sum + grad_T1_A + grad_T1_B - grad_T2
  }
  
  # 4. Final ADMM Gradient assembly
  # Note: rho and gamma should be defined in your environment
  value = (1/n^2) * grad_sum + gamma + rho * (theta - eta_new)
  
  return(as.numeric(value))
}

## D_X, D_y: data
## theta_old: initial value of coef. parameters, a vector
## obj_type: take two values: "F" and "R"
## gamma: Lagrangian multiplier in ADMM
## eta_new: eta in ADMM
## rate: learning rate
Adagrad_logistic = function(D_X, D_y, theta_old, obj_type, gamma, eta_new, h_y,h_x,rate = 0.1, maxIter = 500, tolerance = 1e-4)
{
	diff.adagrad = 1
	count.adagrad = 0
	G = rep(0, p)
	while(diff.adagrad > tolerance & count.adagrad <= maxIter)
	{
		#print(c(count.adagrad, diff.adagrad))
		temp5 = rep(0,p)
		if(obj_type == "R")
		{
			temp5 = g_R_logistic(D_X, D_y, theta_old, gamma, eta_new)
		}
		if(obj_type == "F")
		{
			temp5 = g_F_logistic(D_X, D_y, theta_old, gamma, eta_new,h_y,h_x)
		}
		G = G + temp5^2
		theta_new = theta_old - rate / sqrt(G + 1e-12) * temp5

		## stopping criteria
		diff.adagrad = mean(abs(theta_new - theta_old)) 
		theta_old = as.numeric(theta_new)
		count.adagrad = count.adagrad + 1
	}
	return(theta_old)
}


## ADMM for logistic regression in the context of MMD
## D_X, D_y: data
## lambda: tuning parameters, a scalar
## obj_type: take two values: "F" and "R"
## gamma: Lagrangian multiplier
## return: the estimate of theta by ADMM via data D_X and D_y
ADMM_MMD_logistic = function(D_X, D_y, lambda, obj_type, h_y, h_x, gamma = 0, maxIter = 200, tol = 1e-3)
{
	if(lambda < 0)	
	{  
		print("lambda cannot be negative")
		break
	}

	if(gamma == 0)
	{
		gamma = rep(0,p)
	}

	## compute initial value for coef. parameter
	fit1 = glmnet(D_X[,-1], D_y, family="binomial", alpha = 1)	
	theta_old = as.vector(coef(fit1, s = (cv.glmnet(D_X[,-1], D_y, family="binomial", nfolds = 5)$lambda.min)))

	eta_old = rep(0,p)
	diff = 1
	count = 0
	while(diff > tol & count <= maxIter)
	{
		#print(c(count, diff))

		## step1: update eta
		temp1 = theta_old + gamma / rho
		temp2 = abs(temp1) - lambda / rho
		temp2[temp2<0] = 0
		eta_new = sign(temp1) * temp2
		

		## step2: update theta using adagrad algorithm
		theta_new = Adagrad_logistic(D_X, D_y, theta_old, obj_type = obj_type, gamma, eta_new,h_y, h_x)


		## step 3: update gamma
		gamma = gamma + rho*(theta_new - eta_new)

		## stopping criteria
		diff1 = sqrt(mean((eta_new - eta_old)^2))
		diff2 = sqrt(mean((theta_old - eta_new)^2))
		diff = max(diff1, diff2)

		theta_old = theta_new
		eta_old = eta_new
		count = count + 1
	}
	return(theta_old)
}


 

## use cv to choose the optimal tuning parameter for logistic regression
## X: data matrix including intercept
## y: response data
## nfold: nfold cv
## obj_type: take two values: "F" and "R"
## return: the optimal tuning parameter
##         cv me for each tuning parameter
cv.ADMM_MMD_logistic = function(X, y, tuning_lambda, nfold, obj_type,h_y,h_x)
{
	cv.me = rep(0, length(tuning_lambda)) 		## record misclassification error for each tuning parameter
	for(k in 1:length(tuning_lambda))
	{
		cv.theta_hat = matrix(0, nrow=nfold, ncol=ncol(X))	## record estimate of theta for each fold
		for(i in 1:nfold)
		{
			index = which(cv.group == i)
			cv.validate.y = y[index]
			cv.validate.X = X[index,]
			cv.train.y = y[-index]
			cv.train.X = X[-index,]

			theta_temp = ADMM_MMD_logistic(cv.train.X, cv.train.y, tuning_lambda[k], obj_type = obj_type,h_y, h_x)
			theta_temp[abs(theta_temp)<0.1] = 0
			cv.theta_hat[i,] = theta_temp
			prob = 1 / (1 + exp(-cv.validate.X %*% theta_temp))
			est_label = as.numeric(ifelse(prob > 0.5, 1, 0))
			cv.me[k] = cv.me[k] + mean(abs(est_label - cv.validate.y))
		}
		## if all the estimates of theta except intercept are zeros, then for loop terminates.
		if(sum(cv.theta_hat[,-1] != 0) == 0)
		{
			break
		}
	}
	cv.me.trim = cv.me[1:k]				## discard cv.mse that is not computed due to termination of for loop
	opt.lambda = tuning_lambda[which.min(cv.me.trim)]
	return(list(opt.lambda = opt.lambda, cv.me = cv.me.trim))
}

