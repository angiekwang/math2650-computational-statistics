#
#
#   MATH 2650: Computational Statistics
#   Lab 12
#   08 December 2026
# 
#   Third Lab Group 2
#
#

# install.packages("MCMCpack")
library(MCMCpack)
# install.packages('mvnfast')
library(mvnfast)
# install.packages("MASS")
library(MASS)

#### (1.) Air Quality Data ####
B <- 20000
set.seed(1815)

##### (1a.) Ozone ~ Temp #####
aq_clean  <- airquality[complete.cases(airquality),]
Y         <- aq_clean$Ozone
X         <- model.matrix(Ozone ~ Temp, data = aq_clean)
n         <- length(Y)
betas     <- matrix(NA, nrow = B, ncol = 2)
sigmasq   <- vector('numeric', length = B)
alpha     <- 0.05

# Compute matrices
XtX       <- crossprod(X,X)
XtY       <- crossprod(X,Y)
XtX_inv   <- solve(XtX)
beta_hat  <- XtX_inv%*%XtY

# Initialize
betas[1,]  <- beta_hat 
sigmasq[1] <- var(Y)

for(i in 2:B){
  
  sse_i    <- sum(crossprod(Y - X%*%betas[i-1,], Y - X%*%betas[i-1,]))
  sigmasq[i] <- rinvgamma(1, n/2, (1/2)*sse_i)
  
  betas[i,] <- rmvn(1, beta_hat, sigmasq[i-1]*XtX_inv)
  
}

betasr   <- betas[-c(1:(B/2)),]
sigmasqr  <- sigmasq[-c(1:(B/2))]

coef(lm(Ozone ~ Temp, data = aq_clean))
apply(betasr, 2, quantile, probs = c(0.5, alpha/2, 1-(alpha/2)))
quantile(sqrt(sigmasqr), probs = c(0.5, alpha/2, 1-(alpha/2)))

hist(betasr[,1], xlab = expression(betas[0]), freq = FALSE, main = expression(paste('Posterior of ', betas[0], sep = '')))
hist(betasr[,2], xlab = expression(betas[1]), freq = FALSE, main = expression(paste('Posterior of ', betas[1], sep = '')))
hist(sqrt(sigmasqr), xlab = expression(sqrt(sigmasq)), freq = FALSE, main = expression(paste('Posterior of ', sqrt(sigmasq), sep = '')))


plot(1:(B/2), betasr[,1], type = 'l', xlab = 'B', ylab = expression(betas[0]),
     main = expression(paste('Trace Plot for ', betas[0], sep = '')))
plot(1:(B/2), cumsum(betasr[,1])/1:(B/2), type = 'l', xlab = 'B', ylab = expression(betas[0]),
     main = expression(paste('Running Mean Plot for ', betas[0], sep = '')))

plot(1:(B/2), betasr[,2], type = 'l', xlab = 'B', ylab = expression(betas[1]),
     main = expression(paste('Trace Plot for ', betas[1], sep = '')))
plot(1:(B/2), cumsum(betasr[,2])/1:(B/2), type = 'l', xlab = 'B', ylab = expression(betas[1]),
     main = expression(paste('Running Mean Plot for ', betas[1], sep = '')))

plot(1:(B/2), sigmasqr, type = 'l', xlab = 'B', ylab = expression(sigmasq),
     main = expression(paste('Trace Plot for ', sigmasq, sep = '')))
plot(1:(B/2), cumsum(sigmasqr)/1:(B/2), type = 'l', xlab = 'B', ylab = expression(sigmasq),
     main = expression(paste('Running Mean Plot for ', sigmasq, sep = '')))

##### (1b.) Ozone ~ Solar.R #####
aq_clean  <- airquality[complete.cases(airquality),]
Y         <- aq_clean$Ozone
X         <- model.matrix(Ozone ~ Solar.R, data = aq_clean)
n         <- length(Y)
betas     <- matrix(NA, nrow = B, ncol = 2)
sigmasq   <- vector('numeric', length = B)
alpha     <- 0.05

# Compute matrices
XtX       <- crossprod(X,X)
XtY       <- crossprod(X,Y)
XtX_inv   <- solve(XtX)
beta_hat  <- XtX_inv%*%XtY

# Initialize
betas[1,]  <- beta_hat 
sigmasq[1] <- var(Y)

set.seed(1815)
for(i in 2:B){
  
  sse_i    <- sum(crossprod(Y - X%*%betas[i-1,], Y - X%*%betas[i-1,]))
  sigmasq[i] <- rinvgamma(1, n/2, (1/2)*sse_i)
  
  betas[i,] <- rmvn(1, beta_hat, sigmasq[i-1]*XtX_inv)
  
}

betasr   <- betas[-c(1:(B/2)),]
sigmasqr  <- sigmasq[-c(1:(B/2))]

coef(lm(Ozone ~ Solar.R, data = aq_clean))
apply(betasr, 2, quantile, probs = c(0.5, alpha/2, 1-(alpha/2)))
quantile(sqrt(sigmasqr), probs = c(0.5, alpha/2, 1-(alpha/2)))

hist(betasr[,1], xlab = expression(betas[0]), freq = FALSE, main = expression(paste('Posterior of ', betas[0], sep = '')))
hist(betasr[,2], xlab = expression(betas[1]), freq = FALSE, main = expression(paste('Posterior of ', betas[1], sep = '')))
hist(sqrt(sigmasqr), xlab = expression(sqrt(sigmasq)), freq = FALSE, main = expression(paste('Posterior of ', sqrt(sigmasq), sep = '')))


plot(1:(B/2), betasr[,1], type = 'l', xlab = 'B', ylab = expression(betas[0]),
     main = expression(paste('Trace Plot for ', betas[0], sep = '')))
plot(1:(B/2), cumsum(betasr[,1])/1:(B/2), type = 'l', xlab = 'B', ylab = expression(betas[0]),
     main = expression(paste('Running Mean Plot for ', betas[0], sep = '')))

plot(1:(B/2), betasr[,2], type = 'l', xlab = 'B', ylab = expression(betas[1]),
     main = expression(paste('Trace Plot for ', betas[1], sep = '')))
plot(1:(B/2), cumsum(betasr[,2])/1:(B/2), type = 'l', xlab = 'B', ylab = expression(betas[1]),
     main = expression(paste('Running Mean Plot for ', betas[1], sep = '')))

plot(1:(B/2), sigmasqr, type = 'l', xlab = 'B', ylab = expression(sigmasq),
     main = expression(paste('Trace Plot for ', sigmasq, sep = '')))
plot(1:(B/2), cumsum(sigmasqr)/1:(B/2), type = 'l', xlab = 'B', ylab = expression(sigmasq),
     main = expression(paste('Running Mean Plot for ', sigmasq, sep = '')))


##### (1c.) Ozone ~ Wind #####
aq_clean  <- airquality[complete.cases(airquality),]
Y         <- aq_clean$Ozone
X         <- model.matrix(Ozone ~ Wind, data = aq_clean)
n         <- length(Y)

M         <- 20000
beta      <- matrix(NA, nrow = M, ncol = 2)
theta     <- vector('numeric', length = M)
alpha     <- 0.05

# pre-define matrices 
XtX       <- crossprod(X,X)
XtY       <- crossprod(X,Y)
XtX_inv   <- solve(XtX)
beta_hat  <- XtX_inv%*%XtY

# initial chains
beta[1,]  <- beta_hat # c(0,0)
theta[1]  <- var(Y)

set.seed(1815)
for(m in 2:M){
  # sample theta 
  sse_m     <- sum(crossprod(Y - X%*%beta[m-1,], Y - X%*%beta[m-1,]))
  theta[m]  <- rinvgamma(1, n/2, (1/2)*sse_m)
  
  # sample beta 
  beta_cov  <- theta[m-1]*XtX_inv
  beta[m,]  <- rmvn(1, beta_hat, beta_cov)
  
}

betar   <- beta[-c(1:(M/2)),]
thetar  <- theta[-c(1:(M/2))]

coef(lm(Ozone ~ Wind, data = airquality))
apply(betar, 2, quantile, probs = c(0.5, alpha/2, 1-(alpha/2)))
quantile(sqrt(thetar), probs = c(0.5, alpha/2, 1-(alpha/2)))

hist(betar[,1], xlab = expression(beta[0]), freq = FALSE, main = expression(paste('Posterior of ', beta[0], sep = '')))
hist(betar[,2], xlab = expression(beta[1]), freq = FALSE, main = expression(paste('Posterior of ', beta[1], sep = '')))
hist(sqrt(thetar), xlab = expression(sqrt(theta)), freq = FALSE, main = expression(paste('Posterior of ', sqrt(theta), sep = '')))


plot(1:(M/2), betar[,1], type = 'l', xlab = 'm', ylab = expression(beta[0]),
     main = expression(paste('Trace Plot for ', beta[0], sep = '')))
plot(1:(M/2), cumsum(betar[,1])/1:(M/2), type = 'l', xlab = 'm', ylab = expression(beta[0]),
     main = expression(paste('Running Mean Plot for ', beta[0], sep = '')))

plot(1:(M/2), betar[,2], type = 'l', xlab = 'm', ylab = expression(beta[1]),
     main = expression(paste('Trace Plot for ', beta[1], sep = '')))
plot(1:(M/2), cumsum(betar[,2])/1:(M/2), type = 'l', xlab = 'm', ylab = expression(beta[1]),
     main = expression(paste('Running Mean Plot for ', beta[1], sep = '')))

plot(1:(M/2), thetar, type = 'l', xlab = 'm', ylab = expression(theta),
     main = expression(paste('Trace Plot for ', theta, sep = '')))
plot(1:(M/2), cumsum(thetar)/1:(M/2), type = 'l', xlab = 'm', ylab = expression(theta),
     main = expression(paste('Running Mean Plot for ', theta, sep = '')))

#### (2.) Galaxies Data ####
# install.packages("MASS")
library(MASS)

max_iter <- 20 # max iterations
X        <- galaxies/1000
tol      <- 1e-5
n        <- length(X)
tau1     <- tau2 <- mu1 <- mu2 <- theta1 <- theta2 <- vector('numeric', length = max_iter+1)

# Starting values
tau1[1]   <- tau2[1] <- 0.5
theta1[1] <- theta2[1] <- 25
mu1[1]    <- 7.5
mu2[1]    <- 22.5
delta     <- 1
j         <- 2
iter      <- vector('numeric')
iter[1]   <- 1

#### (2a.) EM Algorithm ####

while(delta > tol){
  
  # E-step
  num1 <- tau1[j-1]*dnorm(X, mean = mu1[j-1], sd = sqrt(theta1[j-1]))
  num2 <- tau2[j-1]*dnorm(X, mean = mu2[j-1], sd = sqrt(theta2[j-1]))
  den  <- num1 + num2
  
  # For k = 1
  T1   <- num1/den
  T2   <- num2/den
  
  # Update parameters
  tau1[j]   <- (1/n)*sum(T1)
  tau2[j]   <- (1/n)*sum(T2)
  
  mu1[j]    <- sum(T1*X)/sum(T1)
  mu2[j]    <- sum(T2*X)/sum(T2)
  
  theta1[j] <- sum(T1*(X-mu1[j])^2)/sum(T1)
  theta2[j] <- sum(T2*(X-mu2[j])^2)/sum(T2)
       

  if(j == max_iter){
    print("Reached maximum iterations.")
    break
  }
  
  delta  <- abs(mu1[j]-mu1[j-1]) + abs(mu2[j]-mu2[j-1]) +
          abs(theta1[j]-theta1[j-1]) + abs(theta2[j]-theta2[j-1]) +
          abs(tau1[j]-tau1[j-1]) + abs(tau2[j]-tau2[j-1])
  
  n_iter  <- j
  iter[j] <- j
  j       <- j + 1
}

# Trim vectors 
mu1     <- mu1[1:n_iter]
mu2     <- mu2[1:n_iter]
tau1    <- tau1[1:n_iter]
tau2    <- tau2[1:n_iter]
theta1  <- theta1[1:n_iter]
theta2  <- theta2[1:n_iter]

results <- cbind(mu1, mu2, tau1, tau2, theta1, theta2)
results[n_iter,] # Results

par(mfrow = c(2, 3))
plot(iter, mu1, type = "b", main = expression(paste("Estimates for ", mu[1])), xlab = "Iteration", ylab = expression(mu[1]))
plot(iter, theta1, type = "b", main = expression(paste("Estimates for ", theta[1])), xlab = "Iteration", ylab = expression(theta[1]))
plot(iter, tau1, type = "b", main = expression(paste("Estimates for ", tau[1])), xlab = "Iteration", ylab = expression(tau[1]))

plot(iter, mu2, type = "b", main = expression(paste("Estimates for ", mu[2])), xlab = "Iteration", ylab = expression(mu[2]))
plot(iter, theta2, type = "b", main = expression(paste("Estimates for ", theta[2])), xlab = "Iteration", ylab = expression(theta[2]))
plot(iter, tau2, type = "b", main = expression(paste("Estimates for ", tau[2])), xlab = "Iteration", ylab = expression(tau[2]))

#### (2b.) EM Grouping ####

# Recompute T1 using most recent estimates of parameters
num1  <- tau1[n_iter] * dnorm(X, mean = mu1[n_iter], sd = sqrt(theta1[n_iter]))
num2  <- tau2[n_iter] * dnorm(X, mean = mu2[n_iter], sd = sqrt(theta2[n_iter]))

T1    <- num1 / (num1 + num2) # Probability an estimate is group 1

group <- ifelse(T1 > 0.5, 1, 2)
X_new <- cbind(X, group)
X_new # Data with estimated grouping variable