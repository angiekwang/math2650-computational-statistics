#
#
#   MATH 2650: Computational Statistics
#   Lab 11
#   01 December 2026
# 
#   Third Lab Group 2
#
#

# install.packages("MASS")
library(MASS)
# install.packages("MCMCpack")
library(MCMCpack)

#### (1.) Astronomical Study Data ####

##### (1a.) Posterior samples #####
v      <- MASS::galaxies/1000
n      <- length(v)
M      <- 20000
mu_a   <- tau_a <- vector('numeric', length = M)
A      <- B <- 1 # Inv gamma parameters for tau
mu0    <- 0 # Normal parameters for mu
sigma0 <- 100 

# Initialize mu and tau
mu_a[1]  <- mean(v)
tau_a[1] <- var(v)

set.seed(23)
for(i in 2:M){
  
  mean_num <- (n*mean(v))/tau_a[i-1] + mu0/sigma0
  mean_den <- (n/tau_a[i-1]) + (1/sigma0)
  var      <- ((n/tau_a[i-1]) + (1/sigma0))^(-1)
  
  tau_a[i]   <- rinvgamma(1, A + n/2, B + 0.5*sum((v-mu_a[i-1])^2))
  mu_a[i]    <- rnorm(1, mean_num/mean_den, sqrt(var))
                      
}

tau_ar <- tau_a[-c(1:(M/2))]
mu_ar  <- mu_a[-c(1:(M/2))]

# Plots for mu
par(mfrow = c(2,2))

plot(1:(M/2), mu_ar, type = 'l', xlab = 'M/2', ylab = expression(mu),
     main = expression(paste('(1a) Trace Plot for ', mu, sep = '')))
plot(1:(M/2), cumsum(mu_ar)/1:(M/2), type = 'l', xlab = 'M/2', ylab = expression(mu),
     main = expression(paste('(1a) Running Mean Plot for ', mu, sep = '')))

# Plots for tau
plot(1:(M/2), tau_ar, type = 'l', xlab = 'M/2', ylab = expression(tau),
     main = expression(paste('(1a) Trace Plot for ', tau, sep = '')))
plot(1:(M/2), cumsum(tau_ar)/1:(M/2), type = 'l', xlab = 'M/2', ylab = expression(tau),
     main = expression(paste('(1a) Running Mean Plot for ', tau, sep = '')))



# The trace plots for mu and tau both look like random, uniform scatter. 
# Both running mean plots also stabilize, so we can say that our samples have converged. 


##### (1b.) Change variance of mu prior #####
mu_b     <- tau_b <- vector('numeric', length = M)
sigma0 <- 1 # Change variance parameter for mu

# Initialize mu and tau
mu_b[1]  <- mean(v)
tau_b[1] <- var(v)

set.seed(23)
for(i in 2:M){
  
  mean_num <- (n*mean(v))/tau_b[i-1] + mu0/sigma0
  mean_den <- (n/tau_b[i-1]) + (1/sigma0)
  var      <- ((n/tau_b[i-1]) + (1/sigma0))^(-1)
  
  tau_b[i]   <- rinvgamma(1, A + n/2, B + 0.5*sum((v-mu_b[i-1])^2))
  mu_b[i]    <- rnorm(1, mean_num/mean_den, sqrt(var))
  
}

# Burn in
tau_br <- tau_b[-c(1:(M/2))]
mu_br  <- mu_b[-c(1:(M/2))]

# Plots for mu
par(mfrow = c(2,2))

plot(1:(M/2), mu_br, type = 'l', xlab = 'M/2', ylab = expression(mu),
     main = expression(paste('(1b) Trace Plot for ', mu, sep = '')))
plot(1:(M/2), cumsum(mu_br)/1:(M/2), type = 'l', xlab = 'M/2', ylab = expression(mu),
     main = expression(paste('(1b) Running Mean Plot for ', mu, sep = '')))

# Plots for tau
plot(1:(M/2), tau_br, type = 'l', xlab = 'M/2', ylab = expression(tau),
     main = expression(paste('(1b) Trace Plot for ', tau, sep = '')))
plot(1:(M/2), cumsum(tau_br)/1:(M/2), type = 'l', xlab = 'M/2', ylab = expression(tau),
     main = expression(paste('(1b) Running Mean Plot for ', tau, sep = '')))

# Like part (a), the trace plots for mu and tau both look like random, uniform fluctuations. 
# Both running mean plots also stabilize, so we can say that our samples have converged. 
# However, the values to which the samples converge to are different for part (a) and (b).


##### (1c.) Posterior summaries of mu #####
par(mfrow = c(1,2))

# N(0,100) Prior from part (a)
cred_a <- quantile(mu_ar, probs = c(0.05, 0.95)) # 90% credible interval
cred_a
quantile(mu_ar, 0.5)

hist(mu_ar, freq = FALSE, 
     main = expression(paste('(1a) Posterior distribution for ', mu, sep = ''))) 
abline(v = cred_a, col = "blue", lwd = 2)

# N(0,1) Prior from part (b)
cred_b <- quantile(mu_br, probs = c(0.05, 0.95)) # 90% credible interval
cred_b
quantile(mu_br, 0.5)

hist(mu_br, freq = FALSE, 
     main = expression(paste('(1b) Posterior distribution for ', mu, sep = ''))) 
abline(v = cred_b, col = "blue", lwd = 2)


# The 90% credible intervals for the posterior distributions of mu under the two different priors
# do not overlap. It follows that there is a large difference between the medians. 
# The posterior distributions are very different because of the large difference in 
# informativeness of the priors. The prior from part (a) with a variance of 100 is much less
# informative than the prior from part (b) with a variance of 1. We would likely trust the 
# results from (a), using the less informative prior, since the posterior distribution will
# incorporate more information from the actual data. 


#### (2.) Livestock Depredations Data ####
library(carData)

##### (2a.) #####
w <- carData::Depredations$number
n <- length(w)

set.seed(1989)
lambda_a  <- rgamma(M, 1 + sum(w), n + 1)

lambda_ar <- lambda_a[-c(1:(M/2))]

cred_2a    <- quantile(lambda_ar, probs = c(0.025, 0.975)) # 95% credible interval
cred_2a
quantile(lambda_ar, 0.5) # Median

par(mfrow = c(1,2))
hist(lambda_ar, freq = FALSE, 
     main = expression(paste('(2a) Posterior distribution for ', lambda, sep = ''))) 
abline(v = cred_2a, col = "blue", lwd = 2)

##### (2b.) Hierarchical Model #####
lambda_b    <- theta_b <- vector('numeric', length = M)
lambda_b[1] <- theta_b[1] <- 1 # Initialize

set.seed(1989)
for(i in 2:M){
  lambda_b[i] <- rgamma(1, sum(w) + 1, n + theta_b[i-1])
  theta_b[i]  <- rgamma(1, 2, lambda_b[i-1] + 1)
}

lambda_br <- lambda_b[-c(1:(M/2))]
theta_br  <- theta_b[-c(1:(M/2))]

# Posterior plot for lambda
cred2b_lambda <- quantile(lambda_br, probs = c(0.025, 0.975)) # 95% credible interval
cred2b_lambda
quantile(lambda_br, 0.5) # Median

hist(lambda_br, freq = FALSE, 
     main = expression(paste('(2b) Posterior distribution for ', lambda, sep = ''))) 
abline(v = cred2b_lambda, col = "blue", lwd = 2)

# Plots for lambda
par(mfrow = c(2,2))

plot(1:(M/2), lambda_br, type = 'l', xlab = 'M/2', ylab = expression(lambda),
     main = expression(paste('(2b) Trace Plot for ', lambda, sep = '')))
plot(1:(M/2), cumsum(lambda_br)/1:(M/2), type = 'l', xlab = 'M/2', ylab = expression(lambda),
     main = expression(paste('(2b) Running Mean Plot for ', lambda, sep = '')))

# Plots for theta
plot(1:(M/2), theta_br, type = 'l', xlab = 'M/2', ylab = expression(theta),
     main = expression(paste('(2b) Trace Plot for ', theta, sep = '')))
plot(1:(M/2), cumsum(theta_br)/1:(M/2), type = 'l', xlab = 'M/2', ylab = expression(theta),
     main = expression(paste('(2b) Running Mean Plot for ', theta, sep = '')))


# The trace plots for lambda and theta show even and random fluctuations about a stable value, 
# and both running mean plots show stabilization. 
# The 95% credible intervals of lambda for part (a) and (b) overlap, and 
# the medians from both posterior distributions are very similar. Histograms of the 
# posterior distributions follow a similar shape. Overall, the hierarchical Bayes
# approach only marginally changed our posterior estimates. 

