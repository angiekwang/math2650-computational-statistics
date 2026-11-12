#
#
#   MATH 2650: Computational Statistics
#   Lab 10
#   17 November 2026
# 
#   Third Lab Group 2
#
#

# install.packages("ISwR")
library(ISwR)

#### (2b.) Lung Cancer Rates: Gamma prior, Poisson likelihood ####
lung  <- ISwR::ewrates$lung
alpha <- beta <- 0.1
M     <- 20000 # Number of posterior samples

set.seed(1936)
gammapost <- rgamma(M, shape = alpha + sum(lung), rate = beta + length(lung)) 

hist(gammapost)

# 90% credible interval
a    <- 0.1
cred <- quantile(gammapost, c(a/2, 1-a/2))
cred

hist(gammapost, freq = FALSE)
abline(v = cred, col = "blue", lwd = 2)

summary(gammapost)
sd(gammapost)

#### (3.) Light Speed: Normal prior & likelihood ####
M    <- 20000
z    <- scale(morley$Speed, center = FALSE, scale = sd(morley$Speed))
n    <- length(z)
d    <- 10.02398 # Speed of light
e1 <- 0.01
e2 <- 100 # Two variances to compare

##### (3i.) Normal prior with small variance (informative) #####
postmean1 <- (sum(z) + d/e1) / (n + 1/e1) # Posterior derived analytically
postvar1 <- (n + 1/e1)^-1

set.seed(299792)
normpost1 <- rnorm(M, mean = postmean1, sd = sqrt(postvar1))

# 99% credible interval
a    <- 0.01
cred1 <- quantile(normpost1, c(a/2, 1-a/2))
cred1

hist(normpost1, freq = FALSE)
abline(v = cred1, col = "blue", lwd = 2)

##### (3ii.) Normal prior with large variance (uninformative) #####
postmean2 <- (sum(z) + d/e2) / (n + 1/e2) # Posterior derived analytically
postvar2 <- (n + 1/e2)^-1

set.seed(299792)
normpost2 <- rnorm(M, mean = postmean2, sd = sqrt(postvar2))

# 99% credible interval
a    <- 0.01
cred2 <- quantile(normpost2, c(a/2, 1-a/2))
cred2

hist(normpost2, freq = FALSE)
abline(v = cred2, col = "blue", lwd = 2)

# Compare posteriors
summary(normpost1)
sd(normpost1)

summary(normpost2)
sd(normpost2)

# The posterior obtained from the prior with the smaller variance has a mean 
# closer to the center of the prior (d = speed of light). The posterior from the prior
# with smaller variance also has a lower variance compared to the second posterior we 
# estimated (that came from the prior with variance of 100). 

# Though both priors have the same mean and come from the same class (normal), 
# the prior with the smaller variance is more informative because it is more 
# narrowly centered on what we know as the true "population" speed of light.
