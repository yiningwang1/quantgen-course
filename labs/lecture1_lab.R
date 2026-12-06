## Lecture 1 lab: Hardy-Weinberg test and Fisher's decomposition
## Quantitative Genetics graduate short course (Y. Wang)
## Run line by line in R or RStudio.

## ==================================================================
## Lab: Hardy-Weinberg test and Fisher's decomposition in R
## ==================================================================
## 1. Hardy-Weinberg test (hypothetical Shorthorn coat-colour counts)
obs  <- c(red = 380, roan = 440, white = 180)
n    <- sum(obs)
p    <- unname((2 * obs["red"] + obs["roan"]) / (2 * n)); q <- 1 - p
expd <- n * c(p^2, 2 * p * q, q^2)
X2   <- sum((obs - expd)^2 / expd)
c(p = p, X2 = X2, P = pchisq(X2, df = 1, lower.tail = FALSE))

## 2. Fisher's decomposition at one locus (genotypes A2A2, A1A2, A1A1)
fisher1 <- function(a, d, p) {
  q <- 1 - p; f <- c(q^2, 2 * p * q, p^2); x <- 0:2; G <- c(-a, d, a)
  M     <- sum(f * G)                     # population mean
  alpha <- a + d * (q - p)                # average effect of substitution
  BV    <- alpha * (x - 2 * p)            # breeding values
  D     <- G - M - BV                     # dominance deviations
  c(M = M, alpha = alpha, VA = sum(f * BV^2), VD = sum(f * D^2),
    VA_formula = 2 * p * q * alpha^2, VD_formula = (2 * p * q * d)^2)
}
fisher1(a = 10, d = 4, p = 0.3)

## ==================================================================
## Lab (continued): alpha as a regression slope; variance across allele frequencies
## ==================================================================
## 3. alpha is a weighted least-squares slope
f <- c(0.49, 0.42, 0.09)
coef(lm(c(-10, 4, 10) ~ I(0:2), weights = f))

## 4. Variance components across allele frequencies (complete dominance)
pp <- seq(0, 1, by = 0.01)
V  <- t(sapply(pp, function(p) fisher1(a = 1, d = 1, p)[c("VA", "VD")]))
matplot(pp, V, type = "l", lty = 1:2, xlab = "p", ylab = "variance")
