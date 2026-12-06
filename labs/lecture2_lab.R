## Lecture 2 labs: drift, selection, and coancestry
## Quantitative Genetics graduate short course (Y. Wang)
## Lab 3 uses MASS::fractions (MASS ships with R).

## ==================================================================
## Lab 1: drift and selection in R
## ==================================================================
## 1. Wright-Fisher drift (function from last year's course)
wright_fisher <- function(N = 1000, A1 = 100, t = 1000) {
  p <- A1 / (2 * N)
  freq <- numeric(t)
  for (i in 1:t) {
    A1 <- rbinom(1, 2 * N, p)       # sample 2N alleles from a binomial
    p  <- A1 / (2 * N)
    freq[i] <- p
  }
  freq
}
set.seed(12347)
N <- 20; A1 <- 20; t <- 50          # p0 = 0.5
plot(wright_fisher(N, A1, t), type = "l", ylim = c(0, 1), col = 3,
     xlab = "Generations", ylab = expression(p(A[1])))
for (u in 1:20) lines(wright_fisher(N, A1, t), col = sample(colors(), 1))

## check the theory: variance among lines after t generations = p0 q0 F_t
pt <- replicate(5000, wright_fisher(N = 20, A1 = 20, t = 30)[30])
c(simulated = var(pt), theory = 0.25 * (1 - (1 - 1/40)^30))

## ==================================================================
## Lab 1 (continued): deterministic selection
## ==================================================================
## 2. Deterministic selection: w = fitnesses of (A1A1, A1A2, A2A2), p = freq(A1)
select <- function(w, p0 = 0.01, T = 500) {
  p <- numeric(T + 1); p[1] <- p0
  for (t in 1:T) {
    q <- 1 - p[t]; wbar <- p[t]^2 * w[1] + 2 * p[t] * q * w[2] + q^2 * w[3]
    p[t + 1] <- (p[t]^2 * w[1] + p[t] * q * w[2]) / wbar
  }
  p
}
s <- 0.2
P <- cbind(dominant  = select(c(1, 1, 1 - s)),
           additive  = select(c(1, 1 - s/2, 1 - s)),
           recessive = select(c(1, 1 - s, 1 - s)))
matplot(0:500, P, type = "l", lty = 1:3, xlab = "generation", ylab = "p")
apply(P, 2, function(x) which(x > 0.5)[1] - 1)    # generations to reach p = 0.5

## overdominance: approach to the stable equilibrium p = s2/(s1 + s2)
od <- select(c(1 - 0.1, 1, 1 - 0.2), p0 = 0.05, T = 200); tail(od, 1)   # -> 2/3

## ==================================================================
## Lab 2: selection meets drift
## ==================================================================
## Fixation probability of a single new favourable mutant.
## Fitnesses (A1A1, A1A2, A2A2) = (1 + 2s, 1 + s, 1): carriers have advantage s.
fixprob <- function(N, s, reps = 20000, T = 3000) {
  p <- rep(1 / (2 * N), reps)                                   # one copy in each line
  for (t in 1:T) {
    wbar  <- p^2 * (1 + 2 * s) + 2 * p * (1 - p) * (1 + s) + (1 - p)^2
    pstar <- (p^2 * (1 + 2 * s) + p * (1 - p) * (1 + s)) / wbar  # selection
    p     <- rbinom(reps, 2 * N, pstar) / (2 * N)                # then drift
  }
  mean(p == 1)
}
set.seed(2)
fixprob(N = 500, s = 0.02)     # Haldane: about 2s = 0.04
fixprob(N = 500, s = 0)        # neutral: 1/(2N) = 0.001

## ==================================================================
## Lab 3: coancestry, A, F and r for the worked pedigree
## ==================================================================
## Pedigree: parents must precede offspring; parents given as row numbers, 0 = unknown
ped <- data.frame(id   = c("A", "B", "E", "C", "D", "X", "Y"),
                  sire = c(0, 0, 0, 1, 1, 4, 4),     # C, D <- A;  X, Y <- C
                  dam  = c(0, 0, 0, 2, 2, 5, 3))     # C, D <- B;  X <- D;  Y <- E

tabularA <- function(ped) {                          # Henderson's tabular rules
  n <- nrow(ped); A <- matrix(0, n, n)
  for (i in seq_len(n)) {
    s <- ped$sire[i]; d <- ped$dam[i]
    A[i, i] <- 1 + if (s > 0 && d > 0) 0.5 * A[s, d] else 0      # a_ii = 1 + F_i
    if (i > 1) for (j in 1:(i - 1))
      A[j, i] <- A[i, j] <- 0.5 * ((if (s > 0) A[j, s] else 0) +
                                   (if (d > 0) A[j, d] else 0))  # a_ij = (a_js + a_jd)/2
  }
  dimnames(A) <- list(ped$id, ped$id); A
}

A <- tabularA(ped)
f <- A / 2;           MASS::fractions(f)    # coancestry: f_XY = 3/16, f_XX = 5/8
F <- diag(A) - 1;     F                     # inbreeding: F_X = 0.25
r <- cov2cor(A);      round(r, 3)           # Wright's r: r_XY = 0.335, r_XC = 0.671
A["X", "Y"] / A["X", "X"]; A["X", "Y"] / A["Y", "Y"]   # the two regressions
