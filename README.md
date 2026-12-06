# Gibbs sampler for a bivariate normal

Implementation accompanying Casella & George, "Explaining the Gibbs Sampler," *The American Statistician* (1992).

## What we wanted

To see the Gibbs sampler working in practice on a case where the answer is known. We sample from a standard bivariate normal with correlation rho, where each full conditional is easy to draw from:

- X | Y = y ~ N(rho * y, 1 - rho^2)
- Y | X = x ~ N(rho * x, 1 - rho^2)

The sampler alternates between these two draws. Because the true distribution is known, we can check the output against it, and we can see how the correlation affects how quickly the chain mixes.

## Setup

- 20,000 iterations, first 1,000 discarded as burn-in
- Deliberately bad starting point (10, 10), far from the mode
- Two cases: rho = 0.5 and rho = 0.99
- Fixed random seed, so results are reproducible

## What we got

| | rho = 0.5 | rho = 0.99 |
|---|---|---|
| Sample means (true 0, 0) | 0.009, 0.005 | 0.051, 0.051 |
| Sample variances (true 1, 1) | 1.008, 0.995 | 1.082, 1.081 |
| Sample correlation | 0.494 | 0.991 |
| Lag-1 autocorrelation of x | 0.255 | 0.981 |
| Theory: rho^2 | 0.250 | 0.980 |
| Effective sample size of x (out of 19,000) | about 9,800 | about 170 |

![Results](gibbs_results.png)

## Takeaways

- For rho = 0.5 the sampler recovers the true distribution well, and the draws are only mildly correlated.
- For rho = 0.99 the correlation is recovered, but the variance estimate is noticeably off and the chain mixes very slowly: it can only move along the coordinate axes, so it takes tiny steps along the narrow diagonal ridge. The effective sample size drops by roughly a factor of 100.
- The lag-1 autocorrelation of x matches rho^2. This follows from substituting one conditional into the other, which shows the x-chain is an AR(1) process with coefficient rho^2.

## Run it
