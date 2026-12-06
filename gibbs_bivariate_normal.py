import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def gibbs(rho, n=20000, x0=10.0, y0=10.0, seed=0):
    """Gibbs sampler for a standard bivariate normal with correlation rho.
    Full conditionals: X|Y=y ~ N(rho*y, 1-rho^2), Y|X=x ~ N(rho*x, 1-rho^2)."""
    rng = np.random.default_rng(seed)
    s = np.sqrt(1 - rho**2)
    x, y = x0, y0
    out = np.empty((n, 2))
    for i in range(n):
        x = rng.normal(rho * y, s)
        y = rng.normal(rho * x, s)
        out[i] = x, y
    return out

def acf(v, lag):
    v = v - v.mean()
    return np.dot(v[:-lag], v[lag:]) / np.dot(v, v)

def ess(v, maxlag=2000):
    # crude effective sample size: n / (1 + 2*sum of positive-lag autocorrelations until first negative)
    s = 0.0
    for k in range(1, maxlag):
        r = acf(v, k)
        if r < 0:
            break
        s += r
    return len(v) / (1 + 2 * s)

burn = 1000
fig, axes = plt.subplots(2, 2, figsize=(11, 7))
for j, rho in enumerate((0.5, 0.99)):
    s = gibbs(rho)
    t = s[burn:]
    print(f"rho={rho}")
    print("  means      :", np.round(t.mean(0), 3), "(true 0, 0)")
    print("  variances  :", np.round(t.var(0), 3), "(true 1, 1)")
    print("  correlation:", round(np.corrcoef(t.T)[0, 1], 3), f"(true {rho})")
    print("  lag-1 acf of X:", round(acf(t[:, 0], 1), 3), f"(theory rho^2 = {rho**2:.4f})")
    print("  effective sample size of X:", round(ess(t[:, 0])), "out of", len(t))
    axes[0, j].plot(s[:300, 0], s[:300, 1], "-o", ms=2, lw=0.5)
    axes[0, j].set_title(f"First 300 Gibbs steps, rho={rho}")
    axes[0, j].set_xlabel("x"); axes[0, j].set_ylabel("y")
    axes[1, j].plot(t[:500, 0], lw=0.7)
    axes[1, j].set_title(f"Trace of x (after burn-in), rho={rho}")
    axes[1, j].set_xlabel("iteration"); axes[1, j].set_ylabel("x")
plt.tight_layout()
plt.savefig("gibbs_results.png", dpi=150)
