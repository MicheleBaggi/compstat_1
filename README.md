# Monte Carlo estimate of the sup norm of a Gaussian random field

Project for the Computational Statistics course at Politecnico di Milano.

Let $`G`$ be a centered Gaussian random field on the unit square $`\Omega = (0,1)^2`$ with covariance kernel $`K(x, x')`$, and let $`\sigma^2 = \max_{x} K(x, x)`$. Starting from the Borell–TIS inequality, the assignment gives the bound

```math
\mathbb{E}\,\lVert G \rVert_\infty \le \sqrt{2\pi}\,\sigma .
```

The goal is to estimate $`\mathbb{E}\lVert G \rVert_\infty`$ numerically, check it against the bound, and reduce the variance of the estimator with a control variate. Two kernels are used:

```math
K_1(x, x') = e^{-15\lVert x - x' \rVert^2}, \qquad K_2(x, x') = e^{-\frac{1}{2}\lVert x - x' \rVert} .
```

Both have $`\sigma^2 = 1`$, so the bound is $`\sqrt{2\pi} \approx 2.5066`$ in both cases.

## What I did

1. **Discretization.** Structured triangular mesh with 40 intervals per side and P1 finite elements (1681 nodes).
2. **Karhunen–Loève expansion.** I discretized the covariance operator and solved the generalized eigenvalue problem with the mass matrix $`M`$, so that the eigenfunctions $`\psi_i`$ are orthonormal in $`L^2(\Omega)`$. Only the positive eigenvalues are kept (897 of 1681 for $`K_1`$).
3. **Sampling.** $`N = 1000`$ realizations $`G = \sum_i \sqrt{\lambda_i}\, \xi_i \psi_i`$ with $`\xi_i \sim \mathcal{N}(0,1)`$ i.i.d., and for each one $`X = \max \lvert G \rvert`$ over the mesh nodes.
4. **Monte Carlo.** Sample mean of $`X`$ and a one-sided 99% confidence interval $`(-\infty, a]`$ from the normal approximation.
5. **Control variate.** $`Q = \int_\Omega \lvert G \rvert^2 dx = g^\top M g`$, whose mean is known exactly: $`\mathbb{E}[Q] = \sum_i \lambda_i`$. The coefficient $`c = \mathrm{Cov}(X,Q)/\mathrm{Var}(Q)`$ is estimated on $`n_0 = 40`$ pilot samples, and the estimate of $`\mathbb{E}[X]`$ uses the other $`n_1 = 960`$.
6. The same steps for the second kernel.

## Results

| Kernel | MC estimate | MC 99% upper limit | CV estimate | CV 99% upper limit | Std reduction |
|---|---|---|---|---|---|
| $`K_1`$ (Gaussian) | 2.4947 | 2.5315 | 2.4957 | 2.5200 | 1.51x |
| $`K_2`$ (exponential) | 1.9315 | 1.9726 | 1.9524 | 1.9790 | 1.55x |

- For $`K_1`$ the estimate is just below $`\sqrt{2\pi} \approx 2.5066`$, and the upper limit of the interval is slightly above it, so the result is consistent with the bound.
- For $`K_2`$ the expected sup norm is clearly lower, around 1.93–1.95.
- The control variate reduces the standard deviation of the estimator by about 1.5 times for both kernels.

## Files

- `gaussian_process_energy_estimates.ipynb`: the whole solution
- `Assignments - Part 1-2.pdf`: the assignment

## Running it

The notebook was run on Google Colab. It needs FEniCS and [`dlroms`](https://github.com/NicolaRFranco/dlroms) for the mesh and the finite element matrices:

```bash
pip install --no-deps git+https://github.com/NicolaRFranco/dlroms.git
```

plus `numpy`, `scipy` and `matplotlib`.
