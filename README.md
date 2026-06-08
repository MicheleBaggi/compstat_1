# Computational Statistics — Assessing energy estimates for Gaussian processes

## Assignment description

Let $\Omega \subset \mathbb{R}^d$ be a bounded domain and let $G$ be a centered Gaussian process defined over $\Omega$ with covariance kernel $K = K(\mathbf{x}, \mathbf{x}')$. Define

$$\sigma^2 := \max_{\mathbf{x} \in \Omega} K(\mathbf{x}, \mathbf{x}).$$

The **Borell–TIS inequality** states that

$$\mathbb{P}\!\left(\|G\|_\infty > z + \mathbb{E}\|G\|_\infty\right) \leq \exp\!\left(-\frac{z^2}{2\sigma^2}\right),$$

from which one can derive the upper bound

$$\mathbb{E}\|G\|_\infty \leq \sqrt{2\pi}\,\sigma.$$

The goal of this exercise is to estimate $\mathbb{E}\|G\|_\infty$ numerically and assess how tight this bound is in practice.

### Setup

The domain is the **unit square** $\Omega = (0,1)^2$, discretized with a structured triangular FE mesh of stepsize $h = \sqrt{2}/40$ (40 intervals per edge). The Gaussian process is represented via its **Karhunen–Loève (KKL) expansion**, computed by solving the generalized eigenvalue problem

$$M K \psi_i = \lambda_i M \psi_i,$$

where $M$ is the FE mass matrix and $K_{ij} = k(\|\mathbf{x}_i - \mathbf{x}_j\|)$ is the kernel matrix assembled with quadrature.

### Tasks

**a)** With kernel $K(\mathbf{x}, \mathbf{x}') = e^{-15\|\mathbf{x}-\mathbf{x}'\|^2}$ (so $\sigma^2 = 1$), sample $N = 1000$ independent realizations of $G$ via the KKL expansion and estimate $\mathbb{E}[X]$ where $X = \|G\|_\infty$.

**b)** Build a **one-sided confidence interval** $(-\infty, a]$ at level $\alpha = 99\%$ for the estimate from (a). Verify consistency with the theoretical bound $\sqrt{2\pi}\,\sigma \approx 2.507$.

**c)** Apply **control variates** to reduce estimator variance. The control variate is

$$Q := \int_\Omega |G(\mathbf{x})|^2 \, d\mathbf{x} = \mathbf{g}^\top M \mathbf{g}, \qquad \mathbb{E}[Q] = \sum_{i=1}^{\infty} \lambda_i,$$

estimated on $n_0 = 40$ pilot samples; the remaining $n_1 = N - n_0$ samples are used for the final estimate.

**d)** Repeat (a)–(c) with the slower-decaying kernel $K(\mathbf{x}, \mathbf{x}') = e^{-\frac{1}{2}\|\mathbf{x}-\mathbf{x}'\|}$.

## Results summary

| Kernel | MC estimate | MC CI upper bound | CV estimate | CV CI upper bound | Theoretical bound |
|---|---|---|---|---|---|
| $e^{-15r^2}$ | 2.4947 | 2.5315 | 2.4957 | 2.5200 | 2.5066 |
| $e^{-0.5r}$  | 1.9315 | 1.9726 | 1.9524 | 1.9790 | 2.5066 |

Control variates reduced the standard deviation by **~34% (1.51×)** for the Gaussian kernel and **~35% (1.55×)** for the exponential kernel.

Both estimates for the Gaussian kernel are **consistent** with the theoretical bound (the CI upper bound is below or near $\sqrt{2\pi}$). The exponential kernel yields a smaller $\mathbb{E}\|G\|_\infty$, well below the bound, reflecting its lower regularity and slower eigenvalue decay.

## Structure

```
compstat1/
├── gaussian_process_energy_estimates.ipynb  # Main notebook with full solution
└── Assignments - Part 1-2.pdf  # Original assignment sheet
```

## Dependencies

The notebook uses:

- [`dlroms`](https://github.com/NicolaRFranco/dlroms) — FEM utilities (FEniCS-based)
- `numpy`, `scipy`, `matplotlib`

Install with:

```bash
pip install --no-deps git+https://github.com/NicolaRFranco/dlroms.git
```

> FEniCS must be available in the environment (e.g. via Google Colab or a local FEniCS installation).
