```@meta
CurrentModule = MinimumVarianceAnalysis
```

# Method and Error Estimates

## Background Covariance Subtraction

Given a transition interval $\mathbf{B}$ of $n$ samples with sample covariance $A$ and $q$ optional quiet background intervals $\mathbf{B}_k$ of $n_k$ samples ($n_b = \sum_k n_k$) with pooled covariance

$$C = \frac{1}{n_b} \sum_k \sum_{m=1}^{n_k} (\mathbf{B}_k^{(m)} - \langle \mathbf{B}_k \rangle)(\mathbf{B}_k^{(m)} - \langle \mathbf{B}_k \rangle)^T,$$

[`mva_eigen`](@ref) diagonalizes the excess covariance $A - C$ (or $A$ when no `background` is passed) with eigenvalues $\lambda_1 \ge \lambda_2 \ge \lambda_3$ and orthonormal eigenvectors $\mathbf{x}_1, \mathbf{x}_2, \mathbf{x}_3$.

Under additive zero-mean noise $\mathbf{B} = \mathbf{S} + \boldsymbol{\eta}$ with covariance $\Sigma_0$, $\mathbb{E}[A - C] = S + (q/n_b - 1/n)\Sigma_0 \approx S$ for large $n, n_b$. Subtracting $C$ removes the systematic bias of anisotropic noise (such as Alfvénic fluctuations) while preserving an orthonormal LMN triad and avoiding inversion of near-singular $C$.

In the eigenbasis, the estimated noise covariance is $\Sigma = V^T C V$, the clipped signal variance along axis $k$ is $s_k^2 = \max(\lambda_k, 0)$, and the background sampling-error factor is $f = 1 + n / n_b$. Without `background`, noise is assumed isotropic with $\Sigma = \lambda_3 I$, $s_k^2 = \lambda_k - \lambda_3$, and $f = 1$.

## Statistical Error of the Normal Component

Let $p = 3$ for MVAB ($\langle\mathbf{B}\rangle\cdot\mathbf{x}_3$) and $p = 1$ for MVAE ($\langle\mathbf{E}\rangle\cdot\mathbf{x}_1$). Perturbing $\mathbf{x}_p$ by small angular tilts $\delta\mathbf{x}_p = \sum_{k \neq p} \delta\phi_{pk}\,\mathbf{x}_k$ leaks the tangential mean field into the normal component, $\delta(\langle\mathbf{F}\rangle\cdot\mathbf{x}_p) = \delta\langle\mathbf{F}\rangle\cdot\mathbf{x}_p + \sum_{k \neq p} \delta\phi_{pk}\,(\langle\mathbf{F}\rangle\cdot\mathbf{x}_k)$. For $M > 1$ effective independent samples, [`normal_component_error`](@ref) combines the total normal-component variance $(s_p^2 + \Sigma_{pp})/(M - 1)$ with the angular-tilt variance:

$$|\Delta\langle\mathbf{F}\cdot\mathbf{x}_p\rangle| = \sqrt{\frac{s_p^2 + \Sigma_{pp}}{M - 1} + \sum_{k,l \neq p} \mathrm{Cov}(\delta\phi_{pk}, \delta\phi_{pl})\,(\langle\mathbf{F}\rangle\cdot\mathbf{x}_k)(\langle\mathbf{F}\rangle\cdot\mathbf{x}_l)}.$$

In the signal eigenbasis, first-order eigenvector perturbation gives $\delta\phi_{pk} = H_{pk} / (s_p^2 - s_k^2)$, where $H = \delta(A - C)$ is the fluctuation of the estimated excess covariance. For a fixed centered signal $\mathbf{u}$ (with $\overline{u_k u_l} = \delta_{kl} s_k^2$) and independent Gaussian noise $\boldsymbol{\eta} \sim \mathcal{N}(0, \Sigma)$,

$$H_{pk} = \overline{u_p \eta_k + u_k \eta_p} + \delta\overline{\eta_p \eta_k} - \delta C_{pk}.$$

The linear and quadratic terms are uncorrelated by Gaussian symmetry. By Isserlis' theorem, $\mathrm{Cov}(\eta_p \eta_k, \eta_p \eta_l) = \Sigma_{pp}\Sigma_{kl} + \Sigma_{pk}\Sigma_{pl}$, and the independent background estimate $\delta C$ scales only the quadratic contribution by $f = 1 + n/n_b$ (assuming representative background noise and equal correlation times in the effective-count approximation). Plugging in the sample estimates gives, to leading order,

$$(M - 1)\,\mathrm{Cov}(\delta\phi_{pk}, \delta\phi_{pl}) \approx \frac{s_p^2 \Sigma_{kl} + \delta_{kl} s_k^2 \Sigma_{pp} + f(\Sigma_{pp}\Sigma_{kl} + \Sigma_{pk}\Sigma_{pl})}{(s_p^2 - s_k^2)(s_p^2 - s_l^2)}.$$

Without `background`, the off-diagonal terms ($k \neq l$) vanish, leaving the quadrature sum over $|\Delta\phi_{pk}| \equiv \sqrt{\mathrm{Var}(\delta\phi_{pk})}$ from Sonnerup & Scheible (1998), Eqs. 8.23–8.24:

$$|\Delta\phi_{pk}| = \sqrt{\frac{\lambda_3}{M - 1}\,\frac{\lambda_p + \lambda_k - \lambda_3}{(\lambda_p - \lambda_k)^2}}.$$

## Quality Criterion (`issuccess`)

[`issuccess`](@ref) requires both structural separation and perturbative angular stability for a threshold $r_0 > 1$ (default $5$). With $(i, j) = (2, 3)$ for MVAB or $(1, 2)$ for MVAE:

1. **Structural separation:**

   $$s_i^2 - s_j^2 > (r_0 - 1)(s_j^2 + \Sigma_{jj}).$$

2. **Angular stability toward both competing axes ($k \neq p$):**

   $$(M - 1)\,\mathrm{Var}(\delta\phi_{pk}) < \frac{r_0}{(r_0 - 1)^2},$$

   evaluated without division using the numerator and denominator of the covariance formula above.

The cutoff $r_0 / (r_0 - 1)^2$ is calibrated to preserve the classical MVAB ratio heuristic: without `background`, writing $r = \lambda_2 / \lambda_3 > 1$,

$$(M - 1)\,\mathrm{Var}(\delta\phi_{32}) = \frac{\lambda_2 \lambda_3}{(\lambda_2 - \lambda_3)^2} = \frac{r}{(r - 1)^2},$$

which decreases strictly with $r$, so $r > r_0 \iff (M - 1)\,\mathrm{Var}(\delta\phi_{32}) < r_0 / (r_0 - 1)^2$. Under anisotropic noise, the larger eigenvalue gap can still carry the larger angular uncertainty, so both $k \neq p$ are checked; structural separation remains necessary because angular uncertainty vanishes for noiseless 2-D fields even with weak separation.

Without `background`, $\lambda_3(\lambda_i + \lambda_j - \lambda_3) \le \lambda_i \lambda_j$ (since $(\lambda_i - \lambda_3)(\lambda_j - \lambda_3) \ge 0$), so structural separation already implies both angular bounds and `issuccess` reduces identically to $\lambda_i > r_0 \lambda_j$. Note that this is a sample-count-normalized heuristic, not an absolute angular bound; use [`normal_component_error`](@ref) with effective $M$ for uncertainty estimates.
