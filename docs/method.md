# The finite-block experiment

[Results and commands](../README.md) · [Numerical records](../results/) · [Fixed-weight note](../notes/README.md)

## What we vary

We study the ideal measured i.i.d. Bell-diagonal model of BB84 with equal bit and phase error probabilities $q$, private randomness and authenticated forward communication. One logical bit uses $m$ sifted pairs. This is an inner-block calculation for asymptotic distillation. A positive asymptotic information difference can still be much too small for a practical key.

We use the reflected random-bias encoder of [Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/231) and the finite-block entropy comparison of [Motavalli](https://github.com/OpenRSI-Foundation/physics-commons/issues/10720). The common private scale and the reflection symmetry are both inherited. Our experiments specify a small family of priors with three or four positive magnitudes, test their dependence on each scale and compare two numerical evaluations.

For $a=1-2q$, choose descending magnitudes $s_i$, positive multipliers $\kappa_i$ and a sign agreement probability $\alpha$. Define

$$
t_i=\frac{s_i}{\sqrt m},\qquad
u_i=\kappa_i \exp\left[-\tfrac12 a^2(s_1^2-s_i^2)\right],
\qquad w_i=u_i/\sum_h u_h.
$$

1. Sample a fair logical sign $V$. Draw $i$ once per block with probability $w_i$.
2. Choose $B=V$ with probability $\alpha$ and $B=-V$ otherwise. Conditional on $B,i$, generate $m$ independent private bits with probability $(1+B t_i)/2$ of zero.
3. Publish the XOR of the private word with Alice's sifted word. Keep the index and the randomized sign private.

For a fixed $V$ there are $2M$ branches when there are $M$ scales. A useful design heuristic comes from the normal approximation to Bob's statistic. The contribution of component $i$ at the origin is proportional to $u_i\exp(-a^2s_i^2/2)$, which reduces to a common factor times $\kappa_i$. This motivates the weights. We evaluate the finite-block receiver with binomial laws.

| $m$ | $q$ | $s$ | $\kappa$ | $\alpha$ |
|---:|---:|---|---|---:|
| 8,192 | 0.13440 | 15.5, 9.5, 4.5 | 1, 5, 25 | 0.90 |
| 16,384 | 0.13450 | 15.5, 9.5, 4.5 | 1, 5, 25 | 0.90 |
| 32,768 | 0.13480 | 18, 12, 6.5 | 1, 3, 12 | 0.90 |
| 65,536 | 0.13500 | 18, 13, 8.5, 4.5 | 1, 3, 10, 30 | 0.92 |

The direct run at 8,192 passes $t_i$ and $u_i$ to the workers as decimal strings rounded to 35 and 45 significant digits respectively. The Decimal check reproduces that convention. The NumPy cross-check evaluates the nominal parameters in binary64.

## The comparison

Write $c=\alpha\ln(2\alpha)+(1-\alpha)\ln(2(1-\alpha))$. If only the randomized sign were observed, its mutual information with $V$ would be $c$ nats. We compare the deficits relative to this common reference. Bob's deficit is $d_B=c-I(V;Y)$ where $Y$ counts the ones after unmasking. Conditional on a signed tilt $t$, that count has law $\mathrm{Binom}(m,(1-at)/2)$.

For the quantum term we use the independent bit/phase reference marginal from the cited work. In this model the other compatible marginal channels are post-processings of the reference, while Bob's law is fixed. The one-site density matrix at signed tilt $t$ is

$$
\rho(t)=
\begin{pmatrix}
1-q & t\sqrt{q(1-q)}\\
t\sqrt{q(1-q)} & q
\end{pmatrix}.
$$

The two conditional reference states are reflected mixtures of $\rho(t)^{\otimes m}$. Write $\chi$ for their Holevo information and $d_E=c-\chi$. A positive value of $d_E-d_B$ corresponds to a positive information difference. Divide by $m\ln 2$ to express it in bits per sifted pair.

## Two paths through the same sector decomposition

The Schur decomposition uses $j=0,\ldots,m/2$, symmetric power $m-2j$ and multiplicity $\binom mj-\binom m{j-1}$. For a branch with smaller eigenvalue $p_t$ of $\rho(t)$, mode $k$ has eigenweight $(1-p_t)^{m-j-k}p_t^{j+k}$ before multiplicity and branch weighting.

**Direct evaluation.** [finite/direct.py](../finite/direct.py) builds the overlap matrices, diagonalizes the conditional and average Gram matrices and uses parity to split the average. It sums the 905 sectors from 630 through 1534, retaining modes 0 through 45 in each. Let $T$ denote retained trace. Reflection pairs the omitted contributions so that in exact arithmetic $\chi\le\chi_{\rm ret}+c(1-T)$. This follows by giving the receiver of the reference state a flag for the retained and discarded parts. The flag has the same distribution for both signs. Conditional on discarding, the randomized sign carries at most $c$ nats. We therefore estimate the conservative quantity $cT-\chi_{\rm ret}$.

The original output names [dE_lb_nats and rate_bits_per_pair_lb](../results/m8192.json) refer to this truncation inequality. The calculation uses 72-digit point arithmetic and omits computed eigenvalues at or below $10^{-62}$. No end-to-end enclosure of spectral and rounding errors is available. The archived JSON preserves the initial numbers and elapsed time. The distributed script adds worker and sample options and prints results without overwriting the archive.

**Log-determinant cross-check.** [checks/check_sectors.py](../checks/check_sectors.py) uses a separate overlap recurrence. In each sector let $G_\alpha$ denote the weighted Gram matrix grouped by sign, and $D_\alpha$ its block diagonal part. With $S(A)=-\operatorname{Tr}(A\ln A)$, equality of traces gives

$$
\Delta_\alpha=S(D_\alpha)-S(G_\alpha)
=\int_0^\infty\ln\frac{\det(xI+D_\alpha)}{\det(xI+G_\alpha)}\,dx.
$$

By reflection, the sector contribution to $cT-\chi_{\rm ret}$ is $\Delta_{1/2}-\Delta_\alpha$. The method avoids subtracting two order-one entropies to recover a difference around $10^{-28}$. It uses QR on truncated features at small shifts, Schur complements at larger shifts, a small-trace expansion, and quadrature in log coordinates. This cross-check shares the model and the sector decomposition with the direct calculation. Agreement measures numerical consistency, with no formal guarantee against common modeling errors.

## Matched deletions

[checks/ablation.py](../checks/ablation.py) removes one magnitude and its multiplier at a time and renormalizes. Dropping the largest magnitude changes the common exponential factor, which cancels on normalization. Each row keeps $q$, $m$ and $\alpha$ fixed. The surviving two weights are **not reoptimized**. A negative estimated margin means that this particular comparison did not exhibit positivity for that subset. It gives no impossibility result for the subset or for two-scale encoders in general.

## Two separate checks

**Overlap recurrence.** For $t=\tan\theta$, let $Q_{ik}^{(n)}$ be the coefficient of $z^i$ in $(1+tz)^{n-k}(z-t)^k$. Multiplication by $(1+tz)^2$ gives

$$
Q_{ik}^{(n+2)}=Q_{ik}^{(n)}+2tQ_{i-1,k}^{(n)}+t^2Q_{i-2,k}^{(n)}.
$$

The coefficients on the right are positive for $t>0$, but the entries may have opposite signs. [The endpoint check](../checks/recurrence.py) uses exact integer binomials, interval trigonometry at $\theta=0.11$ and a 185-digit direct reference. All 1,296 entries after 1,000 steps from 12,000 to 14,000 contained the reference values. The maximum interval width was about $1.29\times10^{-95}$. The direct entropy calculation does not depend on this test.

**Single-mode model.** [checks/check_oscillator.py](../checks/check_oscillator.py) uses $s=(24,18,12,6.5)$, $\kappa=(1,4,16,64)$ and $\alpha=0.95$. The oscillator has geometric weights $(1-r)r^k$ with $r=q/(1-q)$ and displacements $s_i\sqrt{(1-a^2)/(4a)}$. The receiver has unit conditional variance and means $\pm as_i$. The script uses 90 modes and an 80-digit Decimal factorization before floating-point quadrature. At $q=0.13600$ we estimate a ratio of 1.052269 and a margin of $2.9790\times10^{-67}$ nats. At $q=0.13627$ the ratio is about 0.999037. These are model calculations. We have no quantitative transfer of these two points to a particular finite block length.
