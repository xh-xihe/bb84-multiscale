# Working note on finite-size conditions for fixed Hamming weights

This note is separate from the Bernoulli-mixture results in the [main experiment](../README.md). It builds on [Motavalli's fixed-weight argument, sections 2–6](https://github.com/alirezmota-zo/bb84-one-way-key-distillation/blob/c3595edee275128a7bd8c57e36b1a51ebdd426d1/threshold-2026-12-29/Paper.tex). We are investigating how to make the existence argument quantitative. The calculations below check scalar conditions in a proposed transfer argument. The uniform analytic estimates still require review.

## A finite choice of parameters

Let $p$ be the lower decimal grid point at scale $10^{-100}$ adjacent to the previously known threshold $(2-\sqrt2)/4$. Write $a=1-2p$, $b^2=1-a^2$, $\nu=b^4/a^4$. We take

$$
\lambda=\frac{1+\nu}{2\nu},\quad
\gamma=\frac{\lambda}{1-\lambda\nu},\quad
\delta=\frac{\gamma}{1+2\gamma\nu}-\frac\lambda2,\quad
C=(1+4\gamma)e^{\nu/2+1/(4\gamma)}\sqrt{\pi/\delta}.
$$

For $h=1/8$ choose $\Lambda\ge10$ integral so that

$$
\frac{\lambda-1}{2}\frac{h}{2\pi}(2\Lambda+2\ln8-1)-h/\pi>\ln(64C+144).
$$

With $T=e^\Lambda$ and $L=\sqrt T$, the half-disk estimate in the cited paper then gives a weighted decision error sum greater than $2C+4$. Define

$$
J=2^{\lceil\lambda T/\ln2\rceil},\qquad
\mu=24\lambda+2/b^2+4,\qquad
m=2^{\lceil\mu T/\ln2\rceil}.
$$

For step $d=L/J$ put $x_i=id$ and $w(x)=\exp(\lambda x^2/2)$. Take rational masses $u_i=(\lfloor 2^k d w(x_i)\rfloor+1)/2^k$ with $2^{-k}<d/2$. This gives strict lower and upper bounds $d w(x_i)<u_i<2d w(x_i)$. Write $Z=\sum_i u_i$. Select signed coordinates $z=\pm x_i$ by reflection, round $(m-(a/b)z\sqrt{m})/2$ to a Hamming weight with reflection-symmetric ties, and sample uniformly on that shell.

## Error budget under investigation

1. The grid costs less than 1 in the weighted decision sum when $J>2L^2 w(L)$. Denote the discrete weighted receiver envelope by $C_*=\sum_i u_i(1+4\gamma)\exp(\nu/2+1/(4\gamma)-(\delta+\lambda/2)x_i^2)$, so $C_*<C$.
2. The proposed receiver estimate uses the exact log moment at each rounded weight. The target for its excess over the Gaussian expression is at most $1/(8C+1)$, giving a scaled conditional entropy at most $C_*+1/4$.
3. On sectors $|j-mp|\le\lfloor m^{3/4}\rfloor$ the target for each normalized Gram entry is an absolute error at most $1/(576J^2 Z^2)$ relative to the kernel $\exp(-(z_i-z_l)^2/8)$. The proposed uniform majorant is $4K_{\rm gram}T^2\exp(T/(2b^2))m^{-1/4}$. The choice of $\mu$ leaves the identity $\mu/4-6\lambda-1/(2b^2)=1$.
4. The normalized Gram matrix and the measurement effect act on different spaces. Use the isometry between equal-Gram column families to pull the effect back to the square-root columns. The operator square-root continuity bound then limits the weighted loss to $1/2$. The binomial tail costs at most another $1/2$ for $\sqrt m\ge4C+5$.

If all estimates hold uniformly, this budget would give a positive block difference exceeding $3/(4Z)$ nats. The key remaining task is a complete written verification of the uniform receiver and Fourier bounds, including how their constants propagate through the Gram comparison.

## Checks and limits

```sh
python notes/shell_conditions.py
python notes/check_transfer.py
```

The first script uses rational arithmetic and 180-digit interval calculations in log coordinates. It returns $\log_{10}C\approx150.97226$ and a 104-digit integer for $\Lambda$. The 100 decimal places specify a **test input**. The script neither enumerates the resulting shells nor proves the threshold. The second script checks local inequalities using positive binomial convolution on twelve examples at $m=400,1600,6400,32000$. It uses the observed sector deviations. These finite examples do not satisfy all the global sufficient conditions, and sampling cannot prove a uniform statement.
