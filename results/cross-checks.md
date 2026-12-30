# Reproduction record · v0.1.0

These are reference outputs for [the commands in the README](../README.md#reproduce-the-calculation). They were produced with Python 3.12.16, mpmath 1.3.0 and NumPy 2.3.5. Small variations in the last digits are expected across linear algebra libraries. The original high-precision result is preserved in [m8192.json](m8192.json).

## 8,192-bit block at 13.440%

| Quantity | Recomputed value | How it was evaluated |
|---|---:|---|
| Bob deficit (nats) | 5.018215856306023e−28 | Decimal relative entropy sum |
| Missing trace | 9.586659131267539e−39 | Decimal geometric sum over retained modes |
| Reference deficit estimate (nats) | 5.1973812740561e−28 | Original 72-digit eigensolver, 46 modes, 905 retained sectors |
| Reference deficit estimate (nats) | 5.197381273958065e−28 | Log integral on [−33, 85), step 0.5 |
| Reference deficit estimate (nats) | 5.197381274014767e−28 | Log integral on [−34, 92), step 0.375 |
| Margin (nats) | 1.7916541770876704e−29 | Finer integral minus the archived Bob deficit |
| Rate estimate (bits per sifted pair) | 3.155286372402806e−33 | Margin divided by $8192\ln 2$ |

The last integral differs from the direct estimate by about $8.0\times10^{-12}$ in relative terms. This is an observed discrepancy, not a rigorous error bound. The log-determinant calculation uses the original window and compares against the original JSON. Its integration variable is the logarithm of the shift relative to the lowest-bias ground-state weight in each sector.

The full direct run predates this release. We checked individual direct contributions and recomputed all retained sectors with the integral method.

| Sector | Direct contribution (nats) | Log integral (nats), step 0.5 |
|---:|---:|---:|
| 1020 | 2.536520629164517e−31 | 2.536520629113673e−31 |
| 1100 | 6.703872886761622e−30 | 6.703872886631208e−30 |
| 1180 | 2.165477866357217e−31 | 2.165477866317462e−31 |

## Sensitivity to dropping a scale

[All 905 retained sectors](ablation-905.txt) were used for the headline deletion comparison. With 53 sectors, 50 modes and step 0.5, the four ratios in the same order were 1.035703011, 0.872147694, 0.977229088 and 0.751311086. With 105 sectors, 46 modes and step 0.375, they were 1.035703011, 0.872147694, 0.977229088 and 0.751288714. We report the last row to limited precision because it is more sensitive to the grid.

## Larger finite blocks

The table script uses 50 modes and 53 sampled sectors centered at the rounded value of $mq$. It compares with a coarser subset of the same grid. Both strides gave the displayed ratios to nine decimal places. This checks sensitivity to the sampling grid, not the entire omitted tail.

| $m$ | $q$ | Sector stride | Bob deficit | Reference deficit estimate | Ratio |
|---:|---:|---:|---:|---:|---:|
| 8192 | 0.13440 | 12 | 5.0182158563e−28 | 5.1973812697e−28 | 1.035703011 |
| 16384 | 0.13450 | 17 | 5.2496182254e−28 | 5.4069207173e−28 | 1.029964558 |
| 32768 | 0.13480 | 25 | 4.1968500147e−38 | 4.4606992860e−38 | 1.062868406 |
| 65536 | 0.13500 | 35 | 1.9776636683e−37 | 2.0555031451e−37 | 1.039359310 |

## Single-mode calculation

| $q$ | Ratio | Margin estimate (nats) |
|---:|---:|---:|
| 0.13600 | 1.052269346 | +2.979022463e−67 |
| 0.13627 | 0.9990369762 | −6.887479161e−69 |

The second point is slightly negative. The calculation is sensitive to numerical conditioning. Performing the initial factorization in binary64 gave unreliable results, motivating the higher-precision factorization in [check_oscillator.py](../checks/check_oscillator.py).
