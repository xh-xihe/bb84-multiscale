# Multiscale preprocessing for one-way BB84

**Numerical research release · v0.1.0**  |  [中文摘要](docs/zh.md)  ·  [Method and parameters](docs/method.md)  ·  [Reproduction](#reproduce-the-calculation)  ·  [Results](results/)

Can a small mixture of privately chosen biases give a positive one-way information difference at **13.440%** symmetric error with an **8,192-bit inner block**? We obtain a positive numerical estimate with three magnitudes and six signed branches. Two different numerical methods agree on the sign and on the first nine significant digits of the margin.

The estimated difference is **$1.79165\times10^{-29}$ nats per block**, or about **$3.15529\times10^{-33}$ bits per sifted pair**. Its significance is the sign at this error probability. The rate is far too small for practical key generation.

## What changes when one scale is removed?

At fixed $m=8192$, $q=0.13440$ and sign agreement probability $\alpha=0.90$, we use magnitudes $(15.5,9.5,4.5)$ and weight multipliers $(1,5,25)$. We then remove one magnitude at a time and renormalize the remaining weights. The ratio below compares the reference quantum information deficit with Bob's deficit. **A ratio above 1 gives a positive estimated margin.**

| Retained magnitudes | Branches | Estimated $d_E/d_B$ | Margin (nats per block) |
|---|---:|---:|---:|
| **15.5, 9.5, 4.5** | **6** | **1.03570** | **+1.792e−29** |
| 9.5, 4.5 | 4 | 0.87215 | −3.275e−12 |
| 15.5, 4.5 | 4 | 0.97723 | −1.030e−29 |
| 15.5, 9.5 | 4 | 0.75131 | −1.133e−29 |

All four comparisons cover the same [905 retained Schur sectors](results/ablation-905.txt). The deletion test isolates the role of each scale in this particular construction. A separately optimized two-scale law could behave differently.

## Evidence by block length

| Inner length | Symmetric error | Magnitudes | Estimated $d_E/d_B$ | Evidence in this release |
|---:|---:|---:|---:|---|
| 8,192 | 13.440% | 3 | 1.03570 | [72-digit direct sum](results/m8192.json) and [log-determinant integral](results/cross-checks.md) over the retained window |
| 16,384 | 13.450% | 3 | 1.02996 | Sampled sectors, two strides |
| 32,768 | 13.480% | 3 | 1.06287 | Sampled sectors, two strides |
| 65,536 | 13.500% | 4 | 1.03936 | Sampled sectors, two strides |

A [separate single-mode calculation](docs/method.md#two-separate-checks) gives a ratio of 1.05227 at 13.600%. Transferring that point to a specified finite block remains open in this work.

**Scope and review.** We study ideal measured i.i.d. Bell-diagonal pairs with equal bit and phase error probabilities and authenticated forward communication. These are numerical results. The direct sum accounts for omitted modes and sectors analytically, but an end-to-end bound on spectral and rounding errors is still missing. The work has undergone AI-assisted computational checks and has yet to receive a full human review.

## Relation to earlier work

- [Denis Titov, PC-250 #231](https://github.com/OpenRSI-Foundation/physics-commons/issues/231) described reflected distributions of a private latent bias. [JarethWayneHill, #225371](https://github.com/JarethWayneHill/open-math-agents/blob/31997bb68f1825c6c88733383f654d0ff5ac33fe/evidence/physics/bb84-one-way-error-threshold/JarethWayneHill-1/README.md#L19-L36) used an 87-point grid and a repeated inner-block construction.
- [Ali Reza Motavalli, #10720](https://github.com/OpenRSI-Foundation/physics-commons/issues/10720) supplied a four-branch finite-block proof at **13.400%** with $m=8192$. Our six-branch numerical point at the same length is **0.040 percentage points higher**. The two results have different levels of verification. We make no claim of a better rate at the same error probability.
- [Motavalli, #13512](https://github.com/OpenRSI-Foundation/physics-commons/issues/13512) addressed the ideal model's asymptotic positivity threshold using fixed Hamming weights. Physics Commons lists this contribution as accepted with AI-checked status. A [separate working note](notes/README.md) examines explicit finite-size conditions for that approach.

Our contribution here is the **specific small mixtures and weight prescription, numerical parameter points, matched deletions and reproducible cross-checks**. We do not claim priority for reflected mixtures, private biases, or the asymptotic threshold.

## Reproduce the calculation

Use Python 3.12 in a clean environment. The release was tested with NumPy 2.3.5 and mpmath 1.3.0.

```sh
python -m pip install -r requirements.txt
python checks/decimal_sums.py
python checks/ablation.py --workers 4
```

The first check recomputes Bob's deficit and the discarded trace. The second samples 53 sectors per row. For the full retained window and the other experiments run

```sh
python checks/ablation.py --stride 1 --modes 46 --step 0.5 --workers 4
python checks/check_sectors.py --lower -34 --upper 92 --step 0.375
python checks/check_table.py
python checks/check_oscillator.py
python checks/recurrence.py
```

The high-precision eigensolver is much slower. Start with one sector before budgeting for all 905. The original direct run reported about 59 minutes on 48 workers. Runtime depends on the computer.

```sh
python finite/direct.py --sample 1100
python finite/direct.py --workers 4
```

[Expected outputs](results/cross-checks.md) include the single-sector check, convergence comparisons and limitations. [Version history](CHANGELOG.md) records changes in evidence and corrections.

## AI assistance and acknowledgments

**Google Gemini** played a central role in developing the candidate constructions, exploring parameters, drafting derivations and writing the initial numerical code. **OpenAI Codex** assisted with the alternative numerical evaluation, matched deletion tests, review of the derivations and preparation of this release. The two calculations share physical assumptions and parts of the mathematics.

We thank **Google DeepMind** for supporting this exploration through access to Gemini, and especially the collaborator at Google DeepMind who helped secure approval for the Gemini usage quota. This acknowledgment concerns access to the research tool. The project team is responsible for the claims and any errors.

To report a discrepancy, please include the release tag, command, Python and package versions, and the smallest example that reproduces it.
