# An upper bound for Erdős’s minimum overlap constant

**Radosław Czajkowski** ([@radoslawcz](https://github.com/radoslawcz)) · 29 December 2026 · Computational result, unrefereed

An explicit 876,544-cell step function for [Erdős problem 36](https://www.erdosproblems.com/36) gives

$$
C_{1b} \le
\frac{56799255788564259279236802986375297300130569}
{149136233515173542259020115948335917571244032}
< 0.380854836211116611895897.
$$

This construction refines [Sonny’s published witness](https://doi.org/10.5281/zenodo.25755976) on the same grid. It lowers the maximum by approximately **1.3176230183 × 10⁻¹²**. The optimal value remains open. See the [registry](https://github.com/teorth/optimizationproblems/blob/main/constants/1b.md) for the history of the bounds.

## Verify the bound

Download the [versioned release](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.0.0) or clone this repository. From the extracted directory, run the checker with Python 3.11 or later. It needs only the standard library and runs offline.

```sh
python3 -B -O -I check.py
```

With uv, the equivalent command is `uv run --offline --no-project python -B -O -I check.py` when a suitable Python is installed. A successful run exits with status zero and prints `PASS` on its last line. To compare every coefficient with a separate binary integer multiplication using GMP, run

```sh
uv run --no-project --with gmpy2 python -B -O -I check.py --gmp
```

| Included witness | Upper bound rounded upward to 24 decimal places | Peak lag |
| --- | ---: | ---: |
| [Sonny’s source](sonny.u128le.xz) | 0.380854836212434234914149 | −203,731 |
| [Previous refinement](previous.u128le.xz) | 0.380854836212271397246900 | −172,319 |
| [Final refinement](refined.u128le.xz) | **0.380854836211116611895897** | **+298,184** |

The [certificate](certificate.json) records the exact fractions, hashes and optimization schedule. [SHA256SUMS.txt](SHA256SUMS.txt) covers the release files. The raw final array has SHA-256 `12ac3285faff05c783063b5c72e46df29486c1ce072ed546e60597f3d1d14503`.

For comparison, the [upper witness in registry PR 1664](https://github.com/teorth/optimizationproblems/pull/1664) gives an upward ceiling of 0.380854836212434185844690. We separately replayed the [released data](https://github.com/d3lefts/d3lefts/releases/tag/erdos-1b-retake-20261229) and matched the published coefficient digest. The new score is smaller by approximately 1.3175739488 × 10⁻¹². The checker compares with that published fraction. The external array played no role in the search.

## Why the finite computation proves the bound

Each XZ file decompresses to 14,024,704 bytes. Read the heights as unsigned 16-byte little-endian integers. With $N=876544$ and $D=2^{64}$, the checker verifies

$$
0\le H_i\le D,\qquad 2\sum_{i=0}^{N-1} H_i=ND.
$$

Divide $[-1,1]$ into $N$ equal cells. On cell $i$ let $f=H_i/D$ and $g=1-f$. Extend both functions by zero off the interval. Each integral is one. At translation $2k/N$, the overlap $\int f(x)g(x-2k/N)\,dx$ is $2T(k)/(ND^2)$, where only in-range pairs contribute to

$$
T(k)=\sum_i H_i(D-H_{i-k}).
$$

For each pair of cells, the intersection length varies linearly between consecutive grid translations. Their weighted sum does too. Outside the last nonzero grid shifts it falls linearly to zero and remains zero. Hence the maximum over all real translations occurs among the **1,753,087 signed grid shifts**.

The unique maximum for the final file is at $k=298184$. The runner-up is at $k=-151589$. The [checker](check.py) packs the heights and reversed complements in a decimal radix greater than $ND^2$, so coefficients cannot carry into their neighbors. It traps any rounding of the product. It checks the full score digest, coefficient sum, peak, runner-up, six direct integer sums per array, and upward rounding. The optional GMP calculation reverses the lag order and uses radix $2^{152}$. Each profile digest uses unsigned 19-byte little-endian scores in increasing $k$.

## How the refinement was found

The search moved mass between adjacent cells and across runs of nearly saturated cells. It subtracted the exact starting peak before converting the small score differences to floating point. Early optimization used a smooth log-sum-exp objective, followed by proximal optimization over probability weights on the shifts. That produced the included previous refinement.

The final search started from `previous.u128le.xz`. Each stage rebuilt the edges, divided each cell’s mass among possible outgoing transfers, and divided its vacant capacity among incoming ones. After 1,960 iterations, the algorithm returned to a broader smoothing scale while retaining the learned shift weights. It ran 4,290 L-BFGS-B iterations in total. The numerical search retained shifts through 44% of the grid in each direction. Acceptance used exact scores over the full grid.

The last step moved 26,045 integer units from cell 351,837 to cell 39,657, indexed from zero. The checker reverses this step to recover the intermediate array recorded in the certificate. It also checks a separate, smaller two-cell improvement from Sonny’s original file.

### Optional search replay

```sh
uv run --no-project --python 3.13 --with numpy==2.5.1 --with scipy==1.18.1 python reproduce.py
```

[reproduce.py](reproduce.py) reruns the final continuation and integer transfer, writing `continuation.npz` after each stage and `replay.u128le.xz` at completion. The original search ran on an Apple M2 Pro with Python 3.13.12. Floating-point trajectories can vary by platform. The exact verification of the supplied arrays is independent of the optimizer.

## Provenance and disclosure

- [Sonny (GoCheckYourself.org)](https://github.com/SonnyChecksIn/erdos36-1b-bounds/tree/efd7b2ed8529c11edb9f55014fb46b3f8f2f6d04/upper) refined [Milton Roberto Escobar Brunaud’s MS21](https://doi.org/10.5281/zenodo.25695088). The construction descends from [Eren Ercan](https://doi.org/10.5281/zenodo.25618379), [Filip Majchrzak](https://doi.org/10.5281/zenodo.25584372), BalAlperen, Sun, QUANTÆGIS and Corollary Labs.
- The source file is a lossless recompression of Sonny’s heights. The other arrays change the heights while preserving the scale, grid and mass. The adapted data retain [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) attribution subject to the upstream terms. [NOTICE.md](NOTICE.md), [LICENSE-Majchrzak.txt](LICENSE-Majchrzak.txt) and [LICENSE-upper.txt](LICENSE-upper.txt) are verbatim upstream notices. Their references to other archives and verifiers concern those upstream works.
- Radosław Czajkowski directed the investigation and authorized publication. OpenAI Codex performed the numerical refinement, verification, and preparation of the release. Both arithmetic checks were run within this project. Independent review is welcome.
