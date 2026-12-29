# An upper bound for Erdős’s minimum overlap constant

**Radosław Czajkowski** ([@radoslawcz](https://github.com/radoslawcz)) · 29 December 2026 · [v1.1.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.1.0) · Unrefereed computational result

An explicit step function on 876,544 cells gives **C₁ᵦ < 0.380854836208819468663874** for [Erdős problem 36](https://www.erdosproblems.com/36). Its exact maximum overlap is the reduced fraction in the middle of this inequality.

$$
C_{1b} \le
\frac{1774976743381927249680253521706365925161867}
{4660507297349173195594378623385497424101376}
< 0.380854836208819468663874.
$$

The maximum occurs at signed lag **+185,669**. It exceeds the value at the runner-up, lag **−300,367**, by only $1.41986 \times 10^{-25}$. Integer arithmetic resolves that difference and certifies the strict decimal bound.

## Verify the bound

Download the [verification ZIP](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.1.0/erdos36-minimum-overlap-1.1.0.zip) ([SHA-256](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.1.0/erdos36-minimum-overlap-1.1.0.zip.sha256)) and extract it. Run the following commands inside the extracted folder with Python 3.11 or later. The checker uses only the standard library and runs offline.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B -O -I check.py
```

With uv, use `uv run --offline --no-project python -B -O -I check.py`. A successful check prints `PASS`. The checker verifies the exact mass, range, all 1,753,087 signed overlap scores, peak, runner-up, reduced fraction and upward rounding. It packs the product in radix $10^{45}$, which exceeds every coefficient. It also checks six shifts by direct summation. The optional GMP check compares every coefficient using radix $2^{152}$.

```sh
uv run --no-project --with gmpy2==2.3.2 python -B -O -I check.py --gmp
```

A second program starts from the witness alone. It uses FLINT for integer autocorrelation, adds the boundary sums, then compares every score with both GMP and a reversed decimal product. To regenerate the [certificate](certificate.json), run

```sh
uv run --no-project --with python-flint==0.9.0 --with gmpy2==2.3.2 python -B -O -I verify.py winner.u128le.xz > rechecked.json
cmp certificate.json rechecked.json
```

The certificate includes SHA-256 digests of the compressed file, raw heights and complete score array. The score digest uses 19 unsigned little-endian bytes per score in increasing signed lag order.

## Why this bounds the constant

In the [registry formulation](https://github.com/teorth/optimizationproblems/blob/65f2920919ad45b18dd35ab8c6c2d719f1ac4641/constants/1b.md), take measurable $f,g$ on $[-1,1]$ with values in $[0,1]$, $f+g=1$ there and both integrals equal to one. Extend both by zero outside that interval. Then

$$
C_{1b}=\inf_{f,g}\ \sup_{t\in\mathbb R}\int_{\mathbb R} f(x)g(x-t)\,dx .
$$

One admissible pair therefore gives an upper bound. Swinnerton-Dyer’s result connects this formulation to the asymptotic minimum multiplicity of differences in balanced partitions. See [Haugland (1996)](https://doi.org/10.1006/jnth.1996.0064) and [Haugland (2016), equation (1)](https://arxiv.org/pdf/1609.08000).

Decompress `winner.u128le.xz` to obtain 14,024,704 bytes. Read $N=876544$ consecutive unsigned 16-byte little-endian integers $H_i$ indexed from zero. Set $D=2^{64}$ and divide $[-1,1]$ into $N$ cells of width $2/N$. On cell $i$, set $f=H_i/D$ and $g=1-f$. The checks $0\le H_i\le D$ and $2\sum_i H_i=ND$ establish admissibility.

At translation $t=2k/N$, the overlap is

$$
\frac{2T(k)}{ND^2},\qquad T(k)=\sum_{\substack{0\le i<N\\0\le i-k<N}} H_i(D-H_{i-k}).
$$

Each pair of cells contributes its product of heights times the length of their intersection after translation. That length is affine between adjacent grid translations. The overlap vanishes for $|t|\ge 2$, so its global maximum occurs among the grid values with $|k|\le N-1$. The checker stores $T(k)$ at index $N-1+k$.

## What changed in v1.1.0

This release refines heights on the same grid as Sonny’s MS21-derived witness. The new search varies cumulative masses at cell boundaries, so simultaneous transfers can cancel within a cell while preserving the total mass. After rounding, a final transfer of 3,812,281 integer units between two cells lowered the maximum by a further $9.38 \times 10^{-19}$.

| Earlier witness | Reduction in maximum overlap |
| --- | ---: |
| [v1.0.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.0.0) | 2.2971432320 × 10⁻¹² |
| Supplied replay of v1.0.0, reported to use an Intel Xeon | 2.2935380030 × 10⁻¹² |
| [Sonny](https://doi.org/10.5281/zenodo.25755976) | 3.6147662503 × 10⁻¹² |
| [Upper witness in PR #1664](https://github.com/teorth/optimizationproblems/pull/1664) | 3.6147171808 × 10⁻¹² |

The reductions are rounded after subtracting exact fractions. The checkers use stored reference fractions for these comparisons. The optional gap percentages in the certificate use 0.38076031 as an unverified reference value. They play no role in the upper bound.

The [full search ZIP](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.1.0/erdos36-minimum-overlap-1.1.0-search.zip) ([SHA-256](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.1.0/erdos36-minimum-overlap-1.1.0-search.zip.sha256)) includes the verification files, search code, starting weights, intermediate arrays and logs. See the [method, experiments and replay instructions](https://github.com/radoslawcz/erdos36-minimum-overlap/blob/v1.1.0/SEARCH.md). A fresh run of the 1,762-update final schedule from the saved p6 input reproduced the rounded array byte for byte on the original platform. The final integer transfer also reproduced the published witness. Floating-point trajectories can vary across platforms.

## Credit and review

The construction builds on [Sonny’s refinement](https://doi.org/10.5281/zenodo.25755976) of [Milton Roberto Escobar Brunaud’s MS21](https://doi.org/10.5281/zenodo.25695088). The new search starts from an externally supplied replay of the [v1.0.0 optimizer](https://github.com/radoslawcz/erdos36-minimum-overlap/blob/v1.0.0/reproduce.py). We verified the array’s exact score. The hardware and run history are reported by its provider. See [input provenance and contributors](inputs/README.md) and [upstream notices](NOTICE.md).

Radosław Czajkowski directed the investigation and authorized publication. OpenAI Codex performed the numerical refinement, verification and release preparation. Both verification programs were run within this project. Independent replay and review are welcome. This release makes no claim of optimality or worldwide priority.
