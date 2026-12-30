# An upper bound for Erdős’s minimum overlap constant

**Radosław Czajkowski** ([@radoslawcz](https://github.com/radoslawcz)) · 30 December 2026 · [v1.2.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.2.0) · Unrefereed computational result

An explicit step function on 876,544 cells gives **C₁ᵦ < 0.380854836204745776345931** for [Erdős problem 36](https://www.erdosproblems.com/36). This improves the previous release by **4.073692318 × 10⁻¹²** on the same grid. The exact maximum overlap is the following reduced fraction.

$$
C_{1b} \le
\frac{56799255787614136860970303658413182825152437}
{149136233515173542259020115948335917571244032}
< 0.380854836204745776345931.
$$

The maximum occurs at signed lag **−308,059**. It exceeds the value at the runner-up, lag **−223,811**, by only $9.26889 \times 10^{-26}$. Integer arithmetic resolves that difference and certifies the strict decimal bound.

## Verify the bound

Download the [verification ZIP](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.2.0/erdos36-minimum-overlap-1.2.0.zip) ([SHA-256](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.2.0/erdos36-minimum-overlap-1.2.0.zip.sha256)) and extract it. Run the following commands inside the extracted folder with Python 3.11 or later. The checker uses only the standard library and runs offline.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B -O -I check.py
```

With uv, use `uv run --offline --no-project python -B -O -I check.py`. A successful check prints `PASS`. The checker verifies the exact mass, range, all 1,753,087 signed overlap scores, peak, runner-up, reduced fraction and upward rounding. It packs the product in radix $10^{45}$, which exceeds every coefficient. It also checks seven shifts by direct summation. The optional GMP check compares every coefficient using radix $2^{152}$.

```sh
uv run --no-project --with gmpy2==2.3.2 python -B -O -I check.py --gmp
```

A second program starts from the witness alone. It uses FLINT for integer autocorrelation, adds the boundary sums, then compares every score with both GMP and a reversed decimal product. To regenerate the [certificate](certificate.json), run

```sh
uv run --no-project --with python-flint==0.9.0 --with gmpy2==2.3.2 python -B -O -I verify.py winner_v2.u128le.xz > rechecked.json
cmp certificate.json rechecked.json
```

The SHA-256 of [winner_v2.u128le.xz](winner_v2.u128le.xz) is `106598828e39ba3599c7b6a502050c29127bb802a8972acc06a3d88f57db83b7`. The certificate also records the raw height and complete score digests. The score digest uses 19 unsigned little-endian bytes per score in increasing signed lag order.

## Why this bounds the constant

In the [registry formulation](https://github.com/teorth/optimizationproblems/blob/14832afdec42f717f07619ef035e054d06b6beaa/constants/1b.md), take measurable $f,g$ on $[-1,1]$ with values in $[0,1]$, $f+g=1$ there and both integrals equal to one. Extend both by zero outside that interval. Then

$$
C_{1b}=\inf_{f,g}\ \sup_{t\in\mathbb R}\int_{\mathbb R} f(x)g(x-t)\,dx .
$$

One admissible pair therefore gives an upper bound. Swinnerton-Dyer’s result connects this formulation to the asymptotic minimum multiplicity of differences in balanced partitions. See [Haugland (1996)](https://doi.org/10.1006/jnth.1996.0064) and [Haugland (2016), equation (1)](https://arxiv.org/pdf/1609.08000).

Decompress `winner_v2.u128le.xz` to obtain 14,024,704 bytes. Read $N=876544$ consecutive unsigned 16-byte little-endian integers $H_i$ indexed from zero. Set $D=2^{64}$ and divide $[-1,1]$ into $N$ cells of width $2/N$. On cell $i$, set $f=H_i/D$ and $g=1-f$. The checks $0\le H_i\le D$ and $2\sum_i H_i=ND$ establish admissibility.

At translation $t=2k/N$, the overlap is

$$
\frac{2T(k)}{ND^2},\qquad T(k)=\sum_{\substack{0\le i<N\\0\le i-k<N}} H_i(D-H_{i-k}).
$$

Each pair of cells contributes its product of heights times the length of their intersection after translation. That length is affine between adjacent grid translations. The overlap vanishes for $|t|\ge 2$, so its global maximum occurs among the grid values with $|k|\le N-1$. The checker stores $T(k)$ at index $N-1+k$.

## What changed in v1.2.0

Starting from [v1.1.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.1.0), each run recomputed the initial shift weights from the current array. The final run extrapolated the change in cumulative mass between two saved arrays and refined the result over 3,905 updates. After rounding, an exact transfer of 1,667,178 integer units from cell 341,783 to cell 645,757 lowered the maximum by a further $4.12428 \times 10^{-19}$. Cell indices start at zero.

| Earlier witness | Reduction in maximum overlap |
| --- | ---: |
| [v1.1.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.1.0) | 4.073692318 × 10⁻¹² |
| [v1.0.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.0.0) | 6.370835550 × 10⁻¹² |
| [Devin Wright, NIGHTFALL, PR #1664](https://github.com/teorth/optimizationproblems/pull/1664) | 7.688409499 × 10⁻¹² |
| [Sonny](https://doi.org/10.5281/zenodo.25755976) | 7.688458568 × 10⁻¹² |
| [Pantano, Leaps in Bounds](https://leapsinbounds.org/constants/minimum-overlap/) | 3.286321159 × 10⁻¹¹ |

The checkers subtract the new maximum from each stored reference fraction before rounding the difference. Only the new witness enters the proof of the bound.

The [search ZIP](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.2.0/erdos36-minimum-overlap-1.2.0-search.zip) ([SHA-256](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.2.0/erdos36-minimum-overlap-1.2.0-search.zip.sha256)) includes the verification files, source, the v1.1.0 baseline, the two inputs for the final search, its rounded output and the run logs. See the [method and replay commands](https://github.com/radoslawcz/erdos36-minimum-overlap/blob/v1.2.0/SEARCH.md). The exact transfer can be repeated from the bundled output even if floating-point results differ across platforms.

## Credit and review

The construction builds on [Sonny’s refinement](https://doi.org/10.5281/zenodo.25755976) of [Milton Roberto Escobar Brunaud’s MS21](https://doi.org/10.5281/zenodo.25695088). The [input notes](inputs/README.md) describe the earlier contributors and the externally supplied replay used for v1.1.0. See the [upstream notices](NOTICE.md) for attribution and licensing.

Radosław Czajkowski directed the investigation and authorized publication. OpenAI Codex performed the numerical refinement, verification and release preparation. Both verification programs ran within this project. Independent replay and review are welcome. This unrefereed result makes no claim of optimality or worldwide priority.
