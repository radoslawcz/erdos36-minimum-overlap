# An upper bound for Erdős’s minimum overlap constant

**Radosław Czajkowski** ([@radoslawcz](https://github.com/radoslawcz)) · 31 December 2026 · [v1.3.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.3.0) · Unrefereed computational result

An explicit step function on 876,544 cells gives **C₁ᵦ < 0.380854836200926511079917** for [Erdős problem 36](https://www.erdosproblems.com/36). This improves the previous release by **3.819265266 × 10⁻¹²** on the same grid. The exact maximum overlap is the following reduced fraction.

$$
C_{1b} \le
\frac{28399627893522273012200829869821482071974953}
{74568116757586771129510057974167958785622016}
< 0.380854836200926511079917.
$$

The maximum occurs at signed lag **−224,084**. It exceeds the value at the runner-up, lag **+299,748**, by only $2.84665 \times 10^{-25}$. Integer arithmetic resolves that difference and certifies the strict decimal bound.

## Verify the bound

Download the [verification ZIP](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.3.0/erdos36-minimum-overlap-1.3.0.zip) ([SHA-256](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.3.0/erdos36-minimum-overlap-1.3.0.zip.sha256)) and extract it. Run the following commands inside the extracted folder with Python 3.11 or later. The checker uses only the standard library and runs offline.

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
uv run --no-project --with python-flint==0.9.0 --with gmpy2==2.3.2 python -B -O -I verify.py winner_v4.u128le.xz > rechecked.json
cmp certificate.json rechecked.json
```

The SHA-256 of [winner_v4.u128le.xz](winner_v4.u128le.xz) is `28bb4c7f607b4be3922e9465eb1e6e397dab517030b8c09edc9566a018234c25`. The certificate also records the raw height and complete score digests. The score digest uses 19 unsigned little-endian bytes per score in increasing signed lag order.

## Why this bounds the constant

In the [registry formulation](https://github.com/teorth/optimizationproblems/blob/27ca5605f71f11dd6451c582ab2aa11580f63644/constants/1b.md), take measurable $f,g$ on $[-1,1]$ with values in $[0,1]$, $f+g=1$ there and both integrals equal to one. Extend both by zero outside that interval. Then

$$
C_{1b}=\inf_{f,g}\ \sup_{t\in\mathbb R}\int_{\mathbb R} f(x)g(x-t)\,dx .
$$

One admissible pair therefore gives an upper bound. Swinnerton-Dyer’s result connects this formulation to the asymptotic minimum multiplicity of differences in balanced partitions. See [Haugland (1996)](https://doi.org/10.1006/jnth.1996.0064) and [Haugland (2016), equation (1)](https://arxiv.org/pdf/1609.08000).

Decompress `winner_v4.u128le.xz` to obtain 14,024,704 bytes. Read $N=876544$ consecutive unsigned 16-byte little-endian integers $H_i$ indexed from zero. Set $D=2^{64}$ and divide $[-1,1]$ into $N$ cells of width $2/N$. On cell $i$, set $f=H_i/D$ and $g=1-f$. The checks $0\le H_i\le D$ and $2\sum_i H_i=ND$ establish admissibility.

At translation $t=2k/N$, the overlap is

$$
\frac{2T(k)}{ND^2},\qquad T(k)=\sum_{\substack{0\le i<N\\0\le i-k<N}} H_i(D-H_{i-k}).
$$

Each pair of cells contributes its product of heights times the length of their intersection after translation. That length is affine between adjacent grid translations. The overlap vanishes for $|t|\ge 2$, so its global maximum occurs among the grid values with $|k|\le N-1$. The checker stores $T(k)$ at index $N-1+k$.

## What changed in v1.3.0

Starting with [v1.2.0](https://doi.org/10.5281/zenodo.25788852), we continued the search over cumulative masses on the same grid. The last numerical run took 5,905 projected gradient steps from the saved `v8_fresh` array. It reached a maximum below 0.380854836201 before the final exact transfer. Moving 1,147,304 integer units from cell 159,520 to cell 652,460 lowered that maximum by a further $2.82098 \times 10^{-19}$. Cell indices start at zero.

| Comparison witness | Reduction in maximum overlap |
| --- | ---: |
| [Emile Bunel Horriere, PR #1719](https://doi.org/10.5281/zenodo.25810984) | 3.819262737 × 10⁻¹² |
| [v1.2.0](https://doi.org/10.5281/zenodo.25788852) | 3.819265266 × 10⁻¹² |
| [v1.1.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.1.0) | 7.892957584 × 10⁻¹² |
| [v1.0.0](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/tag/v1.0.0) | 1.019010082 × 10⁻¹¹ |
| [Devin Wright, NIGHTFALL, PR #1664](https://github.com/teorth/optimizationproblems/pull/1664) | 1.150767476 × 10⁻¹¹ |
| [Sonny](https://doi.org/10.5281/zenodo.25755976) | 1.150772383 × 10⁻¹¹ |
| [Pantano, Leaps in Bounds](https://leapsinbounds.org/constants/minimum-overlap/) | 3.668247686 × 10⁻¹¹ |

The checkers subtract the new maximum from each stored reference fraction before rounding the difference. [PR #1719](https://github.com/teorth/optimizationproblems/pull/1719) separately refines v1.2.0. Its witness enters only the comparison. The proof of the bound depends solely on the new witness.

The [search ZIP](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.3.0/erdos36-minimum-overlap-1.3.0-search.zip) ([SHA-256](https://github.com/radoslawcz/erdos36-minimum-overlap/releases/download/v1.3.0/erdos36-minimum-overlap-1.3.0-search.zip.sha256)) adds the search code, two earlier release witnesses, the final numerical run’s input and output, the transfer and selected run logs. See the [method and replay commands](https://github.com/radoslawcz/erdos36-minimum-overlap/blob/v1.3.0/SEARCH.md). The exact transfer can be repeated from the bundled output even if floating-point results differ across platforms.

## Credit and review

The construction builds on [Sonny’s refinement](https://doi.org/10.5281/zenodo.25755976) of [Milton Roberto Escobar Brunaud’s MS21](https://doi.org/10.5281/zenodo.25695088). The [input notes](inputs/README.md) describe the earlier contributors and the externally supplied replay used for v1.1.0. See the [upstream notices](NOTICE.md) for attribution and licensing.

Radosław Czajkowski directed the investigation and authorized publication. OpenAI Codex performed the numerical refinement, verification and release preparation. Both verification programs ran within this project. Independent replay and review are welcome. This unrefereed result makes no claim of optimality or worldwide priority.
