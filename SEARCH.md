# Reproducing the v1.2.0 refinement

## Reproduce the final integer step

The verification ZIP suffices to check the bound. The commands below use the search ZIP or the v1.2.0 repository root. Start in a fresh directory, since the scripts protect existing outputs.

The fastest replay starts from the saved W8 integer array. The first command reverses the transfer and checks the parent, slope and gain. The second runs the original transfer selection and rescores all shifts before and after the move.

```sh
uv run --no-project python -B -O -I inspect_move.py
uv run --no-project --with gmpy2==2.3.2 python -B -O -I finish.py inputs/w8_e35.u128le.xz replay-final.u128le.xz > replay-transfer.json
cmp transfer.json replay-transfer.json
cmp winner_v2.u128le.xz replay-final.u128le.xz
```

An XZ encoder can produce different compressed bytes on another platform. To compare raw heights, use `xz -dc replay-final.u128le.xz | shasum -a 256`. The expected digest is `9245aa6c63ed9611c1eac9ac9391200e2559cde64d61192521fdc26d786fec14`.

## Reproduce the final search

The inputs are W6 and W7. The published W8 array is available for comparison. Numerical replay uses no copy of W8 or the final witness. The search ran on an Apple M2 Pro using Python 3.13.12. Compile the C++ helper and run the small tests first. On Linux, replace `-dynamiclib` with `-fPIC -shared`. The Linux build has not been tested.

```sh
clang++ -O3 -ffast-math -std=c++17 -dynamiclib prefix.cpp -o prefix.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
uv run --no-project --python 3.13 --with numpy==2.5.1 --with scipy==1.18.1 --with gmpy2==2.3.2 python -B test_search.py
uv run --no-project --python 3.13 --with numpy==2.5.1 --with scipy==1.18.1 --with gmpy2==2.3.2 python -B search.py \
  --base inputs/w7_876.u128le.xz --prior inputs/w6_all08.u128le.xz \
  --extrap 3.5 --tau0 1.2e10 --iters0 2000 --step 0.013 \
  --softmax-beta 1e13 --beta 0.9999 --workers 1 --out replay-search.u128le.xz
cmp inputs/w8_e35.u128le.xz replay-search.u128le.xz
uv run --no-project --with gmpy2==2.3.2 python -B -O -I finish.py replay-search.u128le.xz replay-winner.u128le.xz
cmp winner_v2.u128le.xz replay-winner.u128le.xz
```

The nine stages use 2,000, 600, 420, 280, 200, 150, 110, 85 and 60 updates, for a total of 3,905. W8’s raw height SHA-256 is `1b4e748c70490975650aa34ded583a2182ebfc0dc70606cb5140d626b912e71c`. The floating-point trajectory may vary with the hardware and numerical libraries. A different array requires its own exact score. The supplied witness can always be verified directly with `check.py`.

## Search history

The following values are rounded upward after exact scoring on all 1,753,087 signed lags. Each row uses the previous row as its base. The last line of each run log contains a digest of the raw heights. Local directory names have been removed from the paths in the logs.

| Run | Extrapolation factor | Maximum, rounded up |
| --- | ---: | ---: |
| v1.1.0 | — | 0.380854836208819468663874 |
| W1 | 0 | 0.380854836208250215288330 |
| W2 | 4 | 0.380854836207166412763172 |
| W3 | 0 | 0.380854836206645443463910 |
| W4 | 3 | 0.380854836206334756862806 |
| W5 | 0 | 0.380854836205908204746482 |
| W6 | 0.8 | 0.380854836205576887517597 |
| W7 | 0 | 0.380854836204992680719080 |
| W8 | 3.5 | 0.380854836204745776758359 |
| Exact transfer | — | **0.380854836204745776345931** |

W1–W5 are included as logged history. The search archive supplies the [input arrays](inputs/README.md) needed to replay W8 and the final transfer. Both the temperature schedule and the update budget varied between runs, so these results do not isolate the effect of extrapolation.

## Variables and constraints

Write the starting heights as $h_i=H_i/D$. Use a displacement $x$ of the cumulative masses at the $N+1$ cell boundaries. Setting $x_0=x_N=0$ preserves total mass by telescoping. The new height in cell $i$ is $h_i+x_{i+1}-x_i$. Feasibility is equivalent to

$$
-h_i\ \leq\ x_{i+1}-x_i\ \leq\ 1-h_i.
$$

The earlier optimizer split each cell’s capacity across incident transfers before selecting a move. This new parameterization lets simultaneous incoming and outgoing transfers cancel. The update projects the proposed cumulative displacements onto local difference constraints by pooling adjacent violating blocks. Each merge uses the block lengths as weights and fixes the offending difference at its bound. The two outer prefixes remain fixed.

This projection routine is specialized to small displacements of smoothly varying heights. In a block with only one type of binding constraint, shifting by the tight offsets reduces the problem to isotonic regression. A merge of two blocks with opposite binding types raises an error. For nearby heights differing by less than 0.5 and prefix corrections bounded by 0.1 in magnitude, a height that reaches zero must start at or below 0.2. One that reaches one must start at or above 0.8. Adjacent tight heights at opposite bounds are then impossible. The experiments used this local regime. The verifier is independent of projection accuracy.

## Objective and updates

Start from the exact integer profile, subtract the exact maximum and only then convert the deficits to floating point. Let $R(x)$ be the updated, centered scores divided by $D^2$. The numerical search uses the window $|k|\leq \lceil 0.44N\rceil$. For the starting heights and a proposed change $d_i=x_{i+1}-x_i$, the exact algebraic change is the correlation of $d$ with $1-h$ minus the correlation of $h+d$ with $d$. FFTs implement this identity and its derivative. Length 1,280,000 exceeds $N+\lceil0.44N\rceil$, so circular wraparound cannot reach a retained coefficient.

Given shift weights $w$ and $\eta=N^2/(4\tau)$, a stage minimizes the following smoothed maximum.

$$
\max_{u\geq0,\ \sum u=1}\left(\langle u,R(x)\rangle-\frac{\eta}{2}\|u-w\|_2^2\right)
$$

The maximizing vector is the Euclidean projection of $w+R(x)/\eta$ onto the probability simplex. The code computes $\eta$ times this vector and $\eta$ times the envelope gradient. It takes an accelerated projected-gradient step, restarting momentum when the previous change and the correction have positive inner product. At the end of each stage it projects the point with the lowest smoothed objective again and recomputes the shift weights for the next stage. Estimated gains in the search logs are in overlap units. Intermediate smoothed values and restricted maxima are diagnostics only.

At the start of each run, the solver initializes the weights by applying softmax to the centered overlaps $2R(0)/N$ scaled by $10^{13}$. It then updates those weights at the end of each stage. For W8, the solver first takes the cumulative difference between W7 and W6, multiplies it by 3.5 and projects it onto the feasible set relative to W7. After all stages it selects the best projected stage endpoint by its maximum over the sampled window.

The tests compare projection with SciPy SLSQP, the smoothed objective with direct dense correlations and bisection, and the analytic gradient with directional finite differences on 100 small examples. They also exercise integer rounding and signed correlation.

## Exact acceptance

Round the height changes to integer units, then clamp every cumulative sum to leave enough capacity for the remaining cells. This enforces the integer box and exact mass even if floating-point proposals are slightly infeasible. Score the final array using carry-free GMP multiplication over all signed shifts. Only strict improvements over the starting array are saved.

The optional final two-cell move transfers integer units from a donor to a recipient. For a unique nonzero peak whose lag differs in magnitude from their separation, the peak decreases linearly in the transfer size. Every lag has partial derivatives between $-D$ and $D$ throughout the feasible box. For close competitors the routine also evaluates their individual linear coefficient and accounts for the positive quadratic term at the cell separation. It conservatively drops the negative quadratic term at lag zero. An exact rescore of the entire array checks the predicted descent.
