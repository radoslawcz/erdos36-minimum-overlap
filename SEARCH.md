# Reproducing the v1.3.0 refinement

## Reproduce the final integer step

The verification ZIP suffices to check the bound. The commands below use the search ZIP or the v1.3.0 repository root. Start in a fresh directory, since the scripts protect existing outputs.

The fastest replay starts from the saved V9 integer array. The first command reverses the transfer and checks the parent, slope and gain. The second runs the original transfer selection and rescores all shifts before and after the move.

```sh
uv run --no-project python -B -O -I inspect_move.py
uv run --no-project --with gmpy2==2.3.2 python -B -O -I finish.py inputs/v9_fresh.u128le.xz replay-final.u128le.xz > replay-transfer.json
cmp transfer.json replay-transfer.json
cmp winner_v4.u128le.xz replay-final.u128le.xz
```

An XZ encoder can produce different compressed bytes on another platform. To compare raw heights, use `xz -dc replay-final.u128le.xz | shasum -a 256`. The expected digest is `fe32cdc0f0a4392ca0e7d793dd9f1e25f570a6a70f0777d2bf2a5949b4915397`.

## Reproduce the final search

The only input to the final numerical run is `inputs/v8_fresh.u128le.xz`. The saved V9 array allows a byte comparison after the run. The search ran on an Apple M2 Pro using Python 3.13.12. Compile the C++ helper and run the small tests first. On Linux, replace `-dynamiclib` with `-fPIC -shared`. The Linux build has not been tested.

```sh
clang++ -O3 -ffast-math -std=c++17 -dynamiclib prefix.cpp -o prefix.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
uv run --no-project --python 3.13 --with numpy==2.5.1 --with scipy==1.18.1 --with gmpy2==2.3.2 python -B test_search.py
uv run --no-project --python 3.13 --with numpy==2.5.1 --with scipy==1.18.1 --with gmpy2==2.3.2 python -B search.py \
  --base inputs/v8_fresh.u128le.xz \
  --tau0 3e10 --iters0 4000 --step 0.011 \
  --softmax-beta 1e13 --beta 0.9999 --workers 1 --out replay-search.u128le.xz
cmp inputs/v9_fresh.u128le.xz replay-search.u128le.xz
uv run --no-project --with gmpy2==2.3.2 python -B -O -I finish.py replay-search.u128le.xz replay-winner.u128le.xz
cmp winner_v4.u128le.xz replay-winner.u128le.xz
```

The nine stages use 4,000, 600, 420, 280, 200, 150, 110, 85 and 60 updates, for a total of 5,905. The SHA-256 of the uncompressed V9 heights is `122e31391cbf9cccf1f19e61961bc18ffed8742a056bfaea9f4e301e585ddd67`. Library and hardware differences can change the floating-point trajectory. A different array requires its own exact score. The supplied witness can always be verified directly with `check.py`.

## Search history

The table gives maxima rounded upward after exact scoring. Each run on the main path started from the preceding row. The search archive provides the final numerical run and transfer for replay. Earlier intermediate arrays are represented by selected logs and their raw height digests. The V labels and `winner_v4` are local experiment names. The published release version is v1.3.0.

| Run | Start or operation | Maximum, rounded up |
| --- | --- | ---: |
| v1.2.0 | Published witness | 0.380854836204745776345931 |
| `mri_pc1` | Extrapolate by 0.5 | 0.380854836204207103497147 |
| `winner_v3` | Two-cell transfer | 0.380854836204207103467948 |
| `v4_s08` | Extrapolate by 0.8 | 0.380854836203609491376825 |
| `v5_fresh` | Fresh shift weights | 0.380854836202579570769307 |
| `v6_e3` | Extrapolate by 3 | 0.380854836202244730486536 |
| `v7_fresh` | Fresh shift weights | 0.380854836201441682421314 |
| `v8_fresh` | Fresh shift weights | 0.380854836201153025839846 |
| `v9_fresh` | Fresh shift weights | 0.380854836200926511362015 |
| `winner_v4` | Two-cell transfer | 0.380854836200926511079917 |

The earlier extrapolations in `mri_pc1` and `v4_s08` used displacements from p7. The experiment names refer to a principal-component analysis that motivated those trials. The other logged trials `v5_pc1_045`, `v8_e35` and `v9_2n` were comparison runs. The last of these split each cell of `v8_fresh` in two and obtained 0.380854836200934560695418 on 1,753,088 cells. It used 4,105 updates versus 5,905 on the original grid. The different budgets prevent a general conclusion about efficiency by grid size.

## Variables and constraints

Write the starting heights as $h_i=H_i/D$. Use a displacement $x$ of the cumulative masses at the $N+1$ cell boundaries. Setting $x_0=x_N=0$ preserves total mass by telescoping. The new height in cell $i$ is $h_i+x_{i+1}-x_i$. Feasibility is equivalent to

$$
-h_i\ \leq\ x_{i+1}-x_i\ \leq\ 1-h_i.
$$

The cumulative representation lets simultaneous incoming and outgoing transfers cancel. The update projects the proposed cumulative displacements onto local difference constraints by pooling adjacent violating blocks. Each merge uses the block lengths as weights and fixes the offending difference at its bound. The two outer prefixes remain fixed.

This projection routine is specialized to small displacements of smoothly varying heights. In a block with only one type of binding constraint, shifting by the tight offsets reduces the problem to isotonic regression. A merge of two blocks with opposite binding types raises an error. For nearby heights differing by less than 0.5 and prefix corrections bounded by 0.1 in magnitude, a height that reaches zero must start at or below 0.2. One that reaches one must start at or above 0.8. Adjacent tight heights at opposite bounds are then impossible. The verifier is independent of projection accuracy.

## Objective and updates

Start from the exact integer profile, subtract the exact maximum and only then convert the deficits to floating point. Let $R(x)$ be the updated, centered scores divided by $D^2$. The numerical search uses the window $|k|\leq \lceil 0.44N\rceil$. For the starting heights and a proposed change $d_i=x_{i+1}-x_i$, the exact algebraic change is the correlation of $d$ with $1-h$ minus the correlation of $h+d$ with $d$. FFTs implement this identity and its derivative. Length 1,280,000 exceeds $N+\lceil0.44N\rceil$, so circular wraparound cannot reach a retained coefficient.

Given shift weights $w$ and $\eta=N^2/(4\tau)$, a stage minimizes the following smoothed maximum.

$$
\max_{u\geq0,\ \sum u=1}\left(\langle u,R(x)\rangle-\frac{\eta}{2}\|u-w\|_2^2\right)
$$

The maximizing vector is the Euclidean projection of $w+R(x)/\eta$ onto the probability simplex. The code computes $\eta$ times this vector and $\eta$ times the envelope gradient. It takes an accelerated projected-gradient step, restarting momentum when the previous change and the correction have positive inner product. At the end of each stage it projects the point with the lowest smoothed objective again and recomputes the shift weights for the next stage. Estimated gains in the search logs are in overlap units. Intermediate smoothed values and restricted maxima are diagnostics only.

At the start of each run, the solver initializes the weights by applying softmax to the centered overlaps $2R(0)/N$ scaled by $10^{13}$. It then updates those weights at the end of each stage. V9 starts with zero displacement. A run with extrapolation instead projects a multiple of the cumulative difference between the base and a prior array onto the feasible set relative to the base. After all stages it selects the best projected stage endpoint by its maximum over the sampled window.

The tests compare projection with SciPy SLSQP, the smoothed objective with direct dense correlations and bisection, and the analytic gradient with directional finite differences on 100 small examples. They also exercise integer rounding and signed correlation.

## Exact acceptance

Round the height changes to integer units, then clamp every cumulative sum to leave enough capacity for the remaining cells. This enforces the integer box and exact mass even if floating-point proposals are slightly infeasible. Score the final array using carry-free GMP multiplication over all signed shifts. Only strict improvements over the starting array are saved.

The optional final two-cell move transfers integer units from a donor to a recipient. For a unique nonzero peak whose lag differs in magnitude from their separation, the peak decreases linearly in the transfer size. Every lag has partial derivatives between $-D$ and $D$ throughout the feasible box. For close competitors the routine also evaluates their individual linear coefficient and accounts for the positive quadratic term at the cell separation. It conservatively drops the negative quadratic term at lag zero. An exact rescore of the entire array checks the predicted descent.
