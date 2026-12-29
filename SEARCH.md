# Search method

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

The first extrapolation continues the displacement from the bundled earlier refinement to the reported Xeon array. The second uses the observed displacement from Xeon to the integer output of the p2 schedule. The final schedule restarts at the rounded p6 result with the same early shift weights. Each trial is expressed relative to the same Xeon origin, including the second extrapolation. Trials use different schedules and iteration counts. The comparisons therefore show which combined runs performed best, without isolating the effect of any single parameter.

## Exact acceptance

Round the height changes to integer units, then clamp every cumulative sum to leave enough capacity for the remaining cells. This enforces the integer box and exact mass even if floating-point proposals are slightly infeasible. Score the final array using carry-free GMP multiplication over all signed shifts. Only strict improvements over the reported Xeon score are saved.

The optional final two-cell move transfers integer units from a donor to a recipient. For a unique nonzero peak whose lag differs in magnitude from their separation, the peak decreases linearly in the transfer size. Every lag has partial derivatives between $-D$ and $D$ throughout the feasible box. For close competitors the routine also evaluates their individual linear coefficient and accounts for the positive quadratic term at the cell separation. It conservatively drops the negative quadratic term at lag zero. An exact rescore of the entire array checks the predicted descent.

## Reproduction

The following commands use the directory containing this file. For macOS, compile the small C++ helper with the same flags used in the search.

```sh
clang++ -O3 -ffast-math -std=c++17 -dynamiclib prefix.cpp -o prefix.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
uv run --no-project --python 3.13 --with numpy==2.5.1 --with scipy==1.18.1 --with gmpy2==2.3.2 python -B test_search.py
```

On Linux the corresponding shared-library flags are `-fPIC -shared` in place of `-dynamiclib`. Linux was not tested. The source includes the schedules, and the inputs folder contains the exact arrays and starting weights. On another CPU, a numerically different trajectory may lead to a different witness. The integer checker runs independently of the numerical optimizer.

The small tests compare the projection with SciPy SLSQP, the smoothed objective with direct dense correlations and bisection, and the analytic gradient with directional finite differences. They exercise 100 inputs across five sizes. These tests are regression checks. They do not prove global convergence or optimality.

## Experiment comparison

The table uses the exact integer result at the end of each run, before the final two-cell change. The factors multiply cumulative displacements. The p7 schedule restarts at the rounded p6 output with the earlier shift weights. Each run uses different smoothing parameters and iteration counts. This comparison does not isolate a causal effect of extrapolation.

| Plan | Initial displacement | Updates | Upward ceiling | Gain over Xeon |
| --- | --- | ---: | ---: | ---: |
| p0 | 0 × (Xeon − previous) | 965 | 0.380854836211098709688938 | 1.42969780e-14 |
| p1 | 0 × (Xeon − previous) | 1,504 | 0.380854836211084822905847 | 2.81837611e-14 |
| p2 | 1.35 × (Xeon − previous) | 2,660 | 0.380854836210182926601934 | 9.30080065e-13 |
| p3 | 2.4 × (Xeon − previous) | 3,658 | 0.380854836209199829435128 | 1.91317723e-12 |
| p4 | 0.88 × (Xeon − previous) | 3,660 | 0.380854836209342504942723 | 1.77050172e-12 |
| p5 | 2.25 × (p2 − Xeon) | 2,705 | 0.380854836209304809275140 | 1.80819739e-12 |
| p6 | 4.5 × (p2 − Xeon) | 3,368 | 0.380854836209035474666112 | 2.07753200e-12 |
| p7 | 1 × (p6 − Xeon) | 1,762 | 0.380854836208819469601639 | 2.29353707e-12 |

The two control runs reused the released adjacent-transfer optimizer. The run with final M2 weights retained the original Xeon witness. The other control used early shift weights and a wider bridge tolerance. Its exact gain over Xeon was zero. Logs retain the intermediate diagnostics, including temporarily worse maxima.

The winning schedule was **p7**. Its last exact change moved 3,812,281 integer units from cell 197,946 to cell 13,827, indexed from zero, for an extra 9.37764766e-19. See `transfer.json` for the slope and gap and the sections above for the update, projection, rounding and acceptance rules.

## Optional search replay

Compile the helper and set the thread variables as shown above. The numerical search depends on the platform. This run used an Apple M2 Pro, Python 3.13.12, NumPy 2.5.1 and SciPy 1.18.1. The released verification target is the exact witness, independent of whether the same floating-point trajectory is repeated. For a fast test of the final move, use the bundled intermediate directly.

```sh
uv run --no-project --with gmpy2==2.3.2 python -B -O -I finish.py inputs/search-output.u128le.xz replay-final.u128le.xz > replay-transfer.json
cmp transfer.json replay-transfer.json
cmp winner.u128le.xz replay-final.u128le.xz
```

The optional standard-library transfer check runs with `uv run --no-project python -B -O -I inspect_move.py`. It reconstructs the parent from the winner and confirms its raw bytes, slope and exact gain.

The longer numerical replay can be run separately.

```sh
uv run --no-project --python 3.13 --with numpy==2.5.1 --with scipy==1.18.1 --with gmpy2==2.3.2 python -B search.py p7 replay-search.u128le.xz
uv run --no-project --with gmpy2==2.3.2 python -B -O -I finish.py replay-search.u128le.xz replay-winner.u128le.xz
uv run --no-project --with python-flint==0.9.0 --with gmpy2==2.3.2 python -B -O -I verify.py replay-winner.u128le.xz
```

See [input provenance](inputs/README.md) for all supplied heights and weights. The preparation run reproduced p7 from the bundled p6 array on the same platform. The raw SHA-256 of that intermediate p7 output was `0e079e76849d7014126bdffe5026b7afcbbccad1c316c4753ee47eecd8ca81e2`.
