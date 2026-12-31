# What is checked

Run `python3 -B replay.py` in this directory. Use Python 3.9+ on macOS or Linux, Lean 4.19.0 and a prebuilt matching Mathlib. Set `MATHLIB_ROOT` to the checkout with its existing Lake build, or supply `LEAN_PATH` for the library and dependencies. The environment variable `LEAN` can select the installed executable. With those prerequisites the command works offline. No predictor library is needed.

## Exhaustive attacks

[oracle.py](oracle.py) lists all permutations of distinct identities for every input in the suite. It compares scores directly for both the AUC and the row proxy. For the best additive projection it averages the observed AUC conditionally on each assignment and checks the residual against every assignment indicator. This verifies the normal equations even when the additive fit has several coefficient representations.

The conditional-mean reconstruction used there is easy to check. Subtract the overall mean from each conditional mean to form a matrix $C$. Both margins vanish. Given $\pi(i)=a$, the expected sum of its selected entries is $C_{ia}+C_{ia}/(n-1)$. Hence multiplying the selected sum by $(n-1)/n$ and adding the overall mean gives the projection.

[check.py](check.py) compares all these moments with the fast algorithms by equality of rational numbers. The test population is a count of inputs including any overlap between suites.

* Every ternary score table on four rows with two types, all positive counts 1–3 and both type sizes positive, up to receiver order within class.
* Every pair of tables on two positives and two negatives with two equally frequent types and two overlapping score alphabets. X uses 0,1 on positives and 1,2 on negatives. Y reverses those alphabets. Rows are ordered jointly within class. Using only 0,1 in both classes would make the comparison additive and miss the interaction.
* Seeded tables and complements, constant columns, distinct donors, imbalanced classes and small cyclic constructions. The full enumeration suite contains 4, 12, 33,506, 32, 41, 2 and 3 table pairs at sizes 2 through 8 respectively. Only the specified four-row families are exhaustive over tables.
* Additional checks split multiplicities into separate identities, swap tables, test wrong input shapes and compare odd cyclic constructions through 42 rows with the formula. The two tables with every row equal to $(0,1)$ and $(1,0)$ respectively give opposite centered AUCs. Sharing doubles the variance of the difference there. These tests also check the sign decision.
* An adapter check in [check.py](check.py) uses a predictor that distinguishes positive and negative zero. Keeping donor identities with `compress=False` recovers variance $1/12$ for the first shuffle and zero covariance with the other.
* [demo.py](demo.py) checks the large constructed example by combinatorial weights independent of the rank implementation. It also tests the variance ratio at every class size from 4 through 100. See [the use guide](USE.md).

Two shortcuts fail. The proxy and optimal projection variances can differ. Even the optimal projection alone misses $1/24$ in the balanced four-row construction. Also, using the sign of the proxy covariance directly can select the wrong design. In the four-row sign test in [check.py](check.py) the proxy gives $5/768$ while the true covariance is $-1/192$. The interval includes zero and `choose` correctly switches to exact calculation. These tests can falsify the claims but cannot prove the general theorem.

## Formal boundary

The Lean files use rational arithmetic. This suffices because the score order determines integer win and tie counts. Replay promotes Lean warnings to errors and checks the axiom lists against only `propext`, `Classical.choice` and `Quot.sound`.

| File | Checked statements |
|---|---|
| [Overlap.lean](Overlap.lean) | For arbitrary finite indices and centered donor matrices, summing out a third or fourth distinct donor gives the signed and transposed products in Section 2. The theorem `gram` proves the denominator-cleared formula (3) from the additive decomposition of one kernel and the supplied projection formula for the other. |
| [Bound.lean](Bound.lean) | The block inequality telescopes for lists of arbitrary length. The overlap numerator splits, obeys the interaction cap under the stated norm conditions, and combines with the diagonal and correction estimates to prove `shuffleError`. There $b=pq$, $c=\sum m_t^3$, and $v+w$ is the unnormalized error variance. |
| [Sharp.lean](Sharp.lean) | On all six equiprobable two-type orders, the centered residual is orthogonal to assignment indicators and the variances are $1/8,1/12,1/24$. Each order represents four permutations. These two theorems use no axioms. |
| [Gain.lean](Gain.lean) | Expands the scaled tie-count variance polynomials and verifies positivity of the denominator and both inequalities for all $h\ge4$. The reduction to these polynomials is given in [the counting proof](GAIN.md). |

The formalization covers the algebraic core. In particular, `gram` takes $n$ as a parameter and assumes the displayed projection identity. In `shuffleError` the overlap equation, additive correction estimate, loss estimate and rank estimate are hypotheses on rational numbers. The written proof supplies the permutation-to-sum reduction, the projection hypotheses, Cauchy–Schwarz estimates, reduction to binary staircases, general cyclic construction and complexity proof. The Python implementation is checked by independent computations. There is no formal equivalence proof between Python and Lean.

## Recorded replay before the adapter revision

The log predates the optional identity-preserving adapter and its signed-zero test. The covariance and bound algorithms and the Lean sources are unchanged.

[Full output](run.txt) from one serial offline run with Lean 4.19.0 on macOS arm64 and prebuilt libraries shows **52.95 seconds**, including all tests and the axiom checks. The maximum child lifetime physical footprint plus the driver's peak was **219.3 MiB**. The distinct peak child resident-set reading was **1,185.2 MiB**. On macOS the driver queries its own and its completed children's [lifetime physical footprint field](https://github.com/apple-oss-distributions/xnu/blob/main/bsd/sys/resource.h) before reaping each child. It sums the two peaks conservatively because there is only one active child at a time. Other systems may only report resident size. Timings are observations on one system and exclude dependency installation.
