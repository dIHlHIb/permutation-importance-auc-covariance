# Exact ROC-AUC uncertainty under a shared feature shuffle

**Sharing the shuffle cuts the variance of a feature-importance gap by a factor of about 5,000.25 in a constructed 10,000-row example.** For this [family of nearly identical features](GAIN.md) with $h$ rows per class, the factor is strictly between $h$ and $h+1/4$ for every $h\ge4$. The excess tends to $1/4$. In another example sharing doubles the variance. The sign of one covariance decides which design to use.

Fix a binary test set and a fitted scoring model. Compare two separate feature replacements using the same uniform permutation of donor rows. With $n$ rows and $K$ occupied **joint** donor types, the calculation takes **$O(n K^2\log(2n))$ time and $O(nK)$ space** after the score tables are available. It handles tied scores and repeated donors. It also gives the two means and, by pairing each table with itself, both variances.

The large factor is a variance ratio for two nearly identical features, verified independently by counting placements of a rare donor. It is specific to that design. The quantity measured here is variation from shuffling fixed rows. Training error, uncertainty from collecting new data and causal importance are outside the result.

## Try it with Python 3.9+

From this directory, paste the following into Python. Only [auc.py](auc.py) and the standard library are needed.

```python
from auc import tables, choose, pair

data = [[0, 0], [1, 1], [0, 0], [1, 1]]
labels = [1, 0, 1, 0]
def predict(rows):
    return [f - g for f, g in rows]

p, X, m, Y = tables(data, labels, 0, 1, predict)
result = pair(p, X, m, Y)
print(result.mean_x, result.mean_y, result.covariance)  # 5/6 1/6 -7/288
print(choose(p, X, m, Y).design)                        # independent
```

## Use your fitted model

Use dense test rows `data`, matching labels `labels` containing both 0 and 1, and two zero-based column numbers. Here is the full call for a binary classifier accepting lists of rows. Supply your fitted `model`, data and labels, and change `f, g` as needed. For other models replace `predict` with a function returning one finite scalar per row, larger for class 1. Keep preprocessing fixed and predictions independent of other rows in the batch.

```python
from auc import tables, choose, pair

f, g = 0, 1
positive = list(model.classes_).index(1)
def predict(rows):
    return [probs[positive] for probs in model.predict_proba(rows)]

p, X, m, Y = tables(data, labels, f, g, predict)
result = pair(p, X, m, Y)
vx = pair(p, X, m).covariance
vy = pair(p, Y, m).covariance
print(result.mean_x, result.mean_y, result.covariance)
print("gap variance, shared", vx + vy - 2 * result.covariance)
print("gap variance, independent", vx + vy)
```

The means are shuffled AUCs. Subtract each from the fixed baseline AUC for the expected drop. This covers unweighted binary AUC on all rows with an unrestricted uniform permutation, including fixed points. See [the worked example](USE.md) for the table format and design choices.

Check $K$ before using a large dataset. By default `tables` calls the model on $2K$ batches of $n$ rows and groups hashable value pairs by Python equality. Equal pairs must have identical effects at every receiver. When unsure, pass `compress=False` to `tables` to retain every donor ($K=n$). Exact work can then grow as $n^3\log(2n)$.

If all you need is the design, use `choose` alone after `tables`. It tries a cheaper, certified interval and computes the exact covariance when the interval contains zero or $n<4$. With $q=n-p$ negatives and $n\ge4$, the cheap row-additive substitute $L$ for the actual AUC $A$ satisfies
$$
 \mathbb E[(A-L)^2] \le
 \frac{n}{12(n-3)pq}\left(1-\sum_t (m_t/n)^3\right).
$$
The coefficient $1/12$ is best possible uniformly, even for balanced labels. The cheap calculation takes $O(nK\log(2n))$ time. When the two features together distinguish every donor, $K=n$ and the exact method can be expensive.

## Read and verify

[Statement](STATEMENT.md) · [Proof and sharpness](PROOF.md) · [Algorithm](ALGORITHM.md) · [Variance ratio](GAIN.md) · [Prior work](RELATED.md) · [Checks and formal scope](CHECKS.md)

With Python 3.9+, Lean 4.19.0 and a matching prebuilt Mathlib available, run from this directory

```sh
python3 -B replay.py
```

[Setup and coverage](CHECKS.md) describe the environment. The command audits the [overlap and Gram formulas](Overlap.lean), [bound](Bound.lean), [finite equality case](Sharp.lean) and [variance ratio algebra](Gain.lean), compares exact calculations with all permutations on 33,600 small inputs and checks the 10,000-row example. The Lean proofs cover the algebraic core. The reduction from shuffles, general sharpness family and running time have written proofs.

*Written and checked with heavy use of AI systems. An AI reader separate from the author reviewed it and rewrote parts. No human expert or journal has reviewed it.*

**Licence.** MIT, see [LICENSE](LICENSE). The external tools and libraries used for verification have their own licences.
