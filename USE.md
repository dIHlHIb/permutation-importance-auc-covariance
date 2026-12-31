# Comparing two feature drops

A positive covariance makes a shared permutation preferable for estimating the **difference** of the two importances. A negative one favors independent permutations. For estimating the mean gap alone, the exact means already solve the problem. The design choice matters when planning or auditing a repeated-shuffle workflow.

## From a predictor

Run this example next to [auc.py](auc.py). The adapter accepts dense rows, binary labels, two zero-based feature indices and a callable taking a list of rows and returning one real score per row, larger for the positive class. The model stays fixed. For a fitted classifier the callable could return the positive-class probability column.

```python
from auc import tables, choose, pair, quick

def predict(rows):
    return [-1 if special else f + g for f, g, special in rows]

h = 5000
data = [[0,0,0]]*(h-1) + [[1,1,0]]*h + [[0,1,1]]
labels = [0]*(h-1) + [1]*h + [0]
p, X, m, Y = tables(data, labels, 0, 1, predict)
print(choose(p, X, m, Y))
xy = pair(p, X, m, Y)
vx = pair(p, X, m).covariance
vy = pair(p, Y, m).covariance
shared = vx + vy - 2*xy.covariance
independent = vx + vy
print(float(independent / shared))
```

The score rule fits in a small decision tree. Before shuffling, all positives score 2, ordinary negatives 0 and the exceptional negative scores −1. Baseline AUC is 1. Each feature drop therefore has mean one minus its shuffled mean. Only the exceptional row has different feature values. The paired donor types are $(0,0),(1,1),(0,1)$ with counts $4999,5000,1$.

Under either shuffle the only losses are from ties between positives receiving a zero and ordinary negatives receiving a one. With counts $a,b$ the drop is $ab/(2h^2)$. With the same permutation, the two scores agree at every ordinary receiver except possibly the destination of the exceptional donor, because the rule adds the two features. Many of the random changes to the two drops cancel in their difference.

[demo.py](demo.py) checks an independent calculation. Place the exceptional donor in one of the three receiver groups. Let their remaining capacities be $A,B,E$. For each $e\in\{0,\ldots,E\}$ and $r$ choose $r$ ordinary one donors in the positive group, $h-e-r$ in the ordinary negative group and $e$ in the exceptional group. Multiply the number of possible exceptional destinations by $\binom{A}{r}\binom{B}{h-e-r}\binom{E}{e}$. The total weight is $2h\binom{2h-1}{h}$. Summing the two tie counts, their squares and their product with these weights gives the same exact moments.

## When sharing hurts

Take two positives with $(f,g)=(0,0)$ and two negatives with $(1,1)$. Score by $f-g$. With one shared shuffle the two score vectors are negatives of one another, so their AUCs add to one. The first AUC varies, since leaving both groups in place gives $1/2$ while exchanging them gives 1. If its variance is $v>0$, the gap has variance $4v$ under sharing and $2v$ under independent shuffles. This is the largest possible inflation for any two tables, by Cauchy–Schwarz and $2\sqrt{v_Xv_Y}\le v_X+v_Y$.

## Supplying tables directly

* `X[i][a]` is the score for receiver i after replacing only the first feature by a value of type a. `Y[i][a]` replaces only the second feature. Put the p positives first in both tables. The order of donor types is arbitrary but must agree across both. `m[a]` counts original donor identities of that type. A diagonal assignment is allowed.
* `tables` groups equal pairs of hashable input values and calls the predictor twice per occupied pair. This assumes Python equality implies interchangeable predictions at every receiver. Use `tables(data, labels, f, g, predict, compress=False)` to keep one column per donor when unsure. For example, Python equates the two signed zeros and a predictor may distinguish them. The uncompressed version has $K=n$.
* Supply precomputed tables when many values have identical effects. For trees, group by the pair of threshold bins, treating missing branches correctly. Never merge bins merely because their average predictions match. Never match two independently sorted columns. A sufficient condition for merging is equality of both full score columns. Use ordinary Python integers for `p` and the multiplicities.
* Supply finite, totally ordered scalar scores. Fractional outputs are exact for the order and ties supplied. Roundoff in prediction can change that order. Use deterministic row-by-row predictions with the same preprocessing as in the actual permutation experiment.
* `pair(p,X,m,Y)` returns exact means of the shuffled AUCs and the covariance split into the best additive projection and its interaction remainder. Omitting Y gives the variance for X. Subtract each mean from its fixed baseline for an importance drop. `quick` has the same input convention, returns the same means, and reports the proxy covariance and individual error cap. The cap is absent below four rows. `choose` returns a certified covariance interval or an exact value when needed.
* If you use independent draws, the covariance term between shuffles is zero. This presumes independent random permutations, with the data and model held fixed. Do not apply these numbers to bootstrap samples, subsampled rows, grouped shuffles, or a change in fitted model.

If there are almost as many joint types as rows, exact computation can be expensive. Check the type count before constructing the tables. The design certificate in `choose` can avoid the quadratic dependence on that count, but the input tables themselves may still be large.
