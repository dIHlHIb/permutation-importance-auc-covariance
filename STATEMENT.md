# Exact shuffle covariance and a sharp additive approximation

Fix a binary test set with $p>0$ positive and $q>0$ negative rows, $n=p+q$. For a scoring experiment $X$, let $X_{ia}$ be the score of row $i$ if given donor $a$. Each entry must be fixed before the shuffle. Write
$$
 h(x,y)=[x>y]+[x=y]/2,\qquad
 A_X(\pi)=\frac{1}{pq}\sum_{i\in P,j\in N}h(X_{i,\pi(i)}, X_{j,\pi(j)}).
$$
Here $\pi$ is uniform on all permutations of the $n$ donor identities, fixed points included. $Y$ is another such table using **the same** $\pi$. A donor is one original row. Its values for two different features stay paired across the two experiments. If the reported importances are fixed baselines minus these AUCs, their covariance is unchanged.

## Exact result

Given the two score tables in $K$ joint column types with positive integer multiplicities summing to $n$, the means, variances and covariance can be computed exactly in
$$
 O(n K^2\log(2n))\text{ time and }O(n K)\text{ space}.
$$
Each type specifies both columns. Equal types may be left separate, so $K=n$ always works. Count comparisons of scores and arithmetic on integers of $O(\log(2n))$ bits as unit operations. Model calls and construction of the input tables are separate. No smoothness, no tie restrictions and no distribution on the scores are required.

## Cheaper calculation

Replace the two donors in each comparison by independent uniform draws just to make row scores. Evaluate those row scores on the actual permutation. More precisely, set

$$
 b_i^X(a)=
 \begin{cases}
 \displaystyle n^{-1}\sum_{j\in N,b} h(X_{ia},X_{jb}) & i\in P,\\
 \displaystyle n^{-1}\sum_{j\in P,b} h(X_{jb},X_{ia}) & i\in N .
 \end{cases}
$$

Write $B_X=(pq)^{-1}\sum_i b_i^X(\pi(i))$ and $L_X=E A_X+B_X-E B_X$. One can compute the true AUC means and the covariance matrix of the $L$'s in $O(nK\log(2n))$ time and $O(nK)$ space.

For $n\ge4$ and type sizes $m_t$, put $s=1-\sum_t(m_t/n)^3$. Then
$$
 \mathbb{E}[(A_X-L_X)^2]\le C,\qquad C=\frac{n s}{12(n-3)pq}.
$$
Thus the true shuffle standard deviation lies within $\sqrt C$ of the cheap one. For a difference use $2\sqrt C$, or add the two radii from separate coarser types. This bounds error over the permutation, with no normal approximation. **The factor $1/12$ cannot decrease uniformly**, even on balanced tables. The finite multiplier $n/(n-3)$ is not claimed optimal at each $n$. For the optimal additive projection the same cap bounds the missing variance itself. A separate finite equality example makes the interaction coefficient in the exact calculation sharp.

## Domain

For one feature, types can be the occupied bins of a tree ensemble, including a separate missing bin when needed. For two, use the occupied intersections or supply uncompressed columns. If prediction depends on which other rows are scored in the batch, a fixed row-by-donor table may fail to exist. The formulas address unweighted binary ROC-AUC on all rows under one unrestricted shuffle. They give no sampling confidence interval, no importance under conditional resampling and no causal interpretation.
