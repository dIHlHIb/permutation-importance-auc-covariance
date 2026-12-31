# Computing the contractions without receiver pairs

Read [the proof](PROOF.md) for $K,G,r,c,M,U,D,R,T$. Here $K$ in a complexity expression denotes the number of occupied joint types. Each column of the input specifies the scores for all receivers and has multiplicity $m_a$. Distinct donor identities of one type can be assigned to different rows.

## One-dimensional ranks

For the cheap calculation, sort all row-type scores, weighted by type multiplicity. At a positive entry count negative weight below plus half the tied weight. At a negative entry count positive weight above plus half the tied weight. Dividing by $n$ gives the row scores in the statement. Center each row by its weighted mean and use $V_1$ from the proof with the factor $(pq)^{-2}$. To compute the true mean separately, sum the positive counts times their own type weights. This includes equal donors. Subtract for each type $a$ its multiplicity times the ordinary positive-negative comparison sum when **both** classes receive $a$. The remaining total has denominator $pq n(n-1)$. The scores need $O(n K\log(2n))$ time since $K\le n$. The additional $K$ single-type ranks fit that budget.

## Raw Gram products

Use $K,L$ for two raw comparison matrices with the diagonal zeroed. Write $K^\circ,L^\circ$ for their Section 1 interactions. Orthogonality gives $\langle K^\circ,L^\circ\rangle=\langle K,L^\circ\rangle$. Substitution gives
$$
 \langle K,L\rangle-
 \frac{(n-1)(r\cdot r'+c\cdot c')+r\cdot c'+c\cdot r'}{n(n-2)}
 +\frac{MM'}{(n-1)(n-2)} . \tag{3}
$$
For the transposed product transpose $L$, exchanging $r',c'$. Half the sum and half the difference give respectively the symmetric and skew inner products. These identities commute with addition of raw kernels and are bilinear across the two experiments.

### Incident and grand sums

For every type pair $a,b$, assign $a$ to all positives and $b$ to all negatives for a rank calculation. One sort produces every incident sum of comparisons for that donor pair. Summing just the positive entries gives the grand sum. Repeat for the other experiment and reverse order. This yields the raw products for $R,T$, plus the margins used for $U$ and the true means.

Specifically, weight a product at $a,b$ by $m_a(m_b-[a=b])$. For the row margin of one identity of type $a$ the weight is $m_b-[a=b]$. Use $m_a-[a=b]$ for the column margin of one identity of type $b$. Keep the all-receiver margins in $O(nK)$ space. Process both orientations together to accumulate the transposed product before discarding the per-pair data. Total time is $O(n K^2\log(2n))$.

### Identical receiver pair in both comparisons

This is the remaining cost, computing $D_s,D_a$. The direct approach builds a matrix for each of $pq$ receiver pairs. Instead write the unmasked product as
$$
 h(X_{ia},X_{jb}) h(Y_{ic},Y_{jd})
$$
with identity slots $a,b,c,d$. Use the following requirements, always also imposing $a\ne b,c\ne d$.

| Term of (3) | Equalities required |
|---|---|
| raw product | $a=c,b=d$ |
| transposed raw product | $a=d,b=c$ |
| $r\cdot r'$ | $a=c$ |
| $c_K\cdot c_L$ (column sums) | $b=d$ |
| $r\cdot c'$ | $a=d$ |
| $c_K\cdot r'$ | $b=c$ |
| $MM'$ | none |

To impose the two inequalities, include the unrestricted sum, subtract each additional equality separately, and add their conjunction. Merge equality blocks transitively. There are at most 15 distinct partitions of four slots. For a partition, **different blocks may use the very same identity**. Thus an independent type choice for each block, with one multiplicity factor per block, implements exactly the required sum.

Partition the slots into positive $a,c$ and negative $b,d$. Fix the types of the $s$ blocks touching both sides. Expand remaining positive-only choices into weighted points $(X_{ia},Y_{ic})$ for all $i$, and likewise negative-only choices into $(X_{jb},Y_{jd})$ for all $j$. Apply the mixed-block weights once outside. The two lists are now independent. There are at most $2-s$ free blocks on **each** side, so over all choices the number of points is $O(nK^s K^{2-s})=O(nK^2)$.

Sum the product of the two comparisons over the Cartesian product by sorting on the first coordinate and maintaining a Fenwick tree of negative weights on ranks of the second. Query a positive point for weight below plus half of tied weight. Average the query before and after inserting all negatives tied in the first coordinate. This gives exactly half credit in either tie and quarter credit in a double tie.

The lists need not be stored in full. For each choice of mixed types, sort events only for the first coordinate, at most $nK$ events. Expand free second coordinates at insertion or query time. The second-coordinate ranks come from the $nK$ supplied scores. Initializing the tree of size $O(nK)$ for every mixed choice could cost $O(nK^3)$ when $s=2$. Reuse the tree, clearing only touched indices, or compress the second-coordinate ranks locally when fixed. The implementation clears touched indices. Each update has positive weight, so each touched index enters the clearing list once. This proves the stated time and space bounds.

## Integer arithmetic

The code doubles comparisons, so raw products carry a factor four. It uses weighted integer ranks, then exact rational arithmetic for the final normalizations. Multiplicities sum to $n$, all comparison values are bounded and there are a fixed number of sums and products over polynomially many choices. Common denominators depend only on $n,p,q$, giving the stated bit bound. No subtraction of nearby floating-point second moments is required.

## Certifying a design before the exact sweep

Write $A_X=L_X+E_X$ and similarly for $Y$. Each $E$ has mean zero. By expanding covariance into four terms and using Cauchy–Schwarz, with the common cap $C$,
$$
 |\mathrm{Cov}(A_X,A_Y)-\mathrm{Cov}(L_X,L_Y)|
 \le \sqrt{C\,\mathrm{Var}(L_X)}+\sqrt{C\,\mathrm{Var}(L_Y)}+C.
$$
The function `choose` rounds both square roots upward to multiples of $10^{-18}$ using integer arithmetic. A strictly positive interval certifies sharing and a strictly negative one certifies independent draws. Otherwise it computes the exact covariance, including the possible zero case. Indeed a common shuffle changes the variance of the gap by minus twice the covariance. For $r$ independent repetitions of a design the variance of its mean gap is the single-repetition variance divided by $r$. This compares two specified designs and says nothing about variance-minimizing couplings among all joint laws.
