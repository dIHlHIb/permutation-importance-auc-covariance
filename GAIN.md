# A single disagreeing row can change the variance by a linear factor

For the [two-feature rule](USE.md) with $h$ positives and $h$ negatives, $h\ge4$, put $R_h$ equal to the variance of the gap under independent permutations divided by its variance under a common permutation. Then
$$
 h < R_h = \frac{8h^5-18h^4+2h^3+12h^2-3}{(2h-3)(4h^3-4h^2+1)} < h+\frac14.
$$
Moreover $R_h-h\to 1/4$. This constant is sharp for this family. There is no finite upper bound of this kind for general score tables. Identical nonconstant shuffled AUCs can cancel exactly.

The score rule is $f+g$ except on one flagged row, where it is $-1$. The positives have $(f,g)=(1,1)$, the $h-1$ ordinary negatives have $(0,0)$, and the flagged negative has $(0,1)$. Write $U_t$ for the number of cross-class ties after shuffling a feature with $t$ ones, hence $z=2h-t$ zeros. Its AUC drop is $U_t/(2h^2)$, so the common scaling cancels. The two features use $t=h,h+1$.

There are $h(h-1)$ possible ties. Each requires zero at a specified positive and one at a specified ordinary negative. Thus with $k=2h-1$,
$$
 M_t=E U_t=\frac{(h-1)zt}{2k}.
$$
Given such a tie, count all possible second ties, allowing the original one. Sharing its positive leaves $h-2$ ordinary negatives, sharing its negative leaves $h-1$ positives, and otherwise we choose one of each. Consequently
$$
 E U_t^2=M_t\left(1+\frac{(h-2)(t-1)+(h-1)(z-1)}{2h-2}
 +\frac{(h-1)(h-2)(t-1)(z-1)}{(2h-2)(2h-3)}\right).
$$
Under independent permutations the variance of the difference is the sum of the two variances.

With a shared shuffle, condition on the destination of the unique $(0,1)$ donor. At a positive it removes one potential source of ties when passing from $f$ to $g$. The difference $U_h-U_{h+1}$ is then the number of ones at ordinary negatives. At an ordinary negative the difference is minus the number of zeros at positives. At the flagged receiver it vanishes.

In the first two cases the squared difference has the same expectation. On $k$ remaining positions, count hits in $h-1$ draws with $h$ marked or in $h$ draws with $h-1$ marked. Counting single hits and ordered pairs gives
$$
 \frac{h(h-1)}{k} + \frac{h(h-1)^2(h-2)}{k(k-1)} = \frac{h^2(h-1)}{2k}.
$$
Multiplying by $k/(2h)$ gives the second moment $h(h-1)/4$. Subtract $(M_h-M_{h+1})^2$ for variance.

Multiply both variances by $4k^2(k-2)/(h-1)$. Expansion gives the numerator $N$ and positive denominator $D$ of the displayed ratio. With $x=h-4$,
$$
 N-hD=2x^4+22x^3+82x^2+115x+41,\quad
 (4h+1)D-4N=20h^3-28h^2-10h+9.
$$
Both are positive and the latter has degree less than $D$. This proves the interval and limit. The [Lean calculation](Gain.lean) checks the polynomial reduction and inequalities. [The placement count](demo.py) separately sums the actual allocation distribution for the large example.
