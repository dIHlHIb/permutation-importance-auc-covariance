# Proof

Use the notation of the [statement](STATEMENT.md). All sums count donor identities, even when many have identical columns. The proof below assumes $n\ge4$. For the two smaller sizes at most six permutations suffice.

## 1. Removing the additive part

Write $K_{ij}(a,b)=h(X_{ia},X_{jb})$ for $i\in P,j\in N$. For the moment omit $a=b$. For any such matrix $K$, denote the row sums by $r_a$, column sums by $c_a$ and total by $M$. Define
$$
 \mu=\frac{M}{n(n-1)},\quad
 \alpha_a=\frac{(n-1)r_a+c_a-M}{n(n-2)},\quad
 \beta_a=\frac{(n-1)c_a+r_a-M}{n(n-2)}.
$$
Set $G(a,b)=K(a,b)-\mu-\alpha_a-\beta_b$ off the diagonal and $G(a,a)=0$. Both coefficient vectors sum to zero. The two equations $(n-1)\alpha_a-\beta_a=r_a-M/n$ and $(n-1)\beta_a-\alpha_a=c_a-M/n$ show that all row and column sums of $G$ vanish. Thus this splits $K$ orthogonally into constant, centered additive and interaction spaces for the off-diagonal inner product. The two pieces of the additive term need not be mutually orthogonal.

Sum the $\alpha$ vectors at each positive receiver and the $\beta$ vectors at each negative receiver to get a table $U$ with row sums zero. Then
$$
 pq A_X=\sum_{ij}\mu_{ij}+\sum_i U_{i,\pi(i)}+\sum_{ij}G_{ij}(\pi(i),\pi(j)).
$$
The first term is the mean. Single draws and ordered pairs are uniform. Each interaction has zero conditional mean given *any one* assignment. For an endpoint this is a zero margin. For an outside receiver, removing its donor deletes one row and column of total zero, whose intersection is zero. Thus all interactions are orthogonal to every additive statistic, so the first two terms really give the least-squares projection.

Use primes for the second experiment. The covariance of the two additive sums is
$$
 V_1=\frac{1}{n-1}\left(\sum_{ia} U_{ia} U'_{ia}
 -\frac1n\sum_a\Big(\sum_i U_{ia}\Big)\Big(\sum_i U'_{ia}\Big)\right).
$$
Indeed the equal-receiver products carry weight $1/n$. For two different receivers summing over unequal donors leaves minus the equal-donor product by zero row sums, with weight $1/[n(n-1)]$. This also works for any row-centered table, including the proxy.

## 2. Three possible overlaps

Decompose each $G$ into $G_s=(G+G^T)/2$ and $G_a=(G-G^T)/2$. Use the ordinary sum-of-products inner product. For either subscript $e$ define
$$
 D_e=\sum_{ij}\langle G_{ij,e},G'_{ij,e}\rangle,
 \qquad T_e=\langle\sum_{ij}G_{ij,e},\sum_{ij}G'_{ij,e}\rangle .
$$
Define $R_e$ by summing the inner products of incident sums over all receivers, positive and negative, always keeping the positive coordinate first. For example the positive contribution is $\sum_i\langle\sum_jG_{ij,e},\sum_jG'_{ij,e}\rangle$. Put $D=D_s+D_a$ and $R=R_s+R_a$.

Given two kernels $F,H$ from the first and second experiments, we can sum over distinct donor assignments directly. Write $(n)_k=n(n-1)\cdots(n-k+1)$.

* The same receiver pair contributes $\langle F,H\rangle/(n)_2$.
* One shared receiver contributes $-\langle F,H\rangle/(n)_3$. If its donor is $a$ and the first other donor is $b$, the sum of $H(a,c)$ over $c$ outside $a,b$ is $-H(a,b)$. For a shared negative use the columns.
* For disjoint receivers the contribution is $\langle F,H+H^T\rangle/(n)_4$. Removing rows and columns $a,b$ from $H$ leaves total $H(a,b)+H(b,a)$ by inclusion and exclusion. Symmetric and skew matrices are orthogonal.

The incident sums count an identical pair twice. Subtracting them from the unrestricted sums and adding back identical pairs gives the disjoint sum. Hence the interaction covariance is
$$
 V_2=\frac D{(n)_2}-\frac{R-2D}{(n)_3}+\frac{2(T_s-R_s+D_s)}{(n)_4}
 = \frac{D_s-R_s/(n-2)+2T_s/((n-1)(n-2))}{n(n-3)}
   +\frac{D_a-R_a/n}{(n-1)(n-2)} .
$$
The desired covariance is $(V_1+V_2)/(pq)^2$.

For a variance all these contractions are sums of squares. By Cauchy–Schwarz on each side of the bipartition, $R_s\ge (1/p+1/q)T_s\ge 2T_s/(n-1)$. Since $(n-1)(n-2)=n(n-3)+2$, this gives
$$
 0\le V_2\le D/[n(n-3)]. \tag{1}
$$
This coefficient is attained by ROC comparisons in Section 5.

## 3. From product donors to distinct donors

Now restore the diagonal of the **raw** $K_{ij}$. For each pair subtract its full row and column means and add back its full grand mean to get $F_{ij}$. Write $E_0=\sum_{ij}\|F_{ij}\|^2$. Summing the subtracted row and column functions gives exactly the proxy in the statement after adjusting its constant. Thus $pq(A_X-L_X)$ is the centered sum of the $F_{ij}$ evaluated at the actual assignments.

On deleting the diagonal and applying Section 1 to $F_{ij}$ we recover the same $G_{ij}$, as the two raw inputs differ by additive terms. Let $m$ be the mean diagonal entry of one $F$, and $e(a)=F(a,a)-m$. Its off-diagonal margins are both $-F(a,a)$, so $\alpha=\beta=-e/(n-2)$ and $\mu=-m/(n-1)$. The sum of $(e(a)+e(b))^2$ over $a\ne b$ is $2(n-2)\sum_a e(a)^2$. Consequently, removing the diagonal and the additive projection costs
$$
 \|F\|^2-\|G\|^2
 = n m^2+\frac{n m^2}{n-1}+\frac{n}{n-2}\sum_a e(a)^2 .
$$
Put $Z=\sum_{ij,a}e_{ij}(a)^2$. It follows that $(n-2)(E_0-D)\ge n Z$.

Let $W$ be the variance of the additive correction from these $e$'s. Dropping the column correction in $V_1$ gives an upper bound. At each positive receiver square the sum of its $q$ terms using Cauchy–Schwarz, and at each negative use $p$ instead. Since $p+q=n$,
$$
  (n-1)(n-2)^2 W\le n Z.
$$
Thus $n(n-3)W\le E_0-D$. Orthogonality and (1) now give
$$
 n(n-3)(pq)^2 E[(A_X-L_X)^2]=n(n-3)(V_2+W)\le E_0 . \tag{2}
$$
In particular, the proxy need not be the best projection. This step pays for that difference with the loss on the missing diagonal.

## 4. Rank energy

A half-tie matrix is the average of the strict and weak comparison matrices. Full centering is linear and squared norm is convex, so it suffices to treat either binary matrix. Sort its positive donor scores increasingly and keep each type contiguous. The sets of ones in the rows are nested. Write their lengths as $r_i$ for $1\le i\le n$, their average as $\bar r$ and the column lengths as $c_j$. Here $i,j$ label donors within **one** comparison. Counting ordered pairs of ones in each column yields
$$
 \sum_j c_j^2=\sum_{i,k}\min(r_i,r_k)=\sum_i(2(n-i)+1)r_i.
$$
With $d_i=r_i-\bar r$, the norm after full centering therefore satisfies
$$
 n\|F\|^2=n\sum_i r_i-\sum_i r_i^2-\sum_j c_j^2+(\sum_i r_i)^2/n
 =\sum_i((2i-1-n)d_i-d_i^2).
$$

A block of $m$ equal rows following $l$ earlier rows contributes $m((x+m)d-d^2)$, where $x=2l-n$. By a square,
$$
 24m((x+m)d-d^2)+2m^3\le (x+2m)^3-x^3 .
$$
The gap is $6m(x+m-2d)^2$. This telescopes over the blocks from $-n$ to $n$. Using the stated donor types gives $12n\|F\|^2\le n^3-\sum_t m_t^3$. There are $pq$ comparisons. Substitution in (2) proves the claimed bound. The best projection cannot have larger error. The standard-deviation assertions follow from the triangle inequality for centered random variables.

## 5. Sharpness with actual scores

Let $p=q=k\ge2$, $n=2k$, and give each residue $a$ modulo $k$ two donor identities. Let $[x]_k$ denote the least nonnegative residue. Index the rows on each side by residues $u,v$ and take scores
$$
 X^+_{u,a}=2[a+u]_k,\qquad X^-_{v,a}=2[v-a]_k+1.
$$
There are no ties between the two classes. With $r=[a+u]_k$, $s'=[v-b]_k$ the comparison is $[r>s']$. Subtracting its full row mean $r/k$ and column mean $(k-1-s')/k$, and adding $(k-1)/(2k)$ gives
$$
 F_{uv}(a,b)=\psi([a+b+u-v]_k),\quad
 \psi(0)=-\frac{k-1}{2k},\quad
 \psi(t)=\frac{k+1-2t}{2k}\quad (1\le t<k).
$$
These $k$ values are equally spaced about zero with mean square $c_k=(1-k^{-2})/12$. All matrices are symmetric. At every receiver their incident sum is zero, entry by entry, since the opposite row ranges over all shifts. Deleting the diagonal and projecting preserve these cancellations. In particular $R_s=T_s=0$, the additive correction vanishes, and (1) is equality.

* For $k=2$ the diagonal is constant within each comparison, with magnitude $1/4$. Each $\|F\|^2=1$ and Section 3 gives $\|G\|^2=2/3$. Hence $D=8/3$ and $V_2/(pq)^2=1/24$. The four-row example attains the coefficient in (1) with nonzero interaction.
* For every odd $k\ge3$, doubling permutes residues. The diagonal has mean zero and squared norm $nc_k$. Each $\|G\|^2=n^2c_k-n^2c_k/(n-2)$. Consequently
$$
 E[(A_X-L_X)^2]=\frac{n c_k}{(n-2)pq}
 =\frac{n-3}{n-2} C.
$$
The ratio tends to one. This also proves sharpness for the best additive projection. Negating every score gives $A_Y=1-A_X$, so the factor two in the two-radius root-mean-square bound for the difference is attained in the same limit. This last argument concerns the approximation error, not necessarily the difference of standard deviations.
