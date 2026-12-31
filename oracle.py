"""Small independent attacks. No rank sweeps or donor moment formulas."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product, combinations_with_replacement
from math import factorial
from random import Random


def avg(x):
    return Q(sum(x), len(x))


def cov(x, y):
    return avg([a*b for a, b in zip(x, y)]) - avg(x)*avg(y)


def brute(p, X, m):
    """AUC, independent-donor row proxy and true orthogonal projection."""
    n, q = sum(m), sum(m)-p
    d = [a for a, count in enumerate(m) for _ in range(count)]
    perms = list(permutations(range(n)))
    A, B = [], []
    for pi in perms:
        y = [row[d[a]] for row, a in zip(X, pi)]
        twice = sum((u > v) + (u >= v) for u in y[:p] for v in y[p:])
        A.append(twice)
        one = sum((u > v) + (u >= v) for u in y[:p]
                  for row in X[p:] for b in d for v in [row[b]])
        two = sum((u > v) + (u >= v) for v in y[p:]
                  for row in X[:p] for b in d for u in [row[b]])
        B.append(one+two)
    # Regress A on all assignment indicators using the conditional means.
    # Values scaled by n*n! let us test every normal equation with integers.
    sums = [[0]*n for _ in range(n)]
    for pi, a in zip(perms, A):
        for i, k in enumerate(pi):
            sums[i][k] += a
    tot = sum(A)
    fit = [(n-1)*sum(sums[i][k] for i,k in enumerate(pi))-(n-2)*tot
           for pi in perms]  # centered fitted term plus mean, scaled by n!
    assert sum(fit) == len(fit)*tot
    equations = [[0]*n for _ in range(n)]
    for pi, a, f in zip(perms, A, fit):
        for i, k in enumerate(pi):
            equations[i][k] += a*len(perms)-f
    assert not any(any(row) for row in equations)
    return A, B, fit


def direct(p, X, Y, m):
    n = sum(m)
    a,b,l = brute(p, X, m)
    c,d,r = (a,b,l) if X == Y else brute(p, Y, m)
    u = 2*p*(n-p)
    result = avg(a)/u, avg(c)/u, cov(a,c)/u**2, cov(b,d)/(n*u)**2, cov(l,r)/(factorial(n)*u)**2
    residual = [n*v-w for v,w in zip(a,b)]
    mse = cov(residual,residual)/(n*u)**2
    cap = None if n < 4 else Q(n**3-sum(z**3 for z in m),12*n*n*(n-3)*p*(n-p))
    if cap is not None:
        assert 0 <= mse <= cap, (p,X,m,mse,cap)
        assert 0 <= cov(a,a)/u**2-cov(l,l)/(factorial(n)*u)**2 <= mse
    return result, mse, cap


def cyclic(k):
    X = [[2*((a+u)%k) for a in range(k)] for u in range(k)]
    X += [[2*((v-a)%k)+1 for a in range(k)] for v in range(k)]
    return k, X, [2]*k


def suite():
    # Every ternary four-row, two-type table up to order within classes.
    rows = list(product(range(3),repeat=2))
    for p in (1,2,3):
        for i in range(1,4):
            for P in combinations_with_replacement(rows,p):
                for N in combinations_with_replacement(rows,4-p):
                    X = P+N
                    yield p,X,X,[i,4-i]
    # Every pair with two score choices per label and balanced types,
    # up to simultaneous changes of row order within each class. Use
    # overlapping alphabets so the comparison is genuinely nonlinear.
    rows = list(product(range(2), repeat=4))
    for P in combinations_with_replacement(rows,2):
        for N in combinations_with_replacement(rows,2):
            X = [r[:2] for r in P]+[tuple(t+1 for t in r[:2]) for r in N]
            Y = [tuple(t+1 for t in r[2:]) for r in P]+[r[2:] for r in N]
            yield 2,X,Y,[2,2]
    # Nonbinary thresholds and a donor label per distinct row.
    rng = Random(714)
    for n in range(2,9):
        for p in range(1,n):
            for k in sorted({1,2,n-1,n}):
                if n >= 7 and (k < n or p not in (1,n//2)): continue
                m = [1]*k
                for _ in range(n-k): m[rng.randrange(k)] += 1
                X = [[rng.randrange(5) for _ in m] for _ in range(n)]
                Y = [[rng.randrange(4) for _ in m] for _ in range(n)]
                yield p,X,Y,m
                if n <= 6:
                    yield p,X,[[-z for z in row] for row in X],m
    for k in (2,3,4):
        p,X,m = cyclic(k)
        yield p,X,X,m


def attack(verify=None):
    counts, seen = Counter(), set()
    for p,X,Y,m in suite():
        result, mse, cap = direct(p,X,Y,m)
        if verify is not None: verify(p,X,Y,m,result,cap)
        n = sum(m)
        counts[n] += 1
        if n >= 4 and X == Y and result[3] != result[4]:
            seen.add('unequal')
        if n >= 4 and result[2] < 0: seen.add('negative')
        if n >= 4 and result[2] > 0: seen.add('positive')
    assert len(seen) == 3
    print('enumerated table pairs by n', sorted(counts.items()))
    for k in (2,3,4):
        p,X,m = cyclic(k)
        result,mse,cap = direct(p,X,X,m)
        print('cyclic',k,'variance',result[2],'linear',result[4],'error',mse,'cap',cap)
        assert mse == result[2]-result[4]
        if k==2: assert mse == Q(1,24)
        if k==3: assert mse == cap*Q(3,4)
    print('nonzero covariance of either sign and unequal linear estimates found')


if __name__ == '__main__':
    attack()
