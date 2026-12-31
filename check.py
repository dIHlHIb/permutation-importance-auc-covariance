"""Independent permutation oracle, cyclic sharpness tests, and API checks."""
from fractions import Fraction as Q
from random import Random

from auc import pair, quick, choose, tables
from oracle import attack, cyclic


def verify(p,x,y,m,expected,cap):
    z = pair(p,x,m,y)
    b = quick(p,x,m,y)
    assert (z.mean_x,z.mean_y,z.covariance,b.proxy_covariance,z.projection)==expected, (p,x,y,m,z,b,expected)
    assert (b.mean_x,b.mean_y,b.mse_cap)==(z.mean_x,z.mean_y,cap)
    assert z.interaction+z.projection==z.covariance


def stress():
    # Equal Python values can have distinct prediction effects.
    from math import copysign
    rows = [[0.0,1],[-0.0,1],[0.0,1],[-0.0,1]]
    def signed(batch):
        return [copysign(1,f) for f,g in batch]
    p,x,m,y = tables(rows,[1,0,0,1],0,1,signed,compress=False)
    assert m == [1]*4 and pair(p,x,m).covariance == Q(1,12)
    assert pair(p,x,m,y).covariance == 0

    # The proxy alone would select the wrong design on these tied scores.
    x = [[1,4],[0,0],[0,2],[3,4]]
    y = [[1,4],[3,2],[3,0],[0,3]]
    m = [2,2]
    assert quick(2,x,m,y).proxy_covariance == Q(5,768)
    assert pair(2,x,m,y).covariance == -Q(1,192)
    decision = choose(2,x,m,y)
    assert (decision.method,decision.design) == ('exact','independent')

    for k in range(3,22,2):
        p,x,m = cyclic(k)
        z = pair(p,x,m)
        b = quick(p,x,m)
        assert z.projection==b.proxy_covariance
        assert z.interaction==b.mse_cap*Q(2*k-3,2*k-2)
    print('odd cyclic family through 42 rows agrees with the sharpness formula')

    rng = Random(348294)
    for n in (4,6,9,12,19,26):
        for p in (1,n//2,n-1):
            m = [n//2,1,n-1-n//2]
            x,y = ([[rng.randrange(7) for _ in m] for _ in range(n)] for t in (1,2))
            def expand(z):
                return [[s for s,w in zip(row,m) for _ in range(w)] for row in z]
            a = pair(p,x,m,y)
            assert a == pair(p,expand(x),[1]*n,expand(y))
            assert a[2:] == pair(p,y,m,x)[2:]
            assert quick(p,x,m,y)[:3] == quick(p,expand(x),[1]*n,expand(y))[:3]
            decision = choose(p,x,m,y)
            assert decision.lower_cov <= a.covariance <= decision.upper_cov
    print('joint compression, exchange of tables and decision certificates passed')

    # With opposite scores, sharing doubles the variance of the gap.
    x = [[0,1]]*64
    y = [[1,0]]*64
    m = [32,32]
    z = pair(32,x,m,y)
    assert z.covariance == -pair(32,x,m).covariance < 0
    assert choose(32,x,m,y).design == 'independent'
    assert choose(32,x,m,x).design == 'shared'
    assert choose(32,x,m,[[0,0]]*64).design == 'either'
    for args in [(0,[[1],[2]],[2]),(1,[[1],[2]],[3]),(1,[[1],[float('nan')]],[2]),
                 (1,[[1,2],[3,4]],[0,2])]:
        try:
            pair(*args)
        except ValueError:
            continue
        raise AssertionError('invalid table accepted')
    print('opposite and constant scores, invalid input tests passed')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions disabled')
    attack(verify)
    stress()
