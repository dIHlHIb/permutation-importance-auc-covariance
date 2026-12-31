"""One tree, two features, three occupied joint donor types."""
from fractions import Fraction as Q
from math import comb

from auc import pair, quick, choose, tables


def example(h):
    # Scores are f+g unless a third indicator is set, in which case -1.
    # One column per observed donor pair (0,0), (1,1), (0,1).
    m = [h-1,h,1]
    x = [[1,2,1]]*h + [[0,1,0]]*(h-1) + [[-1]*3]
    y = [[1,2,2]]*h + [[0,1,1]]*(h-1) + [[-1]*3]
    return x,y,m


def by_counts(h):
    # Enumerate positions of the sole (0,1) donor, then split the h
    # (1,1) donors over positive, ordinary negative and exceptional rows.
    s0 = sx = sy = sxx = syy = sxy = 0
    for p,q in ((1,0),(0,1),(0,0)):
        ways = h if p else h-1 if q else 1
        a,b = h-p,h-1-q
        for e in range(p+q+1):  # exceptional row receives a (1,1)
            t = h-e
            lo,hi = max(0,t-b),min(t,a)
            count = ways*comb(a,lo)*comb(b,t-lo)
            for r in range(lo,hi+1):
                s = t-r
                # Twice the number of lost wins is the number of ties.
                x = (h-r)*s
                y = (h-r-p)*(s+q)
                s0 += count
                sx += count*x
                sy += count*y
                sxx += count*x*x
                syy += count*y*y
                sxy += count*x*y
                count = count*(a-r)*s//((r+1)*(b-s+1))
    assert s0 == 2*h*comb(2*h-1,h)
    d = 2*h*h*s0
    return (1-Q(sx,d),1-Q(sy,d),Q(sxx*s0-sx*sx,d*d),
            Q(syy*s0-sy*sy,d*d),Q(sxy*s0-sx*sy,d*d))


def predicted(h):
    return Q(8*h**5-18*h**4+2*h**3+12*h**2-3,
             (2*h-3)*(4*h**3-4*h**2+1))


def run(h):
    x,y,m = example(h)
    data = [[0,0,0]]*(h-1)+[[1,1,0]]*h+[[0,1,1]]
    labels = [0]*(h-1)+[1]*h+[0]
    def predict(rows):
        return [-1 if special else f+g for f,g,special in rows]
    assert tables(data,labels,0,1,predict) == (h,x,m,y)
    xx = pair(h,x,m)
    yy = pair(h,y,m)
    xy = pair(h,x,m,y)
    observed = xx.mean_x,yy.mean_x,xx.covariance,yy.covariance,xy.covariance
    assert observed == by_counts(h)
    assert (xy.mean_x,xy.mean_y)==observed[:2]
    separate = xx.covariance+yy.covariance
    common = separate-2*xy.covariance
    assert separate/common == predicted(h)
    proxy = quick(h,x,m,y)
    assert proxy[:2] == observed[:2]
    plan = choose(h,x,m,y)
    assert plan.lower_cov <= xy.covariance <= plan.upper_cov
    print('lower variance design',plan.design,'by',plan.method,'covariance')
    print('rows',2*h,'mean drops',1-xy.mean_x,1-xy.mean_y)
    print('variance of gap, independent',separate,'shared',common)
    print('variance ratio',separate/common,'approx',float(separate/common))
    print('proxy MSE cap',proxy.mse_cap)
    return separate/common


if __name__=='__main__':
    for h in range(4,101):
        _,_,a,b,c = by_counts(h)
        assert h < (a+b)/(a+b-2*c) == predicted(h) < h+Q(1,4)
    print('variance ratio by counts agrees for h = 4 through 100')
    run(5000)
