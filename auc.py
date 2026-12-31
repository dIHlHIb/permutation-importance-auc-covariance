"""Conditional ROC-AUC moments over a common shuffle. Python 3.9+, standard library."""
from fractions import Fraction as Q
from itertools import product, permutations
from typing import NamedTuple


class Pair(NamedTuple):
    mean_x: Q
    mean_y: Q
    covariance: Q
    projection: Q
    interaction: Q


class Quick(NamedTuple):
    mean_x: Q
    mean_y: Q
    proxy_covariance: Q
    mse_cap: object  # None for n=2 or n=3


def _validate(p, x, m, y):
    if not len(m) or any(type(t) is not int or t < 1 for t in m):
        raise ValueError('multiplicities must be positive integers')
    n = sum(m)
    if type(p) is not int or not 0 < p < n:
        raise ValueError('need both classes')
    for t in (x,y):
        if len(t) != n or any(len(row) != len(m) for row in t):
            raise ValueError('expected n rows times K types')
        if any(v is None or v != v for row in t for v in row):
            raise ValueError('missing or unordered score')
    return n


def _ranks(events, pos_total):
    """Yield (i, a, doubled rank sum) against the opposite class."""
    events.sort()
    lo = pos = neg = 0
    while lo < len(events):
        hi = lo
        P, N = pos, neg
        while hi < len(events) and events[hi][0] == events[lo][0]:
            _, positive, _, _, w = events[hi]
            if positive:
                pos += w
            else:
                neg += w
            hi += 1
        for r in range(lo,hi):
            _, positive, i, a, _ = events[r]
            yield i, a, N+neg if positive else 2*pos_total-P-pos
        lo = hi


def _one(p, x, a, b):
    """Use type a on positives and b on negatives."""
    events = [(row[a if i<p else b], i<p, i, 0, 1) for i,row in enumerate(x)]
    out = [0]*len(x)
    for i, _, v in _ranks(events,p):
        out[i] = v
    return out


def _assignment(x,y,m,n):
    # Matrix entries already have weighted row sums zero.
    raw = 0
    for a,w in enumerate(m):
        xy = sx = sy = 0
        for u,v in zip(x,y):
            xy += u[a]*v[a]
            sx += u[a]
            sy += v[a]
        raw += w*(n*xy-sx*sy)
    return Q(raw,n*(n-1))


def _proxy(p,x,m,n):
    events = [(row[a], i<p, i, a, w)
              for i,row in enumerate(x) for a,w in enumerate(m)]
    b = [[0]*len(m) for _ in x]
    for i,a,v in _ranks(events,n*p):
        b[i][a] = v
    total = 0
    for i,row in enumerate(b):
        s = sum(w*v for w,v in zip(m,row))
        if i < p:
            total += s
        b[i] = [n*v-s for v in row]
    for a,w in enumerate(m):
        total -= w*sum(_one(p,x,a,a)[:p])
    return Q(total,2*n*(n-1)*p*(n-p)), b


def quick(p,x,m,y=None):
    """Exact AUC means, covariance of proxies and an MSE cap. Positives first."""
    y = x if y is None else y
    n = _validate(p,x,m,y)
    ax, u = _proxy(p,x,m,n)
    ay, v = (ax,u) if x is y else _proxy(p,y,m,n)
    cap = None if n<4 else Q(n**3-sum(w**3 for w in m),12*n*n*(n-3)*p*(n-p))
    return Quick(ax, ay, _assignment(u,v,m,n)/(2*p*(n-p)*n*n)**2, cap)


def _codes(y):
    events = sorted((v,i,a) for i,row in enumerate(y) for a,v in enumerate(row))
    ranks = [[0]*len(y[0]) for _ in y]
    z = 0
    for v,i,a in events:
        if z == 0 or v != last:
            z += 1
            last = v
        ranks[i][a] = z
    return ranks,z


def _sweep(p,x,y,m,size,blocks):
    """Sum raw comparison products with donor equalities given by blocks."""
    mixed = sorted(set(blocks[::2]) & set(blocks[1::2]))
    types = list(enumerate(m))
    tree = [0]*(size+1)
    mass = [0]*(size+1)
    total = 0
    for fixed in product(types,repeat=len(mixed)):
        preset = {b:[(a,1)] for b,(a,w) in zip(mixed,fixed)}
        weight = 1
        for a,w in fixed:
            weight *= w
        events = []
        for i,row in enumerate(x):
            j = int(i >= p)
            bx,by = blocks[j],blocks[j+2]
            for a,w in preset.get(bx,types):
                labels = [(a,1)] if bx==by else preset.get(by,types)
                events.append((row[a],i,a,w,labels))
        events.sort()
        used = []
        leaves = []
        value = lo = 0
        # Query positives on each side of inserting the tied negatives.
        while lo < len(events):
            hi = lo+1
            while hi < len(events) and events[hi][0] == events[lo][0]:
                hi += 1
            for insert in (False,True,False):
                for idx in range(lo,hi):
                    _,i,_,w,labels = events[idx]
                    if (i>=p) != insert:
                        continue
                    for b,v in labels:
                        t = y[i][b]
                        if insert:
                            if mass[t] == 0:
                                leaves.append(t)
                            mass[t] += w*v
                            while t <= size:
                                if tree[t] == 0:
                                    used.append(t)
                                tree[t] += w*v
                                t += t & -t
                        else:
                            s = -mass[t]
                            while t:
                                s += 2*tree[t]
                                t -= t & -t
                            value += w*v*s
            lo = hi
        total += weight*value
        for t in used:
            tree[t] = 0
        for t in leaves:
            mass[t] = 0
    return total


def _partition_products(p,x,y,m):
    # Each slot is a donor identity. Equal block labels mandate equality.
    # Terms requested by the off-diagonal Gram formulas, in order
    # raw, raw transpose, rr+cc, rc+cr, total-product.
    specs = ((0,1,0,1), (0,1,1,0), (0,1,0,3), (0,1,2,1),
             (0,1,2,0), (0,1,1,3), (0,1,2,3))
    codes,size = _codes(y)
    cache = {}

    def offdiag(part):
        result = 0
        for subset in range(4):
            blocks = list(part)
            for j in (0,2):
                if (subset >> (j//2)) & 1:
                    blocks = [blocks[j] if v == blocks[j+1] else v for v in blocks]
            key = tuple(blocks.index(v) for v in blocks)
            if key not in cache:
                cache[key] = _sweep(p,x,codes,m,size,key)
            result += cache[key] * (1 if subset in (0,3) else -1)
        return result

    d,t,r,c,u,v,s = map(offdiag,specs)
    return _centered(d,t,r+c,u+v,s,sum(m))


def _centered(raw,rev,same,cross,tot,n):
    """Symmetric and skew Gram numerators with common scale n(n-1)(n-2)."""
    scale = n*(n-1)*(n-2)
    a = scale*raw-(n-1)*((n-1)*same+cross)+n*tot
    b = scale*rev-(n-1)*((n-1)*cross+same)+n*tot
    return Q(a+b,2*scale), Q(a-b,2*scale)


def _blocks(p,x,a,b):
    v = _one(p,x,a,b)
    return v+[sum(v[:p])]


def _aggregate(p,x,y,m,n):
    # n row sums and one grand sum of pair kernels. Keep their donor margins
    # and raw scalar products. Process a,b and b,a together.
    r,c,u,v = ([[0]*len(m) for _ in range(n+1)] for _ in range(4))
    raw = [0]*(n+1)
    rev = [0]*(n+1)
    for a,ma in enumerate(m):
        for b in range(a+1):
            mb = m[b]
            weight = ma*(mb-int(a==b))
            if not weight: continue
            A = _blocks(p,x,a,b)
            B = A if x is y else _blocks(p,y,a,b)
            C = A if a==b else _blocks(p,x,b,a)
            D = B if a==b else C if x is y else _blocks(p,y,b,a)
            for i in range(n+1):
                raw[i] += weight*A[i]*B[i]
                rev[i] += weight*A[i]*D[i]
                r[i][a] += (mb-int(a==b))*A[i]
                c[i][b] += (ma-int(a==b))*A[i]
                u[i][a] += (mb-int(a==b))*B[i]
                v[i][b] += (ma-int(a==b))*B[i]
                if a != b:
                    raw[i] += weight*C[i]*D[i]
                    rev[i] += weight*C[i]*B[i]
                    r[i][b] += ma*C[i]
                    c[i][a] += mb*C[i]
                    u[i][b] += ma*D[i]
                    v[i][a] += mb*D[i]
    sums = [0]*5
    for i in range(n+1):
        sx = sy = equal = cross = 0
        for a,w in enumerate(m):
            rx,cx,ry,cy = r[i][a],c[i][a],u[i][a],v[i][a]
            sx += w*rx
            sy += w*ry
            equal += w*(rx*ry+cx*cy)
            cross += w*(rx*cy+cx*ry)
        row = [raw[i],rev[i],equal,cross,sx*sy]
        if i == n:
            return (sx,sy,_assignment(r[:n],u[:n],m,n)/(n*(n-2))**2,
                    _centered(*sums,n),_centered(*row,n))
        sums = [a+b for a,b in zip(sums,row)]
        for a in range(len(m)):
            if i<p:
                r[i][a] = (n-1)*r[i][a]+c[i][a]-sx
                u[i][a] = (n-1)*u[i][a]+v[i][a]-sy
            else:
                r[i][a] += (n-1)*c[i][a]-sx
                u[i][a] += (n-1)*v[i][a]-sy


def _small(p,x,y,m,n):
    # All <=6 permutations. Projection via conditional expectations.
    labels = [a for a,w in enumerate(m) for _ in range(w)]
    perms = list(permutations(range(n)))
    size = len(perms)
    def stats(z):
        def score(pi):
            w = [row[labels[a]] for row,a in zip(z,pi)]
            return sum(int(a>b)+int(a>=b) for a in w[:p] for b in w[p:])
        val = list(map(score,perms))
        t = sum(val)
        margin = [[-t]*n for _ in z]
        for pi,s in zip(perms,val):
            for i,a in enumerate(pi):
                margin[i][a] += n*s
        return Q(t,size), val, margin
    a,xx,l = stats(x)
    b,yy,r = stats(y)
    den = 2*p*(n-p)
    cov = (Q(sum(u*v for u,v in zip(xx,yy)),size)-a*b)/den**2
    lin = Q((n-1)*sum(u*v for s,t in zip(l,r) for u,v in zip(s,t)),(n*size*den)**2)
    return Pair(a/den,b/den,cov,lin,cov-lin)


def pair(p,x,m,y=None):
    """Exact shared-shuffle moments. Omit y for a variance. Positives first."""
    y = x if y is None else y
    n = _validate(p,x,m,y)
    if n<4:
        return _small(p,x,y,m,n)
    sx,sy,lin,(rs,ra),(ts,_) = _aggregate(p,x,y,m,n)
    ds,da = _partition_products(p,x,y,m)
    interaction = ((ds-rs/(n-2)+2*ts/((n-1)*(n-2)))/(n*(n-3))
                   +(da-ra/n)/((n-1)*(n-2)))
    t = 2*p*(n-p)
    den = n*(n-1)*t
    return Pair(Q(sx,den),Q(sy,den),(lin+interaction)/t**2,lin/t**2,interaction/t**2)


class Decision(NamedTuple):
    method: str
    lower_cov: Q
    upper_cov: Q
    design: str


def choose(p,x,m,y):
    """Certify the lower-variance design for a difference of two importances.

    Uses a cheap interval first. If that interval includes zero, evaluates
    the exact shared covariance. The baseline score is fixed.
    """
    from math import isqrt

    def upper_root(z):
        unit = 10**18
        a = isqrt(z.numerator*unit*unit//z.denominator)
        return Q(a + int(a*a*z.denominator != z.numerator*unit*unit),unit)

    z = quick(p,x,m,y)
    if z.mse_cap is not None:
        vx = quick(p,x,m).proxy_covariance
        vy = quick(p,y,m).proxy_covariance
        c = z.mse_cap
        radius = c+upper_root(c*vx)+upper_root(c*vy)
        lo,hi = z.proxy_covariance-radius,z.proxy_covariance+radius
        if lo>0 or hi<0:
            return Decision('bounded',lo,hi,'shared' if lo>0 else 'independent')
    value = pair(p,x,m,y).covariance
    return Decision('exact',value,value,
                    'shared' if value>0 else 'independent' if value<0 else 'either')


def tables(data,labels,f,g,predict,*,compress=True):
    """Example adapter for dense Python rows and a batch scoring function.

    By default, equal hashable (f,g) pairs must be interchangeable for
    prediction. Set compress=False to keep every identity, e.g. for a
    predictor distinguishing the two floating-point zeros.
    predict takes a fresh list of rows and returns one scalar per row.
    """
    from collections import Counter
    if len(data) != len(labels) or not all(v in (0,1) for v in labels):
        raise ValueError('one binary label per row required')
    order = sorted(range(len(labels)),key=lambda i: 0 if labels[i] else 1)
    p = sum(int(v) for v in labels)
    if not 0<p<len(data):
        raise ValueError('need both classes')
    values = ((row[f],row[g]) for row in data)
    if compress:
        counts = Counter(values)
        pairs, m = counts.keys(), list(counts.values())
    else:
        pairs, m = values, [1]*len(data)
    x,y = ([[] for _ in order] for _ in (0,1))
    for a,b in pairs:
        for col,val,out in ((f,a,x),(g,b,y)):
            batch = [list(data[i]) for i in order]
            for row in batch:
                row[col] = val
            scores = list(predict(batch))
            if len(scores) != len(data):
                raise ValueError('predict must give one score per row')
            for row,z in zip(out,scores):
                row.append(z)
    return p,x,m,y
