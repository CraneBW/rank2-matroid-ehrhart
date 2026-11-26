"""Finite rational sign certificates shared by groups of near-diagonal matroids."""
from math import gcd
from .ehrhart import verified

REFINEMENTS = ((4,), (3,1), (2,2), (2,1,1), (1,1,1,1))


def finite_groups():
    for delta in range(30):
        # The centered representation for delta 0,1 has Jacobi degree a+2.
        shift = 2 if delta < 2 else 3
        for a in range(4,50-shift):
            yield "strip", a, delta, [(*p,a,a+delta) for p in REFINEMENTS]
    for c in range(5,8):
        for a in range(c,80-c//2):
            yield "diagonal", c,a,[(c,a,a)]
    for c in range(8,61):
        for a in range(c,61):
            yield "survey", c,a,[(c,a,a)]
    for a in range(61,129):
        yield "survey",a,a,[(a,a,a)]


def at_mesh(h, i, mesh):
    """Sign at t=-(i/(mesh-i))^2, with a positive homogeneous denominator."""
    common = gcd(i,mesh-i)
    p, q = -(i//common)**2, ((mesh-i)//common)**2
    acc, power = h[-1], 1
    for c in reversed(h[:-1]):
        power *= q
        acc = acc*p + c*power
    return (acc>0)-(acc<0)


def make_row(polys):
    """Search for one shared list of alternating signs, then split if needed."""
    degree = len(polys[0])-1
    for multiplier in (4,8):
        mesh = multiplier*(degree+1)
        indices = []
        for i in range(1,mesh):
            target = -1 if len(indices)%2==0 else 1
            if all(at_mesh(h,i,mesh)==target for h in polys):
                indices.append(i)
                if len(indices)==degree-1:
                    return [mesh,indices]
    if len(polys)>1:
        return [make_row([h]) for h in polys]
    raise ArithmeticError("mesh failed to isolate all roots")


def check_row(polys, row):
    if isinstance(row[0],list):
        assert len(row)==len(polys)
        for h,r in zip(polys,row):
            check_row([h],r)
        return
    mesh, indices = row
    assert 0 < mesh and indices==sorted(set(indices))
    for h in polys:
        d=len(h)-1
        assert h[0]>0 and h[-1]>0 and len(indices)==d-1
        assert all(0<i<mesh and at_mesh(h,i,mesh)==(-1)**j
                   for j,i in enumerate(indices,1))


def partitions(n, smallest=1):
    if n >= smallest:
        yield (n,)
    for k in range(smallest,n//2+1):
        for rest in partitions(n-k,k):
            yield (k,*rest)
