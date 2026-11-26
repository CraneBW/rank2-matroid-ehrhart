"""Simultaneous sign certificates over all partitions of a given ground-set size."""
from math import comb, gcd

from .ehrhart import choose, correction


def dual_atoms(m):
    """Check the constant and each class increment in both affine formulas."""
    n=m//2
    for j in range(1,n+1):
        def kernel(k):
            return choose(k-1,j-1)*choose(m-k-1,j-1)
        total=sum((m if 2*k<m else k)*kernel(k) for k in range(1,n+1))
        assert total==j*comb(m,2*j)
        for a in range(1,m-1):
            assert j*choose(a,j)*choose(m-a-1,j-1)==a*kernel(min(a,m-a))


def partition_envelopes(m, mesh):
    """At each rational node, enclose all values with prescribed largest class."""
    n=m//2
    weights=[()] + [correction(a,m) for a in range(1,m-1)]
    base=[comb(m,2*j) for j in range(n+1)]
    sizes={}
    for b in range(1,m-1):
        k=min(b,m-b-1)
        sizes.setdefault(k,[]).append(b)
    nodes=[[] for _ in range(m-1)]
    for i in range(1,mesh):
        common=gcd(i,mesh-i)
        p,q=-(i//common)**2,((mesh-i)//common)**2
        powers=[q**n]
        for _ in range(n):
            powers.append((powers[-1]//q)*p)
        W=[sum(c*x for c,x in zip(v,powers[1:])) for v in weights]
        base_value=sum(c*x for c,x in zip(base,powers))
        low=[j*W[1] for j in range(m)]
        high=low.copy()
        for k,largest in sizes.items():
            if k>1:
                for total in range(k,m):
                    low[total]=min(low[total],low[total-k]+W[k])
                    high[total]=max(high[total],high[total-k]+W[k])
            for b in largest:
                d=min(n,m-b-1)
                if len(nodes[b])>=d-1:
                    continue
                common_value=base_value-W[b]
                if len(nodes[b])%2==0:
                    valid=common_value-low[m-b]<0
                else:
                    valid=common_value-high[m-b]>0
                if valid:
                    nodes[b].append(i)
        if all(len(nodes[b])==min(n,m-b-1)-1 for b in range(1,m-1)):
            break
    return nodes[1:]


def grid_atoms(m,p,q):
    """Evaluate all FJS corrections at p/q, homogenized to degree floor(m/2).

    Maintain J=q^n J_{k,l} and Y=q^n t J'_{k,l} while shifting (k,l)
    to (k-1,l+1). The second recurrence uses the hypergeometric equation.
    """
    n=m//2
    base=q**n
    J,Y=base,0
    w=[0]*m
    for k in range(m,0,-1):
        l=m-k
        shift=(k-l-1)*((q-p)*Y+k*p*J)//(q*k*(l+1))
        w[k-1]=Y//k+shift
        J,Y=J+shift,Y+(k-l-1)*p*(k*J-Y)//(k*q)
    for i in range(1,m):
        w[i]+=w[i-1]
    return base+w[-1],w


def ratio_scan(m,factor=4,focused=False):
    """Pure Python replay of the grouped ratio bounds used in the GMP census."""
    n=m//2
    mesh=m*factor
    count=[0]*(m-1)
    for i in range(1,mesh):
        if focused and (24*i<mesh or 12*i>mesh) and i%(factor//4):
            continue
        g=gcd(i,mesh-i)
        E,W=grid_atoms(m,-(i//g)**2,((mesh-i)//g)**2)
        low=[1]*((m+1)//2); high=low.copy()
        for k in range(2,len(low)):
            a,b=low[k-1],high[k-1]
            low[k]=k if W[k]*a<W[a]*k else a
            high[k]=k if W[k]*b>W[b]*k else b
        for b in range(1,m-1):
            r=m-b
            if count[b]==min(n,r-1)-1:
                continue
            k=min(b,r-1)
            if count[b]%2==0:
                j=low[k]
                ok=(E-W[b])*j<r*W[j]
            else:
                j=high[k]
                ok=(E-W[b])*j>r*W[j]
            count[b]+=ok
    return [b for b in range(1,m-1) if count[b]!=min(n,m-b-1)-1]


def dual_formula_range(last):
    """Verify both affine coefficient formulas for ALL partitions up to last.

    The constant vector is checked one coefficient at a time. Admitting one
    more position to a class changes the two formulas by the same kernel
    times j*C(a,j) and a*C(a-1,j-1), respectively. The kernel is symmetric
    under a <-> m-a; the Pascal factor is independent of m.
    """
    rows=[[1]]
    for a in range(1,last+1):
        first=rows[-1]
        row=[1]+[x+y for x,y in zip(first,first[1:])]+[1]
        assert all(j*row[j]==a*first[j-1] for j in range(1,a+1))
        rows.append(row)
    for m in range(5,last+1):
        totals=[0]*(m//2)
        for k in range(1,m//2+1):
            left,right=rows[k-1],rows[m-k-1]
            multiplier=k if 2*k==m else m
            for j in range(k):
                totals[j]+=multiplier*left[j]*right[j]
        assert all(total==j*rows[m][2*j] for j,total in enumerate(totals,1))
