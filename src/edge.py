"""Uniform, rational enclosures in r=1/d of the three reversed-polynomial jets."""
from fractions import Fraction
from math import factorial, prod


def _factor(p, linear):
    return [p[0], *(p[i]+linear*p[i-1] for i in range(1,len(p))), linear*p[-1]]


def jet_polynomials(delta, x, cutoff, order=2):
    scale = factorial(cutoff)*factorial(cutoff+delta)//factorial(delta-2)
    out = [[0]*(2*cutoff+2) for _ in range(order+1)]
    for s in range(3):
        p = [[1],[1,-1],_factor(_factor([1,-1],-2),delta-1)][s]
        for k in range(s,cutoff+1):
            den = factorial(k-s)*factorial(k+delta-2+s)//factorial(delta-2)
            for j in range(min(k,order)+1):
                scalar = (-1)**k * x**(k-j)*prod(range(k-j+1,k+1))*(scale//den)
                for i,v in enumerate(p):
                    out[j][i] += scalar*v
            p = _factor(_factor(p,-k),-(k+s-int(s==2)))
    return scale,out


def _horner_box(coeff, lo, hi):
    lower = upper = 0
    for v in reversed(coeff):
        lower = v + lower*(lo if lower >= 0 else hi)
        upper = v + upper*(hi if upper >= 0 else lo)
    return lower,upper


def uniform_boxes(delta,x,D,cutoff,pieces=1,order=2):
    """One list of closed jet intervals per equal subinterval of [0,1/D]."""
    assert delta>=2 and x>0 and D>cutoff+5
    scale, coeff = jet_polynomials(delta,x,cutoff,order)
    tails=tail_bounds(delta,x,D,cutoff,order)
    for i in range(pieces):
        lo, hi = Fraction(i,pieces*D), Fraction(i+1,pieces*D)
        result=[]
        for p,tail in zip(coeff,tails):
            a,b=_horner_box(p,lo,hi)
            result.append((a/scale-tail,b/scale+tail))
        yield result


def laguerre_upper(box):
    (f,g),(p,q),(h,i)=box
    return max(p*p,q*q)-min(f*h,f*i,g*h,g*i)


NEGATIVE_POINTS = [
    293,313,333,354,376,399,422,445,470,494,520,546,573,600,627,
    655,684,713,743,773,803,834,866,897,930,962,996,1029,1064,1098,
]


def tail_bounds(delta,x,D,cutoff,order):
    k=cutoff+1
    assert D>cutoff+5 and 2*x*(k+1)<=(k+1-order)*(k-1)*(k+delta-1)
    upper=sum(Fraction(factorial(delta-2),factorial(k-s)*factorial(k+delta-2+s))
              for s in range(3)) * (1+Fraction(delta-1,D))
    return [2*upper*prod(range(k-j+1,k+1))*x**(k-j) for j in range(order+1)]


def boundary_29():
    from .bounds import bernstein_range
    q,x,K=29,291,50
    s,p=jet_polynomials(q,x,K)
    l,r=Fraction(1,4887),Fraction(1,1000)
    pos=bernstein_range(p[0],s,l,r)[1]+tail_bounds(q,x,1000,K,0)[0]
    l,r=Fraction(0),Fraction(1,4888)
    e,f,g=tail_bounds(q,x,4888,K,2)
    A,B,C=[max(map(abs,bernstein_range(v,s,l,r))) for v in p]
    det=[0]*(2*len(p[0])-1)
    for i in range(len(p[0])):
        for j in range(len(p[0])):
            det[i+j]+=p[1][i]*p[1][j]-p[0][i]*p[2][j]
    neg=bernstein_range(det,s*s,l,r)[1]+2*B*f+f*f+A*g+C*e+e*g
    return pos,neg


def moving_jets(q, A, B, beta, K, order):
    """Polynomial numerators for x=A/[B(1+beta R)]. Jet j is multiplied
    by scale*[B(1+beta R)]^(K-j). Ascending Horner clears all denominators."""
    scale=factorial(K)*factorial(K+q)//factorial(q-2)
    polys=[[1],[1,-1],_factor(_factor([1,-1],-2),q-1)]
    out=[[0] for _ in range(order+1)]
    for k in range(K+1):
        ck=[0]*(2*k+2)
        for s in range(min(k,2)+1):
            scalar=scale*factorial(q-2)//(factorial(k-s)*factorial(k+q-2+s))
            for i,p in enumerate(polys[s]):
                ck[i]+=scalar*p
            polys[s]=_factor(_factor(polys[s],-k),-(k+s-int(s==2)))
        for j in range(min(order,k)+1):
            prev=[B*w for w in _factor(out[j],beta)]
            prev += [0]*max(0,len(ck)-len(prev))
            v=(-1)**k*prod(range(k-j+1,k+1))*A**(k-j)
            for i,w in enumerate(ck):
                prev[i]+=v*w
            out[j]=prev
    return scale,out


def moving_certificate(q,A,B,beta,K,lo,hi,mode):
    """Strict upper bound for a signed value or the normalized Laguerre
    determinant, after multiplication by positive clearing factors."""
    from .bounds import bernstein_range
    order=2 if mode=="laguerre" else 0
    L=hi.denominator//hi.numerator
    s,ps=moving_jets(q,A,B,beta,K,order)
    x_max=Fraction(A,B)/(1+beta*lo)
    tails=tail_bounds(q,x_max,L,K,order)
    tails=[v*(B*(1+beta*hi))**(K-j) for j,v in enumerate(tails)]
    hulls=[bernstein_range(p,s,lo,hi) for p in ps]
    if mode=="negative":
        return hulls[0][1]+tails[0]
    if mode=="positive":
        return -hulls[0][0]+tails[0]
    assert mode=="laguerre"
    M=[max(map(abs,b)) for b in hulls]
    p0,p1,p2=ps
    det=[0]*(max(2*len(p1),len(p0)+len(p2))-1)
    for i,v in enumerate(p1):
        for j,w in enumerate(p1):
            det[i+j]+=v*w
    for i,v in enumerate(p0):
        for j,w in enumerate(p2):
            det[i+j]-=v*w
    e,f,g=tails
    return bernstein_range(det,s*s,lo,hi)[1]+2*M[1]*f+f*f+M[0]*g+M[2]*e+e*g
