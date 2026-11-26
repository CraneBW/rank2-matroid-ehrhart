"""Exact algebra used for Lobatto perturbations and the endpoint comparison."""
from fractions import Fraction
from math import comb, factorial, prod

import sympy as sp

from .ehrhart import choose


def bernstein_bessel(delta, degree=41):
    """Bernstein coefficients on [0,Z] of the odd lower Taylor polynomial."""
    if degree % 2 != 1 or delta < 2:
        raise ValueError("odd truncation and delta >= 2 required")
    z = Fraction(1000*delta*(delta+1), 2999)
    assert z < (degree+1)*(degree+delta)
    terms = [Fraction(1)]
    for j in range(degree):
        terms.append(-terms[-1]*z / ((j+1)*(delta+j)))
    return [sum(terms[j] * Fraction(comb(i,j), comb(degree,j))
                for j in range(i+1)) for i in range(degree+1)]


def correction_norm(parts):
    """Symbolic beta integral, with m symbolic and the residual classes fixed."""
    m = sp.Symbol("m")
    c = max(parts)
    coeff = [0] + [sum(choose(k,j)*prod(m-k-i for i in range(1,j))/sp.factorial(j-1)
                       for a in parts for k in range(j,a+1))
                   for j in range(1,c+1)]
    integral = sum((-1)**(i+j)*coeff[i]*coeff[j]*factorial(i+j-1)
                   /prod(m-r for r in range(1,i+j+1))
                   for i in range(1,c+1) for j in range(1,c+1))
    return sp.factor(integral)


def norm_margin(parts, slope, start):
    """Coefficients in ascending powers of m-start of the cleared strict bound."""
    m = sp.Symbol("m")
    integral = correction_norm(parts)
    num, den = sp.fraction(integral)
    p = sp.Poly((16*(1+slope)*den - m*(m+2)*num).subs(m,m+start),m)
    assert all(x.is_Integer for x in p.all_coeffs())
    return list(reversed([int(x) for x in p.all_coeffs()]))


def bernstein_range(coeff, scale, left, right):
    """Exact hull of Bernstein coefficients after an affine interval change."""
    from math import lcm
    left, right = Fraction(left), Fraction(right)
    assert left < right and scale > 0
    den = lcm(left.denominator,right.denominator)
    a,b = int(left*den),int(right*den)
    coeff = list(coeff)
    while len(coeff)>1 and not coeff[-1]:
        coeff.pop()
    n=len(coeff)-1
    weighted = [p*den**(n-j) for j,p in enumerate(coeff)]
    taylor = [(b-a)**k*sum(weighted[j]*comb(j,k)*a**(j-k)
                             for j in range(k,n+1)) for k in range(n+1)]
    common = den**n*scale
    values = [Fraction(sum(taylor[k]*comb(n-k,i-k) for k in range(i+1)),
                       common*comb(n,i)) for i in range(n+1)]
    return min(values),max(values)


def bessel_sign(delta,left,right,sign,degree):
    """Return signed lower Bernstein bound for 0F1(;delta;-z) on [left,right]."""
    assert sign in (-1,1) and degree%2 == (sign==1)
    assert right < (degree+1)*(degree+delta)
    scale=factorial(degree)*prod(range(delta,delta+degree))
    coeff=[sign*(-1)**j*(scale//(factorial(j)*prod(range(delta,delta+j))))
           for j in range(degree+1)]
    return bernstein_range(coeff,scale,left,right)[0]


def increment_norm(counts,m):
    """Exact Lobatto norm for sum c_i (C_i-C_{i-1}), valid for 2i<m."""
    if any(2*i>=m and c for i,c in enumerate(counts,1)):
        raise ValueError("nonzero increments require 2i < m")
    return sum(Fraction(i*c*c,(m-2*i)*(m-i))
               for i,c in enumerate(counts,1) if c)


def remote_bound(parts,b):
    """Return the exact sufficient quadrature ratio for one remote largest class."""
    d=sum(parts)-1
    if len(parts)<2 or min(parts)<1 or b<d-1 or max(parts)>d-1:
        raise ValueError("requires the block case of Theorem 4")
    weights=[1-sum(r>=i for r in parts) for i in range(1,d)]
    return Fraction(d*(b+2),4)*increment_norm(weights,b+d+1)
