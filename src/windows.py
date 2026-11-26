"""Exact certificates for the offset windows and the second-edge splice."""
from fractions import Fraction
from .bounds import bessel_sign
from .edge import uniform_boxes,laguerre_upper,NEGATIVE_POINTS


def return_row(row, D=100000):
    q,a,b,z,x,y=row
    cuts=[(q,0,a-2,1),(q+1,a-2,a+2,1),(q,a+2,b-2,-1),
          (q+1,b-2,b+2,-1),(q,b+2,z,1)]
    # An odd truncation bounds from below, an even one from above.
    margins=[bessel_sign(v,l,h,sg,121 if sg==1 else 122) for v,l,h,sg in cuts]
    assert all(v>0 for v in margins)
    assert 0<x<y and y*(D+q-1)<D*z and 1000*q*(q+1)<2999*z
    for point,sg in [(x,-1),(y,1)]:
        [box]=uniform_boxes(q,point,D,120,order=0)
        low,high=box[0]
        assert low>0 if sg==1 else high<0
    return True


def negative_boxes():
    for q,x in enumerate(NEGATIVE_POINTS,29):
        if q==29:
            continue
        for box in uniform_boxes(q,x,100000,90):
            yield q,laguerre_upper(box)


def transition_row(row):
    from .edge import moving_certificate
    q,N,A,B,beta,K,a,z=row
    assert 250<N and beta==q-1 and A<B*z and q*(q+1)*1000<2999*z
    assert bessel_sign(q,0,a-2,1,91)>0
    assert bessel_sign(q+1,a-2,a+2,1,91)>0
    assert bessel_sign(q,a+2,z,-1,92)>0
    assert moving_certificate(q,A,B,beta,K,Fraction(1,N-1),Fraction(1,250),"negative")<0
    assert moving_certificate(q,A,B,beta,K,Fraction(0),Fraction(1,N),"laguerre")<0
    return True


def uniform_return_row(row):
    from .edge import moving_certificate
    q,a,b,z,x,y=row
    assert x<y<z
    for X,mode in [(x,"negative"),(y,"positive")]:
        assert moving_certificate(q,X,1,q-1,120,Fraction(0),Fraction(1,250),mode)<0
    return True
