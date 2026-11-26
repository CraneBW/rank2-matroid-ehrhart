import json
from hashlib import sha256
from pathlib import Path
from fractions import Fraction
from itertools import combinations_with_replacement

import pytest

from src.ehrhart import choose, correction, fjs, laguerre_at, sturm_counts, verified, weighted
from src.finite import REFINEMENTS, check_row, finite_groups, partitions
from src.bounds import bessel_sign, bernstein_bessel, norm_margin
from src.edge import boundary_29
from src.envelope import dual_atoms, partition_envelopes
from src.windows import negative_boxes, return_row

CERT=Path(__file__).resolve().parents[1]/"certificates"


def read(name):
    return json.loads((CERT/name).read_text())


def test_domain_and_two_constructions():
    from src.ehrhart import is_real_rooted
    assert all(is_real_rooted(p) for p in [(1,1,1),(1,1,1,1),(4,4,4)])
    for parts in combinations_with_replacement(range(1,9),3):
        h=verified(parts)
        expected=min(sum(parts)//2,sum(parts)-max(parts)-1) if sum(parts)>=4 else 0
        assert len(h)-1==expected and min(h)>0
    for parts in [(), (3,4), (0,1,2), (-2,3,4), (True,2,3)]:
        with pytest.raises(ValueError):
            fjs(parts)


def test_outer_coefficients_and_corrected_quartic():
    for a in range(4,14):
        for q in range(30):
            m=2*a+4+q
            assert correction(4,m)==(10,10*m-45,(m-5)*(5*m-28)//2,choose(m-5,3))
            k,l=a+2,a+q+2
            h=verified((4,a,a+q))
            for j in range(len(h)+2):
                centered=(choose(k,j)*choose(l,j)+choose(k-1,j)*choose(l,j-1)
                          +choose(l-1,j)*choose(k,j-1))
                actual=h[j] if j<len(h) else 0
                assert centered==actual+(correction(4,m)[j-1] if 1<=j<=4 else 0)
                if q>=2:
                    d=k+1
                    assert centered==(choose(d,j)*choose(d+q-2,j)
                                     +choose(d-1,j)*choose(d+q-2,j-1)
                                     +choose(d-2,j)*choose(d+q-1,j-1))


def test_bernstein_and_beta_certificates():
    for q in range(2,29):
        assert min(bernstein_bessel(q))>0
    for p in REFINEMENTS:
        assert min(norm_margin(p,Fraction(3,2),12))>0
        assert min(norm_margin(p,1,100))>0
    for c in (5,6,7):
        assert min(norm_margin((c,),2,100))>0
    assert bessel_sign(2,0,3,1,15)>0 and bessel_sign(3,0,6,1,15)>0


def test_all_finite_root_brackets():
    rows=read("finite-signs.json")
    groups=list(finite_groups())
    assert len(rows)==len(groups)
    for (kind,x,y,row),(label,a,b,parts) in zip(rows,groups,strict=True):
        assert (kind,x,y)==(label,a,b)
        check_row([verified(p) for p in parts],row)


def test_exhaustive_sturm():
    for m,total,repeated in read("small-orders.json"):
        n=r=0
        for p in partitions(m):
            if len(p)<3:
                continue
            h=verified(p)
            left,right,g=sturm_counts(h)
            if g:
                assert p==(1,1,1,1) and h==(1,2,1)
                r+=1
            else:
                assert left-right==len(h)-1
            n+=1
        assert (n,r)==(total,repeated)


def test_partition_envelopes():
    records=read("partition-envelopes.json")
    assert [m for m,_,_ in records]==list(range(5,161))
    for m,N,digest in records:
        dual_atoms(m)
        rows=partition_envelopes(m,N)
        assert all(len(r)==min(m//2,m-b-1)-1 for b,r in enumerate(rows,1))
        assert sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()==digest


def test_transition_29():
    a,b=boundary_29()
    assert a < -Fraction(35,10**15) and b < -Fraction(28,10**23)
    assert bessel_sign(29,0,288,1,51)>0
    assert bessel_sign(30,288,292,1,51)>0
    assert bessel_sign(29,292,340,-1,52)>0


def test_negative_and_return_windows():
    rows=list(negative_boxes())
    assert [q for q,_ in rows]==list(range(30,59)) and all(v<0 for _,v in rows)
    rows=read("return-windows.json")
    assert [r[0] for r in rows]==list(range(59,88))
    assert all(return_row(row) for row in rows)


def test_witness_refinements():
    cert=read("witnesses.json")
    for row in cert:
        h=verified(row["parts"])
        d=len(h)-1
        assert (d,sum(row["parts"]))==(row["degree"],row["ground_set"])
        rev=tuple(reversed(h))
        value,first,second,L=laguerre_at(rev,-1,661)
        assert L<0
        assert sha256(str(L).encode()).hexdigest()==row["determinant_sha256"]
        assert L==first*first-value*second


def test_machine_readable_algebra():
    data=read("algebra.json")
    for row in data["norms"]:
        from src.bounds import correction_norm
        assert str(correction_norm(row["parts"]))==row["norm"]
        assert norm_margin(row["parts"],Fraction(row["slope"]),row["start"])==row["margin"]
    for row in data["bessel"]:
        assert Fraction(row["min_bernstein"])==min(bernstein_bessel(row["q"],row["degree"]))
        assert Fraction(row["z"])==Fraction(1000*row["q"]*(row["q"]+1),2999)


def test_all_integer_offset_boundaries():
    from src.windows import transition_row, uniform_return_row
    rows=read("transitions.json")
    assert [r[0] for r in rows]==list(range(30,59))
    assert all(transition_row(row) for row in rows)
    assert min((2*N+q-2,q,N) for q,N,*_ in rows)==(1165,39,564)
    assert all(uniform_return_row(row) for row in read("return-windows.json"))


def test_boundary_tail_coefficients():
    # Exact FJS and weighted evaluation restricted to the indices in the
    # adjacent-integer certificates. This also handles degrees above 14000.
    for q,N,*_ in [(29,4888),*read("transitions.json"),(88,31817)]:
        for d in (N-1,N):
            m=2*d+q-2
            parts=(4,d-3,d+q-3)
            for k in range(52 if q==29 else 137 if q==88 else 82):
                j=d-k
                outer=(choose(d,j)*choose(d+q-2,j)+choose(d-1,j)*choose(d+q-2,j-1)
                       +choose(d-2,j)*choose(d+q-1,j-1))
                by_fjs=choose(m,2*j)-sum(choose(i,j)*choose(m-i-1,j-1)
                    for a in parts for i in range(j,a+1))
                by_weights=0
                for i in range(j,m//2+1):
                    left=sum(a>=i for a in parts)
                    right=sum(a>=m-i for a in parts)
                    w=m-i*left-(m-i)*right if 2*i<m else i*(1-left)
                    by_weights+=w*choose(i-1,j-1)*choose(m-i-1,j-1)
                assert by_fjs==outer and j*outer==by_weights


def test_grid_recurrence_matches_fjs_and_weights():
    from src.envelope import grid_atoms, ratio_scan
    for m in (9,20,31,52):
        for p,q in [(-1,1),(-25,49),(-64,9)]:
            E,W=grid_atoms(m,p,q)
            powers=[p**j*q**(m//2-j) for j in range(m//2+1)]
            for a in range(1,m-1):
                assert W[a]==sum(c*t for c,t in zip(correction(a,m),powers[1:]))
            for a in range(1,m//3+1):
                parts=(a,a,m-2*a)
                assert E-sum(W[a] for a in parts)==sum(c*t for c,t in zip(verified(parts),powers))
    assert ratio_scan(31)==[]


def test_minimum_witness():
    r=read("minimum-witness.json")
    parts=tuple(k for key,count in r["class_multiplicities"].items()
                for k in [int(key)]*count)
    h=verified(parts)
    assert (sum(parts),len(h)-1)==(r["ground_set"],r["degree"])==(745,242)
    nums=laguerre_at(h,*r["argument"])
    assert nums==tuple(map(int,r["homogeneous_jet"]+[r["laguerre_numerator"]]))
    assert Fraction(nums[-1],282**r["laguerre_denominator_power"]) < -2459


def test_global_minimum_census(tmp_path):
    from src.envelope import ratio_scan
    import os
    import subprocess
    import shutil
    cert=read("order-scan.json")
    rows=cert["results"]
    assert [r[0] for r in rows]==list(range(5,745))
    assert cert["b_groups"]==sum(m-2 for m in range(5,745))
    assert all(r==[m,4 if m<=726 else 64,0,0] for r,m in zip(rows,range(5,745)))
    assert cert["fine_region"]==[1,24,1,12]
    cc=shutil.which("g++")
    if cc is None:
        for m,f,_,_ in rows:
            assert ratio_scan(m,f,m>726)==[]
        return
    binary=tmp_path/"envelope_scan"
    source=CERT.parent/"src"/"envelope_scan.cpp"
    subprocess.run([cc,"-O3","-std=c++17","-fopenmp",str(source),
                    "-lgmpxx","-lgmp","-o",str(binary)],check=True)
    env=dict(os.environ,OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS",str(min(12,os.cpu_count() or 1))))
    result=[]
    for args in [["5","726","4"],["727","744","64","focused"]]:
        run=subprocess.run([str(binary),*args],check=True,capture_output=True,text=True,env=env)
        result.extend([int(s) for s in line.split()] for line in run.stdout.splitlines())
    assert sorted(result)==rows


def test_dual_formulas_for_every_partition_through_744():
    from src.envelope import dual_formula_range
    dual_formula_range(744)


def test_variable_point_and_truncation_against_exact_polynomials():
    from src.edge import jet_polynomials,moving_jets
    from math import prod
    for d,q,cutoff in [(64,28,29),(100,39,36),(254,60,45)]:
        h=verified((4,d-3,d+q-3));ell=h[-1]
        r=Fraction(1,d)
        A,B,beta=117,7,q-1
        point=Fraction(A,B)/(1+beta*r)
        scale,polys=moving_jets(q,A,B,beta,cutoff,2)
        fixed_scale,fixed=jet_polynomials(q,13,cutoff)
        for j in range(3):
            def direct(x):
                return sum((-1)**k*prod(range(k-j+1,k+1))*x**(k-j)
                           *Fraction(h[d-k],ell*d**(2*k)) for k in range(j,cutoff+1))
            assert sum(c*r**i for i,c in enumerate(polys[j]))==(
                direct(point)*scale*(B*(1+beta*r))**(cutoff-j))
            assert sum(c*r**i for i,c in enumerate(fixed[j]))==direct(Fraction(13))*fixed_scale


def test_orthogonal_increment_identity_and_unbounded_region():
    from src.bounds import correction_norm,increment_norm,remote_bound
    import sympy as sp
    m=sp.Symbol("m")
    for parts in (*REFINEMENTS,(5,),(6,),(7,)):
        v=[sum(a>=k for a in parts) for k in range(1,max(parts)+1)]
        rhs=sum(k*c*c/((m-2*k)*(m-k)) for k,c in enumerate(v,1))
        assert sp.factor(rhs-correction_norm(parts))==0
    for a in range(4,23):
        d=a+3
        q=d*(2*a+13)//4+1
        assert remote_bound((4,a),a+q)<1
    for parts in [(1,1,1),(1,2,3),(2,2,2),(3,4,8)]:
        d=sum(parts)-1
        assert remote_bound(parts,d**3)<1
    assert increment_norm([1,0,2],12)==Fraction(1,110)+Fraction(12,54)


def test_second_loss_at_offset_88():
    from src.edge import moving_certificate
    r=read("second-transition.json")
    q,N=r["q"],r["N"]
    assert (q,N,r["beta"])==(88,31817,87)
    a,b,z=r["bessel"]
    cuts=[(q,0,a-2,1),(q+1,a-2,a+2,1),(q,a+2,b-2,-1),
          (q+1,b-2,b+2,-1),(q,b+2,z,1)]
    assert all(bessel_sign(v,l,h,sg,135 if sg==1 else 136)>0 for v,l,h,sg in cuts)
    A,B=r["x2"]
    assert r["x1"]<Fraction(A,B)<z and q*(q+1)*1000<2999*z
    for point,l,h,mode in [((r["x1"],1),0,Fraction(1,250),"negative"),
                           ((A,B),Fraction(1,N-1),Fraction(1,250),"positive"),
                           ((A,B),0,Fraction(1,N),"laguerre")]:
        assert moving_certificate(q,*point,87,r["K"],Fraction(l),h,mode)<0
