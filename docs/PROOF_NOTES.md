# Real zeros on and off the diagonal for rank-two matroid Ehrhart polynomials

Let $H_{\lambda,a,b}(t)$ be the Ehrhart numerator of the connected rank-two matroid whose parallel classes are the parts of the partition $\lambda$, followed by $a,b$. For $\lambda=(c)$ this is also the numerator of the cycle matroid of the theta graph with path lengths $c,a,b$, by affine lattice duality. Write $q=b-a$. All zeros counted as simple below are distinct and strictly negative.

## Results

**Theorem 1 (the four-element strip).** Let $a\ge4$ and let $\lambda$ be **any** partition of 4.

| Offset $q$ | Conclusion |
|---|---|
| $0\le q\le28$ | All zeros are simple and negative for every $a$. |
| $q=29, 4\le a\le4884$ | All zeros are simple and negative. |
| $q=29, a\ge4885$ | Exactly one nonreal conjugate pair. All remaining zeros are simple and negative. |
| $30\le q\le58$ | Set $n=a+3$. All zeros are simple and negative for $n<N_q$. For $n\ge N_q$ there is exactly one nonreal conjugate pair and every other zero is simple and negative. |
| $59\le q\le87$ | All zeros are simple and negative for every $a$. |
| $q=88$ | All zeros are simple and negative for $a\le31813$. Exactly one nonreal conjugate pair occurs for $a\ge31814$, with all other zeros simple and negative. |

In particular $H_{(4),a,a}$ has exactly $a+2$ simple negative zeros. The first offset permitting a failure is 29. Eventual non-real-rootedness is **not monotone in the offset**. The exact first nonreal degrees are as follows.

| $q$ in increasing order | $N_q$ in the same order |
|---|---|
| 29–38 | 4888, 1762, 1154, 901, 765, 684, 633, 600, 579, 568 |
| 39–48 | 564, 565, 572, 584, 602, 624, 653, 689, 733, 787 |
| 49–58 | 854, 940, 1049, 1194, 1392, 1680, 2134, 2952, 4853, 14184 |

**Corollary.** Among all five refinements with $0\le q\le88$, the minimum nonreal ground-set size is exactly 1165. Indeed $m=2n+q-2$, and $N_{88}=31817$ at the second loss. The unique minimizing offset and degree are $(39,564)$. This also proves that Fu's example is exactly the first failure on its own offset.

**Theorem 2 (further diagonals).** For $c=5,6,7$ and every $a\ge c$, all zeros of $H_{(c),a,a}$ are simple and negative. Its degree is $a+\lfloor c/2\rfloor$.

**Theorem 3 (minimum ground-set size in rank two).** The smallest ground set of a rank-two matroid with a non-real-rooted Ehrhart numerator has **745 elements**. A minimizing matroid has one class of size 502 and 243 singleton classes. Its numerator has degree 242. At $t=-1/282$ the ordinary Laguerre determinant is strictly less than $-2459$. Every connected loopless rank-two matroid on 5 through 744 elements has only simple negative zeros. On four elements the uniform matroid has a repeated real zero. This compares ground-set sizes across all parallel-class partitions and does not assert a minimum degree.

**Theorem 4 (one long parallel class).** For a connected rank-two matroid, let the classes other than a largest class of size $b$ have total size $d+1$, $d\ge2$. If $b\ge d^3$, the numerator has only simple negative zeros. In the three-class family $(4,a,a+q)$ the stronger condition $4q>(a+3)(2a+13)$ suffices for all $a\ge4$ and all offsets. Section 9 proves a partition-dependent rational criterion that can be tighter than either bound.

**Further finite results.** All triples $(c,a,a)$ with $8\le c\le a\le60$, and all balanced triples $(a,a,a)$ with $4\le a\le248$, have simple negative zeros. All five refinements of $(4,561,600)$ have a nonreal conjugate pair, including the four-class example $(1,3,561,600)$. Theorem 3 also covers every symmetric triple with $2a+c\le744$. The unbounded offset classification and the general balanced sequence remain open in this investigation.

Our starting identities and quadrature rule come from §§2–5 of [Houshan Fu, arXiv:2609.37439v2](https://arxiv.org/abs/2609.37439v2). Fu's counterexample has 1165 elements, and his theorem at offset 29 gives an eventual failure. We use the same FJS convention and Jacobi normalization throughout. The Bessel comparisons below are derived from differential equations.

## 1. Exact coefficients

Put $m=a+b+|\lambda|$, $C_r=p^*_{r,m}$, $P=\sum_{r\in\lambda} C_r$, and $S=H+P$. The FJS formula gives
$$
 [t^j]C_r=\sum_{i=j}^r {i\choose j}{m-i-1\choose j-1},\qquad
 H=\sum_j {m\choose 2j}t^j-C_a-C_b-P .
$$
The $C_r$ have zero constant term. In particular
$$
 C_4=10t+(10m-45)t^2+
 \left[{m-4\choose2}+4{m-5\choose2}\right]t^3+{m-5\choose3}t^4 .
$$
The factors 45 and 4 here correct the provisional expression in the problem brief. Write $J_{k,l}=\sum_j {k\choose j}{l\choose j}t^j$, $k+l=m$, and $E(k,l)=C_{k-1}-C_{k-2}$. Fu's block identity gives $S=J_{k,l}+(C_{k-1}-C_a)+(C_{l-1}-C_b)$ whenever these block sizes apply. Thus

* in the centered four-element representation, $k=a+2, l=b+2$, one has $S=J_{k,l}+E(k,l)+E(l,k)$;
* for the outer representation $q\ge2$, take $n=a+3, l=n+q-2$. Then
$$
 S=J_{n,l}+E(n,l)+E(n-1,l+1),\qquad
 s_j=[t^j]S={n\choose j}{l\choose j}
 +{n-1\choose j}{l\choose j-1}+{n-2\choose j}{l+1\choose j-1}.                 \tag{1}
$$
Its leading coefficient is $\ell={n+q-2\choose q-2}$. For $q=0,1$ the centered formula has degree $n=a+2$ and leading coefficient $1,2n+1$, respectively. The correction does not reach these degrees.

The independent coefficient construction uses Fu's Proposition 5.1. For $c_i=\#\{a_s\ge i\}$ over all classes define $w_i=m-ic_i-(m-i)c_{m-i}$ for $2i<m$, and $w_i=i(1-c_i)$ at $2i=m$. Then
$$
 jh_j=\sum_{i=1}^{\lfloor m/2\rfloor} w_i {i-1\choose j-1}{m-i-1\choose j-1}.
$$
The exact division by $j$, the nonnegativity of every weight and the agreement with FJS are checked in the finite certificates. The degree for $m\ge4$ is $\min(\lfloor m/2\rfloor,m-\max a_s-1)$.

## 2. Values at Jacobi extrema

Let $n=k, e=l-k\ge0$, $u=-t/(1-t)$, and $\phi=(1-u)^nJ_{n,l}(-u/(1-u))=P_n^{(0,e)}(1-2u)$. Its $n-1$ interior critical points $u_i$, in increasing order, have signs $(-1)^i$. Set $g=-(1-u)^nP(-u/(1-u))$. At each critical point write $(1-u)^n S=F(u)\phi(u)$.

Here are the contiguous identities needed to compute $F$. They follow coefficientwise from Pascal's rule, including the terminal coefficient when one index exceeds the other. For $J=J_{k,l}$ and $\theta=t\partial_t$,
$$
 J_{k-1,l+1}-J=\frac{k-l-1}{k(l+1)}\big((1-t)\theta J+k tJ\big),\qquad
 E(k,l)=\theta J/k+J_{k-1,l+1}-J .                                      \tag{2}
$$
Indeed the coefficient of $(1-t)\theta J+ktJ$ is $(l+1){k\choose j}{l\choose j-1}$, and $[t^j]E(k,l)={k-1\choose j}{l\choose j-1}$. In shifted coordinates
$$
 (1-u)^n E(n,l)=u\phi+u\left(\frac1{l+1}-\frac un\right)\phi'.
$$
Applying (2) with indices interchanged gives the centered four-element multiplier
$$
 F=1+(1+n/l)u-\frac{q(q-1)u}{l(n+1)(1-u)} .                              \tag{3}
$$
In particular $F=1+2u$ on the diagonal. Equivalently on this diagonal,
$S=(1-2t/(n+1))J+2t(n+t)J'/[n(n+1)]$.

For the second increment in (1), let $\psi=(1-u)^{n-1}J_{n-1,l+1}$. Formula (2) gives $(1-u)\psi=\phi-(e+1)u\phi'/[n(l+1)]$. The Jacobi equation at a critical point is $u(1-u)\phi''=-n(l+1)\phi$. There $\psi=\phi/(1-u)$ and $\psi'=(e+2)\phi/(1-u)^2$. The second increment therefore has multiplier
$$
 u+\frac{(e+2)u}{1-u}\left(\frac1{l+2}-\frac{u}{n-1}\right).
$$
Writing $q=e+2, D'=(n-1)(n+q)$, the outer four-element multiplier becomes
$$
 F=1+\left(2+\frac q{n-1}\right)u-\frac{q(q+1)u}{D'(1-u)}.              \tag{4}
$$

## 3. Perturbation bounds

Fu's positive Jacobi–Gauss–Lobatto weights imply at every interior extremum
$$
 |g/\phi|^2\le n(n+e+1)u(1-u)I(P,m),\qquad
 |\phi|^{-2}\le n(n+e+1)/(e+1).
$$
The first bound uses the quadrature polynomial $g^2/[u(1-u)]$, of degree at most $2n-2$ with zero endpoint values. The second uses the constant 1. For $p_j=[t^j]P$, beta integration gives the exact rational function
$$
 I=\int_0^1 g^2(1-u)^e/[u(1-u)]\,du
 =\sum_{i,j\ge1}\frac{(-1)^{i+j}p_ip_j(i+j-1)!}{(m-1)\cdots(m-i-j)}.    \tag{5}
$$
Also $4n(n+e+1)=m(m+2)-e(e+2)$. If $F\ge1+s u$, then
$u(1-u)/(1+s u)^2\le1/[4(1+s)]$ by the square $(1-(s+2)u)^2$. It suffices that $m(m+2)I<16(1+s)$.

For $P=C_4$, (5) is $10(m^2-9m+15)/[(m-8)(m-6)(m-3)(m-1)]$. For $q=0,1$, (3) gives $s=3/2$ for every $a\ge4$. At $m=12+x$, clearing $40-m(m+2)I$ gives the strictly positive numerator
$$
 9360+20340x+6830x^2+790x^3+30x^4 .
$$
For the other four partitions, the corresponding ascending coefficient lists after clearing the positive denominator in reduced form are
$$
 (967392,653400,169108,21194,1295,31),\quad(1504,448,28),\quad
 (19408,6828,780,29),\quad(1712,424,24)
$$
in order $(3,1),(2,2),(2,1,1),(1,1,1,1)$. Thus all interior signs persist. The endpoint signs are $+,(-1)^n$ since $H(0)=1$ and $h_n>0$. The intermediate value theorem gives $n$ distinct negative zeros, exhausting the degree. This proves the primary diagonal without a finite cutoff.

For later use the following two bounds follow from exactly the same beta sums.

* For every refinement of 4, $m\ge100$ implies $m(m+2)I<32$.
* For $P=C_c, c=5,6,7, m\ge100$, one has $m(m+2)I<48$.

The full integer certificates are generated by (5), taking the coefficients in $x=m-100$ of $16(1+s)\operatorname{den}(I)-m(m+2)\operatorname{num}(I)$. Each coefficient is strictly positive. The denominators are products of $m-j$ with $j\le2c$, positive in this range. The lists and norms are in `certificates/algebra.json`.

On the half $u\ge1/2$, the direct bound
$$
 |g/\phi|\le 2n\,2^{-(n-c)}\,2^{c+1}(3n)^{c-1}                            \tag{6}
$$
applies when $m\le3n, e\le n$ and $c=|\lambda|$. Indeed $[t^j]C_r\le{r+1\choose j+1}m^{j-1}$. For the listed partitions $\sum_{r\in\lambda}2^{r+1}\le2^{c+1}$. Each term $u^j(1-u)^{n-j}\le2^{-(n-c)}$ there. Bound (6) is $<1/2000$ at $c=4,n=50$, and $<1/2$ for $5\le c\le7,n=80$. Each bound decreases thereafter because $(1+1/n)^c<2$.

## 4. A comparison at the endpoint

For (4) let $v=1-u, N=n(n+q-1)=D'+q$. In increasing $v$-order the critical points are the zeros of $Y(v)=P_{n-1}^{(q-1,1)}(1-2v)$. The Jacobi equation, after multiplication by $1-v$ and setting $Z=(1-v)Y$, reads
$$
 v Z''+q Z'+\frac{N}{1-v}Z=0 .                                            \tag{7}
$$
Define the regular entire solution $G_q(s)=\sum_{j\ge0}(-s)^j/[j!(q)_j]$, where $(q)_j=q(q+1)\cdots(q+j-1)$. It solves $sG_q''+qG_q'+G_q=0$. Its positive zeros $b_1<b_2<\cdots$ are $j_{q-1,i}^2/4$ in Bessel notation. Only certified lower bounds for these numbers enter the proof.

If $v_i$ is the $i$-th zero in (7), then
$$
 N\,v_i/(1-v_i)\ge b_i.                                                     \tag{8}
$$
To see this, on $[0,v_i]$ compare (7) with $G_q(Kv)$, $K=N/(1-v_i)$. In self-adjoint form the coefficient multiplying the solution is $v^{q-1}N/(1-v)\le v^{q-1}K$, with common leading coefficient $v^q$. Both regular solutions can be normalized to 1 at zero. Their weighted Wronskian vanishes there. Before either first zero, its derivative has the comparison sign. If the faster solution stayed positive through the slower solution's first zero, integration would contradict the sign of the derivative at that zero. Between each pair of consecutive zeros of the slower solution the same Wronskian argument forces a zero of the faster one (strict comparison in the interior). This gives (8), including the ordering at the singular left endpoint.

If $b_i>B_0$, put $B=q(q+1)/B_0$. Equations (4) and (8) give at this node and all farther nodes (larger $v$)
$$
 F/u\ge 3-B+q(n-1-B)/D',\qquad
 x:=n^2v/(1-v)\ge n B_0/(n+q-1).                                          \tag{9}
$$
Indeed $1/v\le1+N/B_0$ and $1/u\ge1$.

For $2\le q\le28$ we certify $b_1>1000q(q+1)/2999$. On $[0,z]$ with $z=1000q(q+1)/2999$, the odd Taylor truncation of $G_q$ at degree 41 is a lower bound, since the omitted terms alternate and decrease. Every one of its 42 Bernstein coefficients
$$
 \sum_{j=0}^i {i\choose j}{41\choose j}^{-1}
           \frac{(-z)^j}{j!(q)_j},\qquad 0\le i\le41,
$$
is positive for each of the 27 offsets. This finite arithmetic statement is independently proved by the Lean kernel. Thus $F/u>1/1000$ by (9). For $n\ge50, u\le1/2$, (4) gives $F\ge1+u$, using $2q(q+1)\le D'$ (also for $q=29$). Sections 2–3 now preserve all signs. On the other half use (6) and $F>1/2000$. For $n<50$, the rational sign certificates of Section 8 cover each refinement. This completes the interval of universal offsets.

## 5. Sharp transition and the return to real zeros

For $q\ge2$ use the signed normalized reversal
$$
 Q(x)=\ell^{-1}\sum_{k=0}^n(-1)^k h_{n-k}(x/n^2)^k .
$$
For $0<u<1$, its sign at $x=n^2(1-u)/u$ is $(-1)^n$ times the sign of the transformed $H$. Thus, if the last $r$ Jacobi critical points in **increasing $u$-order** are skipped, $n-r-1$ zeros already occur between 0 and the retained nodes, as soon as their signs are preserved. If $0<x_1<\cdots<x_r$ before the first retained node in $x$-order give $\operatorname{sgn}Q(x_j)=(-1)^j$, the signs at 0, these $r$ points, and the retained node yield the other $r+1$ zeros. The sign at the retained node in $Q$ is $(-1)^{r+1}$.

**Uniform rational jet enclosures.** Put $R=1/n$. In (1), divide the three contributions to $s_{n-k}$ by $\ell n^{2k}$ and index them by $s=0,1,2$. A contribution starts at $k=s$. Its initial value is, respectively,
$$
 1,\quad (1-R)/[(q-1)q],\quad
 (1+(q-1)R)(1-R)(1-2R)/[(q-1)q(q+1)(q+2)].
$$
Successive values $B_{k,s}$ satisfy
$$
 \frac{B_{k+1,s}}{B_{k,s}}=
 \frac{(1-kR)(1-(k+s-\mathbf1_{s=2})R)}
 {(k+1-s)(k+q-1+s)}.                                                       \tag{10}
$$
This is the quotient of successive binomial products. At truncation and termination use (10) as a multiplication identity, with terms past degree $n$ taken to be zero. For $n\ge L>K+5$, the jet through $k=K$ is exact for the original coefficients because $n-k>4$. The order-$j$ truncation $T_j(R)$ is a rational polynomial obtained by multiplying each coefficient by $(-1)^k k^{\underline j}x^{k-j}$, $j=0,1,2$. For $k=K+1$ an absolute tail bound is
$$
 e_j=2\left(1+\frac{q-1}{L}\right) k^{\underline j}x^{k-j}
 \sum_{s=0}^2\frac{(q-2)!}{(k-s)!(k+q-2+s)!}.                            \tag{11}
$$
Indeed $0\le h_i\le s_i$, every numerator factor in (10) through a nonzero term is at most 1, and the consecutive absolute-term ratio for each majorant is at most
$x(k+1)/[(k+1-j)(k-1)(k+q-1)]\le1/2$, decreasing thereafter. All applications check this last rational inequality.

For an interval $[A,B]$ the code bounds polynomial values by their Bernstein coefficients, or by outward rational Horner intervals. Explicitly, if $T(A+(B-A)y)=\sum c_j y^j$ has degree $h$, its $i$-th Bernstein coefficient is $\sum_{j\le i} c_j {i\choose j}/{h\choose j}$. The Bernstein basis is nonnegative and sums to one. This also explains how to reproduce every closed-interval assertion without root approximation.

**Offset 29.** The degree is $n=a+3$.

1. For $7\le n<50$ use the finite brackets. For $50\le n\le1000$ use $b_1>288$, certified by $G_{29}>0$ on $[0,288]$ (odd truncation of degree 51). Here $B=870/288=145/48$, and (9) gives $F/u>1/1000$: the positive summand is at least $29(1-B/49)/1029$. Bounds (5) and (6) finish this range.
2. For $1000\le n\le4887$, omit the last critical point. We have $b_2>340$: $G_{29}>0$ through 288, $G_{30}>0$ on $[288,292]$, and $G_{29}<0$ on $[292,340]$, using degrees 51, 51, 52. Since $G'_{29}=-G_{30}/29$, at most one zero occurs before 340. Formula (9) preserves all retained signs and places their $x$-coordinates above $340000/1028>291$. At $x=291, K=50$, the upper Bernstein coefficient of $T_0$ on $[1/4887,1/1000]$, plus (11), is less than $-35/10^{15}$. Thus $Q(291)<0$, and the splice with $r=1$ finishes this range.
3. For **every** $n\ge4888$, at the same $x=291,K=50$, the upper Bernstein coefficient of $T_1^2-T_0T_2$ on $[0,1/4888]$, plus $2M_1e_1+e_1^2+M_0e_2+M_2e_0+e_0e_2$, is less than $-28/10^{23}$. Here $M_j$ is the maximum absolute Bernstein coefficient of $T_j$ on that interval. Consequently $Q'^2-QQ''<0$. For a real-rooted polynomial the determinant equals $Q^2\sum_i(x-r_i)^{-2}\ge0$ away from its zeros and is nonnegative there by continuity. The retained extrema from part 2 already force $n-2$ distinct negative zeros. The remaining two are a conjugate pair.

The first nonreal degree here is 4888. The argument uses the same strict inequalities for every residual partition of 4. In particular it covers the adjacent integers on either side of the transition, with no inference from a continuous interpolation of root locations.

**The next negative window.** For $30\le q\le58$, take $L=100000, K=90$ in (10)–(11). In order of increasing $q$ the integer witnesses $x$ are
$$
313,333,354,376,399,422,445,470,494,520,546,573,600,627,655,
684,713,743,773,803,834,866,897,930,962,996,1029,1064,1098.
$$
Horner bounds for each $T_j$ on $[0,1/L]$, enlarged by $e_j$, give closed boxes $[f,g],[p,r],[h,i]$ satisfying $\max(p^2,r^2)<\min(fh,fi,gh,gi)$ in all 29 rows. This proves the stated negative window.

**The return window.** For $59\le q\le87$ omit the last two nodes. Each row $(q,A,B,Z,x_1,x_2)$ of `return-windows.json` certifies the following ordered intervals and strict signs:
$$
\begin{array}{c|ccccc}
 & [0,A-2]&[A-2,A+2]&[A+2,B-2]&[B-2,B+2]&[B+2,Z]\\
\text{function}&G_q&G_{q+1}&G_q&G_{q+1}&G_q\\
\text{sign}&+&+&-&-&+
\end{array}
$$
Odd Taylor lower bounds of degree 121 and even upper bounds of degree 122, in the Bernstein basis, certify all entries. By $G_q'=-G_{q+1}/q$ there are at most two zeros through $Z$. Each row has $q(q+1)/Z<2999/1000$, so (9) and (6) preserve the signs at all retained nodes. On $u\le1/2$ the bulk bound $2q(q+1)\le D'$ again applies. The row inequalities $0<x_1<x_2<100000Z/(100000+q-1)$ put both proposed samples before the retained nodes. With $K=120,L=100000$, (10)–(11) certify $Q(x_1)<0<Q(x_2)$. For example the row for $q=60$ uses $(A,B,Z,x_1,x_2)=(1105,1311,1406,1172,1265)$. The splice with $r=2$ proves all $n$ zeros simple and negative.

**Completion at every integer in the two wider windows.** The preceding fixed samples suffice for $n\ge100000$. To reach the exact boundaries we evaluate at a moving rational point
$$
 x(R)=A/[B(1+\beta R)],\qquad \beta=q-1 .
$$
For derivative order $j$, multiply $T_j(R,x(R))$ by $[B(1+\beta R)]^{K-j}$ to get a polynomial $U_j(R)$. In constructing this polynomial the term of index $k$ has factor $A^{k-j}[B(1+\beta R)]^{K-k}$. This is just evaluation of the jet at a point, so no derivative of $x(R)$ is involved. The two terms in the cleared determinant have the same power $2K-2$. On any rational cell $[l,h]$, use (11) with $x=x(l)$ and lower degree bound $L=\lfloor 1/h\rfloor$. Multiply its bound by $[B(1+\beta h)]^{K-j}$. The same Bernstein-hull formula and determinant error estimate as at offset 29 now apply to $U_j$.

For $30\le q\le58$ each integer row $(q,N,A,B,\beta,K,C,Z)$ in `transitions.json` certifies all of the following statements. This is a finite rational-arithmetic lemma.

1. $G_q>0$ on $[0,C-2]$, $G_{q+1}>0$ on $[C-2,C+2]$, and $G_q<0$ on $[C+2,Z]$. The lower and upper Taylor degrees are 91 and 92. Therefore $b_2>Z$.
2. $A/B<Z$ and $q(q+1)/Z<2999/1000$. By (9) the moving point precedes the second node in increasing $x$-order for every $n$. For $n\ge250$ the retained signs follow from (5), (6) and $2q(q+1)\le D'$.
3. The upper bound for the cleared value is strictly negative throughout $[1/(N-1),1/250]$. The upper bound for the cleared Laguerre determinant is strictly negative throughout $[0,1/N]$. The test uses $B=1000$ and $K=80$ in all 29 rows.

For example $q=39$ uses $N=564$ and $A/B=513789/1000$. Before $N$ use the splice with one omitted node. From $N$ onward the $n-2$ retained sign changes and the strict Laguerre violation give exactly one nonreal conjugate pair. For $59\le q\le87$, use the same two endpoint numerators $x_1,x_2$ in the return-window table as $A$, with $B=1$, $K=120$ and $R\in[0,1/250]$. The upper bound for the first cleared value and the upper bound for the negative of the second cleared value are both strictly negative in every row. Since $x_2<Z$, the moving points precede the third node by (9). This proves real-rootedness throughout the return window for $n\ge250$.

Finally, for $n<250$ in either window we have $m=2n+q-2\le583$. The all-partition certificate in Section 8 proves simple negative zeros for all those inputs. This closes the classification, including every integer adjacent to a boundary. The tests also reconstruct all top coefficients used at every adjacent pair of degrees by the two general matroid formulas.

**The second loss.** At $q=88$, the same five sign intervals as in the return proof, now with $(A,B,Z)=(2277,2605,2750)$ and Taylor degrees 135 and 136, show that the third critical point lies beyond the required cutoff. With $\beta=87$, take moving numerators $2430$ and $2618058/1000$, in increasing order. Both are below $Z$. For $K=135$ the first value of $Q$ is strictly negative on $0\le R\le1/250$. At the second point $Q$ is strictly positive on $1/31816\le R\le1/250$ and its Laguerre determinant is strictly negative on $0\le R\le1/31817$. These are again exact Bernstein hulls with (11). The full splice gives all real zeros up to degree 31816. For larger degrees the retained nodes give $n-3$ zeros and the first moving point gives one more between it and $x=0$. The determinant accounts for the last two. For $n<250$ the ground-set size is at most 584. This finishes a classification for every integer $a\ge4$ at every offset from 0 through 88.

## 6. Symmetric triples with five, six and seven in the small class

Write $n=a+\lfloor c/2\rfloor$, $e=c\bmod 2$ and use the centered blocks $n,n+e$. The uncorrected part consists of the following increments in addition to $J_{n,n+e}$. For $c=5$ there are two copies of $E(n,n+1)$ and one $E(n+1,n)$. For $c=6$ there are two copies each of the first and second outer increments in Section 2 with $e=0$. For $c=7$ there are two copies of each outer increment with $e=1$, and one $E(n+1,n)$. This is the telescoping block identity of Section 1. At critical points the swapped term in the odd cases has multiplier $nu/(n+1)$ by (2).

Thus $c=5$ has $F=1+(2+n/(n+1))u$. For $c=6,7$, set $q=e+2$ in (4) **only as the Jacobi parameter plus two**. The new multiplier is $2F_{(4)}-1+e n u/(n+1)$. For $n\ge80, u\le1/2$ it is at least $1+2u$, so (5) applies. On the other half, (9) with $B_0=q(q+1)/2$ gives the stronger bound
$$
 F/u=1/u+4+2q/(n-1)-2q(q+1)/(D'v)+e n/(n+1)\ge5-2B+2q(n-1-B)/D'\ge1 ,
$$
where $B=2$. The required first-zero bounds $b_1>3$ for $G_2$ and $b_1>6$ for $G_3$ follow by the positive degree-15 Bernstein minorants. Now use (6). For $n<80$ use the dual-path finite sign brackets. The endpoint degree and signs are supplied by the degree formula and positivity. This proves Theorem 2.

## 7. The two scaling limits

For fixed $q$ and a fixed refinement of 4 the origin scale is $t=-x/n^2$. Its limit is $G_1(x)=J_0(2\sqrt{x})$, interpreting the expression by its power series. In the centered formula the leading binomial product has scaled coefficient tending to $1/(j!)^2$, and the two increments have one fewer power of $n$. Each fixed correction coefficient is $O(n^{j-1})$. The inequality ${n+h\choose k}\le (n+|h|)^k/k!$, with fixed shifts, bounds the scaled series and its derivatives on compact subsets by convergent factorial series. This proves locally uniform convergence.

At negative infinity use the actual degree, reverse, divide by the leading coefficient and scale by $n^2$ as in Section 5. For $q=0$ the limit is $3G_1-2G_2$: the $k$-th unsigned coefficient is $(1+2k/(k+1))/(k!)^2$. For $q=1$ it is $1/[k!(k+1)!]+1/[2(k-1)!(k+2)!]$, with the second summand zero at $k=0$. These follow by reversing the centered products and using leading coefficients 1 and $2n+1$. Factorial bounds as in the forward calculation give compact convergence. Their zeros are positive real by Theorem 1 and Hurwitz's theorem (constant term 1 and positivity on the negative axis).

For $q\ge2$, (10) at $R=0$ gives the limiting entire function
$$
 \frac{(q-2)!}{q!}\big((q(q-1)-3x)G_{q+1}(x)-2xG'_{q+1}(x)\big).
$$
Indeed the common coefficient numerator is $(k+q)(k+q-1)+k(k+q)+k(k-1)=3k^2+(3q-2)k+q(q-1)$. The differential equation reduces the resulting Euler-operator square. The factorial majorants in (11) prove locally uniform convergence of the first two derivatives as well. This explains why using the outer degree at $q=0$ would change the problem. The finite and uniform sign conclusions above use exact enclosures.

**Balanced triples on the two scales.** For $m=3a$ put $d=\lfloor m/2\rfloor$ and use the scale $m^2$. At the origin the limiting coefficient of $(-x)^j$ in $H_{(a),a,a}(-x/m^2)$ is
$$
 \frac{1}{9^j}\sum_{u+v+w=j}\frac{1}{(u+v)!(v+w)!(w+u)!}\qquad(u,v,w\ge0).
$$
Indeed the majority interpretation of the correction $C_a$ uses a set of size $a+1$. Replacing it by size $a$ changes only $O(m^{2j-1})$ subsets for fixed $j$. The three actual disjoint classes then contribute the counts with no strict majority among $2j$ positions. Their occupancies are uniquely $(j-u,j-v,j-w)$ with $u+v+w=j$. Dividing the multinomial count by $(2j)!$ gives the formula.

At the far endpoint the signed reversal $\sum_k(-x)^k h_{d-k}/(h_d m^{2k})$ tends to $\cos\sqrt{x}$ along even $m$ and to $\sin(\sqrt{x})/\sqrt{x}$ along odd $m$. In fact this last conclusion holds for any sequence of connected partitions with $d=\lfloor m/2\rfloor$ and $d-\max a_i\to\infty$. For fixed $k$, $h_{d-k}=\binom m{2k}$ (even) or $\binom m{2k+1}$ (odd) eventually, and $h_d$ is respectively 1 or $m$. In all degrees the uniform binomial coefficients dominate, so the relevant factorial series dominate locally uniformly on the complex plane, including on the forward scale. This identifies a real-zero far-end limit on the balanced diagonal. The all-degree balanced question also involves the forward limit and roots between the two scales.

## 8. Finite verification and scope of the formal proof

A row $(N,i_1,\dots,i_{d-1})$ of the finite sign certificate uses the distinct points $t_j=-(i_j/(N-i_j))^2$. Integer homogeneous Horner evaluation gives signs $(-1)^j$, with $+$ at zero and $(-1)^d$ toward negative infinity. Together these give $d$ distinct negative zeros. When a row is shared by multiple refinements every polynomial is checked separately. The additional symmetric survey uses this same proof, including independent one-polynomial checks of the balanced triples through 128. The all-partition minimum theorem extends the balanced range to 248. A signed primitive remainder sequence independently counts distinct negative zeros on all 43,531 connected partitions on 3 through 32 elements. Its sole multiple-root case is the explicitly factored $(1,1,1,1)$, with $H=(1+t)^2$.

For each $5\le m\le160$, a second exact check proves simultaneous signs over **every** partition, grouped by largest class $b$. At any mesh point homogenize to degree $\lfloor m/2\rfloor$, and call the resulting values of the even binomial polynomial and the corrections $E,W_i$. The remaining classes partition $r=m-b$ into parts at most $k=\min(b,r-1)$. For these partitions compute the smallest and largest sums of $W_i$. Start at part size one with $L(s)=U(s)=sW_1$. On admitting part $i$, process $s=i,i+1,\ldots$ and update $L(s)\gets\min(L(s),W_i+L(s-i))$, similarly with max for $U$. Every partition either omits $i$ or is obtained by adding one $i$. Thus $[E-W_b-U(r),E-W_b-L(r)]$ encloses every polynomial in the group. Strict alternating signs suffice. The stored hashes are replay indices for these deterministic integer checks. The checker independently verifies the uniform coefficient and every class increment against the weighted formula, proving equality for every partition in each group. Disconnected rank-two matroids have $J_{a-1,b-1}$ as numerator and hence have real zeros by the same Jacobi transform. Deleting loops preserves the numerator.

For the five witnesses at order 1165 we use the ordinary reversal $V(y)=y^d H(1/y)$. Its Laguerre determinant is strictly negative at $y=-1/661$. Both coefficient constructions, three exact Horner jets and the determinant numerator are checked. The five witnesses include three, four, five and six parallel classes. A larger ground-set search and its range are detailed below.

The Lean 4.36.0 development is standalone. It checks the cleared coefficient and multiplier identities, the Lobatto square and bound, the diagonal norm margin, the reversed-coefficient algebra, the product Laguerre identity, the diagonal base coefficients and their two constructions, rational sign samples, all 27 first-zero Bernstein tables, a full finite four-class Laguerre witness, the minimum-order witness and both adjacent offset-29 edge boxes. Its product lemma is formulated for integer jets. Sections 2–7 supply the real analysis (orthogonality, quadrature, comparison, interval zero counts and compact convergence). The uniform interval enclosures and the full finite census are replayed by Python. The audit prints the axioms of every exported theorem. The symbolic identities use at most `propext` and `Quot.sound`. The finite witness theorems and the 27 Bernstein tables have empty axiom lists. No audited theorem uses `Classical.choice`.

From the project root run `.venv/bin/python -m pytest -v`. In `lean/`, run `lake build` and `lake env lean Audit.lean` with the supplied Lean 4.36.0 binary directory first on PATH. Certificates are local, with no network input. The supplied Fu source is used read-only.


**Proof of Theorem 3.** For all $5\le m\le726$, take the whole mesh $N=4m$. For $727\le m\le744$, retain the same coarse mesh and insert every $i/(64m)$ between $1/24$ and $1/12$ inclusive, mapped to $t=-(i/(64m-i))^2$. These extra points resolve close roots near the origin. For each order there are $m-2$ largest-class groups. Each group has the full $d-1$ strict intermediate signs, certified simultaneously for all its partitions. In total the computation covers 275650 groups. At each rational mesh point let
$$
 L_k=\min_{1\le i\le k} W_i/i,\qquad U_k=\max_{1\le i\le k} W_i/i .
$$
The previous partition envelope may be replaced by the wider interval $[E-W_b-rU_k,E-W_b-rL_k]$. This follows by summing the bound for each part of the remaining partition. Only integer cross-products are needed. The order record lists $m$, mesh factor, number of groups missing the full sign count, and first missing largest class. Both last fields are zero in all 740 certificate rows.

For fast exact evaluation let $n=\lfloor m/2\rfloor$, sample $t=p/Q$, and maintain $J=Q^nJ_{k,l}(p/Q)$ and $Y=Q^n\theta J_{k,l}(p/Q)$ with $l=m-k$. Start at $k=m$ with $J=Q^n,Y=0$. For the step $(k,l)\mapsto(k-1,l+1)$,
$$
 \Delta J=\frac{(k-l-1)((Q-p)Y+kpJ)}{Qk(l+1)},\qquad
 \Delta Y=\frac{(k-l-1)p(kJ-Y)}{Qk}.
$$
The first is (2). Applying $\theta$ to (2) and using $(1-t)\theta^2 J+mt\theta J-k l tJ=0$ gives the second. This differential identity itself follows from successive binomial coefficient ratios. The increment for $W_{k-1}-W_{k-2}$ is $Y/k+\Delta J$ for $k\ge2$ and zero at $k=1$. Prefix sums produce the $W_i$; $E=Q^n+W_{m-1}$. Every division is exact from the binomial identities. `src/envelope.py` and the GMP accelerator implement this calculation. For every order through 744 the two general formulas are also compared coefficientwise for the uniform term and for every possible single class increment. Linearity then gives equality for every partition, including every group certified by the accelerator. The smaller all-partition program uses the direct FJS sums and exact integer knapsack. These proof checks supplement the cases constructed explicitly by both general formulas.


For the matching upper bound set $b=502$, $m=745$ and $H=\sum_j{745\choose2j}t^j-C_{502}-243t$. The independent weighted formula gives identical coefficients. Homogeneous Horner evaluation at $-1/282$ yields the following **strict rational box**:
$$
 H>127/10^6,\qquad |H'|<36,\qquad H''>29000000 .
$$
It already gives $H'^2-HH''<36^2-127\cdot29=-2387<0$. The full signed numerator over $282^{482}$ in `minimum-witness.json` gives the sharper bound $<-2459$. Lean independently accumulates the Euler jets of the complementary tail $1+\sum_{i=b+1}^{m-1}(C_i-C_{i-1})-243t$. If $F,S,T$ are the homogeneous values of $H,\theta H,\theta^2H$, the sign test is $S^2+F(S-T)<0$. For the block polynomials the additional Euler derivatives follow from $Y_2=p(klJ-mY)/(Q-p)$ and $Y_3=(QY_2+p(klY-mY_2))/(Q-p)$. This evaluates the same polynomial in 242 block shifts. Loop deletion and the disconnected Jacobi formula discussed above complete the passage to arbitrary rank-two matroids.


## 9. A norm identity and an unbounded real-rooted region

Let $D_i=C_i-C_{i-1}$ for $1\le i<m/2$, and define
$$
 \langle A,B\rangle_m=\int_0^1 A(-u/(1-u))B(-u/(1-u))
                      (1-u)^{m-1}\,du/u .
$$
This is precisely the squared norm (5) when $A=B=P$. **The increments $D_i$ are orthogonal**, with
$$
 \langle D_i,D_j\rangle_m=\mathbf1_{i=j}\frac{i}{(m-2i)(m-i)}.             \tag{12}
$$
Indeed, the coefficient of $t^{h+1}$ in $D_i$ is $\binom i{h+1}\binom{m-i-1}h$. The shifted Jacobi binomial formula identifies
$$
 D_i(-u/(1-u))=-u(1-u)^{-i}P_{i-1}^{(1,m-2i)}(1-2u).
$$
If $i<j$, the inner product pairs $P_{j-1}^{(1,m-2j)}$ with $(1-u)^{j-i-1}P_{i-1}^{(1,m-2i)}$ in its own Jacobi weight. The latter has degree at most $j-2$. For the diagonal put $v=i-1$, $\beta=m-2i$, $J=P_v^{(1,\beta)}(1-2u)$, $w=u(1-u)^\beta$, and $h=\int wJ^2$. The shifted Jacobi norm is $h=i/[m(m-i)]$. Integration of $(u w J^2)'$ over the unit interval, with zero boundary values, gives
$$
 \beta\int_0^1 wJ^2/(1-u)=(2+\beta+2v)h=mh .
$$
Here $\int w uJ'J=vh$ by orthogonality. This proves (12) and also gives a separate exact derivation of all the norm evaluations in Section 3. The binomial formula and normalization are standard. [NIST DLMF, classical orthogonal polynomial measures and norms](https://dlmf.nist.gov/18.3) and [explicit Jacobi representations](https://dlmf.nist.gov/18.5).

**Proof of Theorem 4.** Write the remaining classes as $r_1,\ldots,r_s$ and $c_i=\#\{j:r_j\ge i\}$. Suppose first that $b\ge d-1$ and every $r_j\le d-1$. By the block identity with $m=b+d+1$,
$$
 H=J_{d,b+1}+C_{d-1}-\sum_j C_{r_j}
   =J_{d,b+1}+\sum_{i=1}^{d-1}(1-c_i)D_i.
$$
The perturbation after the Jacobi transform vanishes at both endpoints. Equation (12) and Section 3 give the following sufficient condition for $d$ simple negative zeros:
$$
 \frac{d(b+2)}4
 \sum_{i=1}^{d-1}\frac{i(1-c_i)^2}{(m-2i)(m-i)}<1 .                       \tag{13}
$$
In particular write $S=\sum_{i=1}^{d-1}i(1-c_i)^2$. Since $m-i\ge b+2$ and $m-2i\ge b-d+3$, it is enough that $4(b-d+3)>d S$. We have
$$
 S\le d(d-1)/2+\sum_i i c_i^2\le d(d-1)/2+(d+1)^2 .
$$
For the second inequality expand the double sum over pairs of classes. The sum of $i$ up to $\min(r_j,r_k)$ is at most $r_jr_k$. The bound $b\ge d^3$ now suffices. Twice the strict comparison margin at $b=d^3$, with $d=2+x$, is $32+38x+27x^2+5x^3>0$. The only excluded residual partition with a part exceeding $d-1$ is $(d,1)$, because its total is $d+1$ and at least two parts remain. This is Fu's three-class theorem with smallest part 1, including simple negative zeros for $d\ge2,b\ge d^3$.

For $(4,a,a+q)$ the displaced block has $d=a+3$, $b=a+q$, and $S=1+2+3+4+(a+1)+(a+2)=2a+13$. The claimed offset bound follows. For a refinement $\lambda$ of 4 replace the 10 from the first four terms by $\sum_{i=1}^4 i\#\{r\in\lambda:r\ge i\}^2\le16$. Thus $4q>(a+3)(2a+19)$ works simultaneously for all five refinements. Condition (13) and the finite-offset classification have different quantifiers and both apply as stated.

**Corollary (all offsets at fixed small $a$).** Every $(4,a,a+q)$ with $4\le a\le32$ has simple negative zeros for **every** $q\ge0$. Every refinement of 4 enjoys the same conclusion for $4\le a\le30$. Indeed, the first sufficient bound leaves only ground sets of size at most $2a+4+\lfloor(a+3)(2a+13)/4\rfloor$. This is increasing in $a$ and equals 741 at $a=32$. The refinement bound gives the same expression with 19 replacing 13, hence at most 715 at $a=30$. Theorem 3 covers both ranges. More generally, for each specified $a$, a complete finite decision for its entire offset row is to test integers from 0 through the corresponding floor by exact Sturm counting; all larger offsets satisfy Theorem 4.

## Remaining scope

The results classify every $a$ for offsets through 88 and prove (13) in an unbounded region. For $q\ge89$ outside the sufficient region, this investigation gives the exact `src.ehrhart.is_real_rooted(parts)` decision for any specified connected partition. It compares the distinct negative Sturm count with the degree minus the gcd degree, accounting for multiplicities. A uniform classification over that complement and a theorem for every balanced triple are open here. The ground-set minimum in Theorem 3 covers arbitrary numbers of parallel classes. The separate minimum over exactly three classes outside the strip of Theorem 1, and a minimum measured by degree, have not been determined.
