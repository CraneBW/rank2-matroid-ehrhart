import RankTwo.Arithmetic

namespace RankTwo

/-- Binomial coefficient identity in the diagonal differential formula,
    after multiplication by d(d+1)(d-j+1)^2. -/
theorem diagonalCoefficient (d j : Int) :
    d*(d+1)*(d-j+1)^2 + 2*(d+1)*j*(d-j)*(d-j+1) =
    d*(d+1)*(d-j+1)^2 + 2*d*j*(d-j+1)^2 - 2*d*j^2 + 2*(j-1)*j^2 := by
  int_poly

theorem diagonalMultiplier (d t : Int) :
    (d+1-2*t)*(1-t)-2*t*(d+t) = (d+1)*(1-3*t) := by int_poly

/-- Cleared multiplier at an outer Jacobi extremum. -/
theorem outerMultiplier (d q U V : Int) (hv : U+V=1) :
    (d-1)*(d+q)*V*(1+2*U) + q*U*((d-1)-(d+q)*U) =
    (d-1)*(d+q)*V*(1+2*U) + q*(d+q)*U*V - q*(q+1)*U := by
  have hv' : V = 1-U := by omega
  subst V
  int_poly

theorem edgeScale (d q : Int) : (d-1)*(d+q)+q = d*(d+q-1) := by int_poly

theorem edgeMargin (d q B : Int) :
    q*(d+q) - B*q-q*(q+1) = q*(d-1-B) := by int_poly

/-- Homogeneous square underlying the sharp Lobatto bound. -/
theorem lobattoSquare (s U V : Int) :
    (V+s*U)^2 - 4*(1+s)*U*(V-U) = (V-(s+2)*U)^2 := by int_poly

theorem lobattoInequality (s U V : Int) :
    4*(1+s)*U*(V-U) ≤ (V+s*U)^2 := by
  have h := lobattoSquare s U V
  have hn : 0 ≤ (V-(s+2)*U)^2 := Int.sq_nonneg _
  omega

theorem spectralScale (n e : Int) :
    (2*n+e)*(2*n+e+2)-4*n*(n+e+1)=e*(e+2) := by int_poly

/-- m=12+x clears the four-element correction's beta-integral inequality. -/
theorem normFourIdentity (x : Int) :
    let m := x+12
    40*(m-8)*(m-6)*(m-3)*(m-1) - 10*m*(m+2)*(m^2-9*m+15) =
      9360+x*(20340+x*(6830+x*(790+30*x))) := by dsimp; int_poly

theorem normFourPositive (x : Nat) :
    0 < 9360+x*(20340+x*(6830+x*(790+30*x))) := by omega

theorem forwardPascalRatio (n k : Int) :
    (n-k)*(n+k+1)=n*(n+1)-k*(k+1) := by int_poly

theorem reverseAlpha (k q : Int) :
    (k+q)*(k+q-1)+k*(k+q)+k*(k-1)=3*k^2+(3*q-2)*k+q*(q-1) := by int_poly

theorem laguerreProduct (f f' f'' g g' g'' : Int) :
    (f'*g+f*g')^2-f*g*(f''*g+2*f'*g'+f*g'') =
      g^2*(f'^2-f*f'')+f^2*(g'^2-g*g'') := by int_poly

/-- Jets of a product of linear factors, specified by value and slope. -/
def linearJet (factors : List (Int × Int)) : Int × Int × Int :=
  match factors with
  | [] => (1,0,0)
  | (v,w)::rest =>
    let (p,r,s) := linearJet rest
    (v*p,w*p+v*r,2*w*r+v*s)

theorem linearProductsLaguerre (L : List (Int × Int)) :
    let (p,r,s) := linearJet L
    0 ≤ r^2-p*s := by
  induction L with
  | nil => decide
  | cons pair rest ih =>
    obtain ⟨v,w⟩ := pair
    generalize he : linearJet rest = J at *
    obtain ⟨p,r,s⟩ := J
    simp [linearJet, he] at ih ⊢
    have id := laguerreProduct v w 0 p r s
    simp at id
    have h1 : 0 ≤ p^2*w^2 := Int.mul_nonneg (Int.sq_nonneg p) (Int.sq_nonneg w)
    have h2 : 0 ≤ v^2*(r^2-p*s) := Int.mul_nonneg (Int.sq_nonneg v) (by omega)
    omega

end RankTwo

namespace RankTwo

def binomStep (n : Nat) : Nat → Nat
  | 0 => 1
  | k+1 => binomStep n k * (n-k) / (k+1)

def binom (n k : Nat) : Nat :=
  if n < k then 0 else binomStep n (min k (n-k))

def corr (a m j : Nat) : Nat :=
  if j=0 then 0 else ((List.range (a+1)).map fun k =>
    binom k j * binom (m-k-1) (j-1)).sum

def fjsCoeff (parts : List Nat) (j : Nat) : Int :=
  (binom parts.sum (2*j) : Int) - ((parts.map fun a => corr a parts.sum j).sum : Nat)

def weight (parts : List Nat) (k : Nat) : Int :=
  let m := parts.sum
  let count := fun s => (parts.filter (fun a => Nat.ble s a)).length
  if 2*k=m then (k : Int)*(1-(count k : Int)) else
    (m : Int)-(k : Int)*(count k : Int)-((m-k : Nat) : Int)*(count (m-k) : Int)

def weightedNumerator (parts : List Nat) (j : Nat) : Int :=
  ((List.range (parts.sum/2)).map fun i =>
    weight parts (i+1)*(binom i (j-1) : Int)*(binom (parts.sum-i-2) (j-1) : Int)).sum

def homog (h : List Int) (p q : Int) : Int :=
  (h.reverse.foldl (fun (z : Int × Int) c => (p*z.1+c*z.2,q*z.2)) (0,1)).1

def diagBase := (List.range 7).map (fjsCoeff [4,4,4])

theorem diagonalBaseCoefficients : diagBase = [1,36,270,588,390,66,1] := by decide +kernel

theorem diagonalBaseDual : (List.range 6).all (fun i =>
    decide (weightedNumerator [4,4,4] (i+1) = ((i+1 : Nat) : Int)*fjsCoeff [4,4,4] (i+1))) =
    true := by decide +kernel

def rising (a : Nat) : Nat → Nat
  | 0 => 1
  | k+1 => rising a k*(a+k)

def allBinomialSumsPositive : Nat → List Int → Bool
  | 0, xs => xs.head! > 0
  | n+1, xs => xs.head! > 0 && allBinomialSumsPositive n (List.zipWith (·+·) xs xs.tail!)

/-- All Bernstein coefficients after common positive scaling for the Taylor
    minorant of 0F1(;q;-z) at Z=1000q(q+1)/2999. -/
def besselTable (q : Nat) : Bool :=
  let n := 41
  let a : Int := -(1000*(q : Int)*(q+1))
  let xs := (List.range (n+1)).map fun j =>
    a^j * (2999 : Int)^(n-j)*(rising 1 (n-j) : Int)*(rising (q+j) (n-j) : Int)
  allBinomialSumsPositive n xs

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem endpointBernstein : (List.range 27).all (fun i => besselTable (i+2)) = true := by
  decide +kernel

end RankTwo

namespace RankTwo

theorem diagonalBaseSigns :
    ([5,9,13,16,20] : List Int).map (fun i => Int.sign (homog diagBase (-(i^2)) ((28-i)^2)))
      = [-1,1,-1,1,-1] := by decide +kernel

/-- Fu's positive outer coefficients; a list of small classes provides
    the subtracted low-degree correction. -/
def outerCoeff (small : List Nat) (d q j : Nat) : Int :=
  let l := d+q-2
  let m := d+l
  let increments := if j=0 then 0 else
    binom (d-1) j*binom l (j-1) + binom (d-2) j*binom (l+1) (j-1)
  ((binom d j*binom l j+increments : Nat) : Int) -
    ((small.map fun a => corr a m j).sum : Nat)

def moments (coeff : Nat → Int) (d : Nat) (t : Int) : Int × Int × Int :=
  (List.range (d+1)).reverse.foldl (fun (v : Int × Int × Int) j =>
    let h := coeff j
    let k : Int := j
    (v.1*t+h,v.2.1*t+k*h,v.2.2*t+k*k*h)) (0,0,0)

def reversalTest (p : Nat → Int) (d : Nat) (t : Int) : Int :=
  let (v,b,c) := moments p d t
  b*b+v*((d : Int)*v-b-c)

theorem reverseMoments (d v b c : Int) :
    (d*v-b)^2 - v*(d*(d-1)*v-(2*d-1)*b+c) =
    b*b+v*(d*v-b-c) := by int_poly

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem fourClassWitness : reversalTest (outerCoeff [1,3] 564 39) 564 (-661) < 0 := by
  decide +kernel

end RankTwo

namespace RankTwo

/-- Cleared jet partial sum and twice the first omitted absolute term.
    Both use denominator ell*d^(2*(K+1)). -/
def edgeInterval (d K r x : Nat) : Int × Int :=
  let magnitude := fun k =>
    outerCoeff [4] d 29 (d-k) * (rising (k+1-r) r : Int) *
      (x : Int)^(k-r) * (d : Int)^(2*(K+1-k))
  let partialSum := ((List.range (K+1)).map fun k =>
    if k<r then 0 else if k%2=0 then magnitude k else -(magnitude k)).sum
  let radius := 2*magnitude (K+1)
  (partialSum-radius, partialSum+radius)

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem lastRealEdge : (edgeInterval 4887 50 0 291).2 < 0 := by decide +kernel

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem firstNonrealEdge :
    let f := edgeInterval 4888 50 0 291
    let p := edgeInterval 4888 50 1 291
    let s := edgeInterval 4888 50 2 291
    0 < f.1 ∧ 0 < s.1 ∧ max (p.1^2) (p.2^2) < f.1*s.1 := by decide +kernel

end RankTwo

namespace RankTwo

/-- FJS tail for one nonsingleton class. The five entries are J, theta J
    and the three accumulated homogeneous Euler moments of H. -/
def oneLongStep (m p Q : Int) (v : Int × Int × Int × Int × Int) (k : Int) :
    Int × Int × Int × Int × Int :=
  let (J,Y,F,S,T) := v
  let l := m-k
  let jump := (k-l-1)*((Q-p)*Y+k*p*J)/(Q*k*(l+1))
  let jumpY := (k-l-1)*p*(k*J-Y)/(k*Q)
  let Jn := J+jump
  let Yn := Y+jumpY
  let Y2 := p*(k*l*J-m*Y)/(Q-p)
  let Y3 := (Q*Y2+p*(k*l*Y-m*Y2))/(Q-p)
  let Y2n := p*((k-1)*(l+1)*Jn-m*Yn)/(Q-p)
  (Jn,Yn,F+Y/k+jump,S+Y2/k+jumpY,T+Y3/k+Y2n-Y2)

def oneLongMoments (m b : Nat) (p Q : Int) : Int × Int × Int :=
  let a := Q^(m/2)
  let correction := ((m-b : Nat) : Int)*p*Q^(m/2-1)
  let init := (a,0,a-correction,-correction,-correction)
  let (_,_,f,s,t) := (List.range (m-b-1)).foldl
    (fun state i => oneLongStep m p Q state ((m-i : Nat) : Int)) init
  (f,s,t)

theorem forwardMoments (f s t : Int) : s^2-f*(t-s)=s^2+f*(s-t) := by int_poly

set_option maxRecDepth 100000 in
set_option maxHeartbeats 0 in
theorem oneLongWitness :
    let (f,s,t) := oneLongMoments 745 502 (-1) 282
    s^2+f*(s-t)<0 := by decide +kernel

end RankTwo

namespace RankTwo

/-- Difference of reciprocals in the squared norm of a class increment,
    after clearing the positive denominator. -/
theorem incrementNormNumerator (m i : Int) : (m-i)-(m-2*i)=i := by omega

/-- The cubic far-class sufficient condition, with d=x+2. -/
theorem farClassMargin (x : Int) :
    let d := x+2
    8*(d^3-d+3)-d*(d*(d-1)+2*(d+1)^2)=32+x*(38+x*(27+5*x)) := by
  dsimp
  int_poly

theorem farClassPositive (x : Nat) : 0<32+x*(38+x*(27+5*x)) := by omega

end RankTwo
