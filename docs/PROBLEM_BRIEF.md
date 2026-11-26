# Problem Brief: Real-Rootedness of Rank-Two Matroid Ehrhart $h^*$-Polynomials Beyond Fu (2026)

## 1. Core Target & Context

We investigate the real-rootedness of the Ehrhart $h^*$-polynomial $h_M^*(t)$ of the base polytope $P(M)$ for loopless connected rank-two matroids $M$ with three parallel classes of sizes $(c, a, b)$ (equivalently, by matroid duality $h_M^*(t) = h_{M^*}^*(t)$, for cycle matroids $M(\Theta(c, a, b))$ of theta graphs $\Theta(c, a, b)$).

### Literature Baseline (Verified up to 2026-11-27)
- **Primary Reference**: Houshan Fu, *"Real-rootedness and ultra log-concavity of rank-two matroid Ehrhart $h^*$-polynomials"*, `arXiv:2609.37439v2` (submitted 2026-09-29; v2 source dated 2026-11-02; full LaTeX source stored locally at `references/2609.37439_src/Manuscript-final.tex`).
- **Companion / Novelty Check (Oct–Nov 2026)**:
  - Ying Cao & Houshan Fu, `arXiv:2610.40496v2` (2026-10-29): crown order polytopes, wheel and whirl matroids (orthogonal to 3-class rank-2 matroids with $c \ge 4$).
  - Feihu Liu & Zihao Zhang, `arXiv:2610.21501v3` (2026-10-15): Ehrhart positivity for paving positroids.
  - Yao Li & Sihong Shao, `arXiv:2610.03122v1` (2026-10-02): Series-parallel extensions and Ehrhart positivity.
  - No preprint on arXiv or Hexagon Math up to 2026-11-27 settles the symmetric diagonal family $(4, a, a)$ or characterizes the real-rootedness boundary for $(4, a, a+\delta)$ / $(c, a, a)$ with $c \ge 4$.

### What Fu (`arXiv:2609.37439v2`) Proved
1. **Theorem 1.1(1)**: If $1 \le c \le 3$ and $c \le a \le b$, then $h_{M(\Theta(c,a,b))}^*(t)$ is real-rooted, with simple negative zeros whenever nonconstant.
   - Proof method: expresses $h^*$ via binomial-product polynomials $J_{a,b}(t) = \sum_{j \ge 0} \binom{a}{j}\binom{b}{j} t^j$, maps $t = -u/(1-u)$ to Jacobi polynomials $\varphi(u) = P_k^{(0,\delta)}(1-2u)$, and uses Jacobi–Gauss–Lobatto quadrature (Lemma 3.2) to certify sign alternation at the critical points $u_i$ of $\varphi$.
2. **Theorem 1.1(2)–(3)**:
   - $h_{M(\Theta(4,561,600))}^*(t)$ is **not** real-rooted (via Laguerre inequality $Q'(x)^2 - Q(x)Q''(x) < 0$ at $x = 481$).
   - For all sufficiently large $a$, $h_{M(\Theta(4,a,a+29))}^*(t)$ is **not** real-rooted (via uniform convergence of scaled reversed polynomials $Q_{d,29}(z)$ as $d = a+3 \to \infty$ and Laguerre violation at $x = 290$).
   - **Crucial Structural Restriction in Fu's Section 4**: Fu assumes $b \ge a + 2$ ($\delta = b - a \ge 2$) so that $\deg h^* = d = a + 3$ with leading coefficient $\binom{d+\delta-2}{d}$. His argument uses $\delta = 29$ (and $\delta = 39$ for the finite witness) and says nothing about $\delta = 0$ (the symmetric diagonal family $(4, a, a)$), $\delta = 1$, intermediate $\delta \in [2, 28]$, or symmetric families $(c, a, a)$ for $c \ge 4$.
3. **Theorem 1.2**: For *every* matroid of rank two or corank two, the $h^*$-coefficient sequence is positive and ultra log-concave of order $d = \deg h_M^*$.
4. **Theorem 3.3**: For parallel-class sizes $(1, 1, a, b)$ ($1 \le a \le b$), $h_M^*(t)$ is real-rooted.

---

## 2. Exact Master Formulas (from Fu, Sections 2 & 5)

Let $M$ be a connected loopless rank-two matroid with parallel-class sizes $(a_1, \dots, a_s)$ ($s \ge 3$) and $m = \sum_{i=1}^s a_i$.

1. **Ferroni–Jochemko–Schröter formula (Fu eq. (2.1))**:
   $$h_M^*(t) = \sum_{j \ge 0} \binom{m}{2j} t^j - \sum_{i=1}^s p^*_{a_i, m}(t), \qquad p^*_{a,m}(t) := \sum_{j \ge 1} \sum_{k=j}^a \binom{k}{j}\binom{m-k-1}{j-1} t^j.$$
2. **Nonnegative expansion (Fu Proposition 5.1)**:
   For $j \ge 1$, with $c_k := \#\{i : a_i \ge k\}$ and $w_k := m - k c_k - (m-k) c_{m-k}$ ($2k < m$), $w_{m/2} := (m/2)(1 - c_{m/2})$ (even $m$):
   $$j h_j^* = \sum_{k=1}^{\lfloor m/2 \rfloor} w_k \binom{k-1}{j-1}\binom{m-k-1}{j-1}, \qquad w_k \ge 0.$$
   And the degree is $d = \min\{\lfloor m/2 \rfloor, m - a_{\max} - 1\}$ for $m \ge 4$ (Fu Lemma 5.2).
3. **Specializing to the Diagonal Family $\Theta(4, a, a)$ ($a \ge 4$)**:
   - Here $m = 2a + 4$ (even), $a_{\max} = a < m/2 = a + 2$, so **$\deg h^* = d = a + 2$** (NOT $a+3$!).
   - By Fu eq. (2.3) with $r = a+1$ and eq. (2.5):
     $$h_{M(\Theta(4,a,a))}^*(t) = J_{a+2, a+2}(t) + 2 \sum_{j=1}^{a+1} \binom{a+1}{j}\binom{a+2}{j-1} t^j - p^*_{4, 2a+4}(t).$$
   - Explicitly, $p^*_{4, m}(t)$ has degree $4$ (for $m \ge 8$):
     $$p^*_{4,m}(t) = 10 t + (10m - 46) t^2 + \bigl(5\binom{m-5}{2} + \binom{m-4}{2}\bigr) t^3 + \binom{m-5}{3} t^4$$
     *(verify coefficients directly from eq. (2.1) before use!)*.
   - Under $t = -u/(1-u)$, $J_{a+2, a+2}$ transforms to the **Legendre polynomial** $P_{a+2}^{(0,0)}(1-2u)$, and the middle sum involves adjacent Jacobi/Legendre polynomials.

---

## 3. Core Questions & Anti-Tunnel-Vision Reflection

### Primary Question
1. **Diagonal family $(4, a, a)$**: Is $h_{M(\Theta(4,a,a))}^*(t)$ real-rooted for **all** integers $a \ge 4$, OR does real-rootedness fail at some (or all sufficiently large) $a$?

### Crucial Self-Reflection & Broader Directions (Do NOT Tunnel-Vision!)
Before committing to a single proof direction, explicitly test and challenge all implicit assumptions:
1. **Do not presuppose the answer for $(4, a, a)$**:
   - Test BOTH sides immediately via exact arithmetic (Sturm / Descartes / exact Laguerre / high-precision mpmath root finding + exact rational certification) and asymptotic scaling analysis!
   - Remember: when $b = a$ ($\delta = 0$), the leading coefficient of $h^*$ is $1$ (not $\binom{a+\delta+1}{a+3}$), the degree drops by $1$ from $a+3$ to $a+2$, and the reversed-polynomial limit behaves differently from Fu's $\delta \ge 2$ analysis. Check whether the Legendre/Jacobi perturbation bound succeeds for $\delta = 0$ (or fails near $u \approx 0$ or $u \approx 1$), AND check whether the scaling limit as $a \to \infty$ (both near $t = 0$ and near $t = -\infty$!) is real-rooted (Bessel-like) or violates Laguerre!
2. **Explore the full boundary around $(4, a, a)$ — do not stop at a single slice if a stronger theorem is within reach**:
   - What happens for **$(4, a, a + \delta)$** across $\delta = 0, 1, 2, \dots, 29$? Is there a **sharp threshold $\delta^*$** separating universal real-rootedness (for all $a$) from eventual non-real-rootedness, OR does EVERY fixed $\delta \ge \delta_0$ fail for large $a$ while $\delta < \delta_0$ succeeds for all $a$?
   - What happens for **general symmetric triples $(c, a, a)$** with $c \ge 4$ ($c = 4, 5, 6, \dots$)? Does $(c, a, a)$ stay real-rooted for ALL $c, a$, or does $(c, a, a)$ fail once $c \ge c_0$?
   - What happens for **balanced triples $(a, a, a)$** ($c = a = b$)?
   - What is the **smallest counterexample** (smallest $m$, smallest $d$, or smallest $a$) to Ferroni's conjecture among ALL rank-two matroids (3 classes or $\ge 4$ classes)? Fu's $(4, 561, 600)$ has $m = 1165$, $d = 564$ — can we beat it drastically, or find the exact minimum?
   - Can the positive/negative results be unified into a clean, publication-grade main theorem covering the complete $(c, a, b)$ / $(4, a, a+\delta)$ / $(c, a, a)$ landscape?

---

## 4. Verification & Deliverable Standards

1. **Exactness & Dual-Path Verification**:
   - Every finite claim (real-rootedness of small/boundary cases, or any non-real-rootedness witness) MUST be certified in **exact rational/integer arithmetic** (zero reliance on floating-point root solvers for proof!).
   - Build two independent computational paths for polynomial construction (`FJS` eq. (2.1) vs nonnegative `w_k` expansion Prop. 5.1 / closed-form binomial-product identity) and cross-check every coefficient.
2. **All-Parameter Analytic Proof**:
   - Any universal statement ("for all $a \ge 4$", "for all sufficiently large $a$", etc.) MUST have a complete, gap-free proof with explicit constants (and ideally an explicit threshold $a_0$ so finite cases $a < a_0$ are individually certified, leaving NO "sufficiently large" gap if feasible!).
3. **Pure Lean 4.36.0 Formalization** (zero `sorry`, zero `Classical.choice` / custom axioms where feasible):
   - Local Lean 4.36.0 toolchain is installed at:
     `/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin`
     (Prepend this directory directly to `PATH` before invoking `lake`/`lean` so `elan` proxy lockfiles outside the workspace are bypassed.)
   - Formalize the key algebraic identities, exact polynomial positivity / inequality certificates, Laguerre/Sturm witness checks, and/or finite base cases cleanly in standalone pure Lean 4 (no external Mathlib download required unless strictly needed; standalone Lean 4 compiles in seconds and is completely self-contained).
4. **Local Python Environment**:
   - `/home/ran/问题/rank2-matroid-ehrhart/.venv/bin/python` (Python 3.13 with `sympy`, `mpmath`, `numpy`, `pytest`).
