# Real-Rootedness of Rank-Two Matroid Ehrhart $h^*$-Polynomials Beyond Fu (2026)

Complete analytic proofs, dual-path exact rational/integer certificates, a GMP C++ all-partition census, and a standalone Lean 4.36.0 formalization settling the real-rootedness of the symmetric diagonal family $\Theta(4,a,a)$, classifying the four-element strip across offsets $0 \le q \le 88$, proving orthogonality of class increments, and determining the **exact minimum ground-set size (745)** of any non-real-rooted rank-two (or corank-two) matroid Ehrhart $h^*$-polynomial.

This work builds directly on Houshan Fu, *"Real-rootedness and ultra log-concavity of rank-two matroid Ehrhart $h^*$-polynomials"* ([arXiv:2609.37439v2](https://arxiv.org/abs/2609.37439)), and Ferroni–Jochemko–Schröter (*Adv. Appl. Math.* **141**, 2022, [arXiv:2106.08183](https://arxiv.org/abs/2106.08183)).

---

## Main Results

Let $H_{\lambda,a,b}(t)$ denote the Ehrhart $h^*$-polynomial of the connected loopless rank-two matroid whose parallel-class sizes are the parts of a partition $\lambda$, together with $a$ and $b$. For $\lambda = (c)$, matroid duality yields $H_{(c),a,b}(t) = h^*_{M(\Theta(c,a,b))}(t)$, the $h^*$-polynomial of the cycle matroid of the theta graph $\Theta(c,a,b)$. Write $q = b - a$.

1. **Theorem 1 (Complete Classification of the Four-Element Strip, $0 \le q \le 88$).**
   For every integer $a \ge 4$ and **every** partition $\lambda \vdash 4$ (all five refinements $(4), (3,1), (2,2), (2,1,1), (1,1,1,1)$):
   - **$0 \le q \le 28$**: All zeros of $H_{\lambda,a,a+q}(t)$ are **simple and negative** for every $a \ge 4$. In particular, for the symmetric diagonal family $\Theta(4,a,a)$ ($q=0$) and near-diagonal $\Theta(4,a,a+1)$ ($q=1$), the proof uses a single Jacobi–Gauss–Lobatto norm inequality with **zero finite cutoff**.
   - **$q = 29$**: Simple negative zeros for $4 \le a \le 4884$ ($d = a+3 \le 4887$); **exactly one nonreal conjugate pair** (and $d-2$ simple negative zeros) for every $a \ge 4885$ ($d \ge 4888$).
   - **$30 \le q \le 58$**: For each offset $q$, there is a **unique sharp transition degree $N_q$** ($d = a+3$): simple negative zeros for $d < N_q$, and exactly one nonreal conjugate pair for every $d \ge N_q$.
     - $N_{29..38}$: `4888, 1762, 1154, 901, 765, 684, 633, 600, 579, 568`
     - $N_{39..48}$: `564, 565, 572, 584, 602, 624, 653, 689, 733, 787`
     - $N_{49..58}$: `854, 940, 1049, 1194, 1392, 1680, 2134, 2952, 4853, 14184`
     - Across all five refinements and $0 \le q \le 88$, the unique minimum nonreal ground-set size is **$m = 1165$** at $(q, N_q) = (39, 564)$, proving that Fu's $\Theta(4,561,600)$ is the exact first failure on offset 39.
   - **$59 \le q \le 87$ (Non-Monotonicity / Return to Real-Rootedness)**: All zeros are again **simple and negative for every $a \ge 4$**. Eventual non-real-rootedness is **not monotone in the offset $q$**.
   - **$q = 88$ (Second Loss)**: Simple negative zeros for $a \le 31813$ ($d \le 31816$); **exactly one nonreal conjugate pair** for every $a \ge 31814$ ($d \ge 31817$).

2. **Theorem 2 (Further Symmetric Diagonals).**
   For $c \in \{5, 6, 7\}$ and every integer $a \ge c$, $H_{(c),a,a}(t)$ has degree $a + \lfloor c/2 \rfloor$ and only simple negative zeros.

3. **Theorem 3 (Exact Minimum Ground-Set Size in Rank Two and Corank Two).**
   The smallest ground set of **any** rank-two (or corank-two) matroid whose Ehrhart $h^*$-polynomial is not real-rooted has **745 elements** — **420 elements smaller** than Fu's 1165-element counterexample:
   - **Upper bound ($m = 745$)**: The connected rank-two matroid with one parallel class of size $502$ and $243$ singleton classes (degree $d = 242$) violates the Laguerre inequality at $t = -1/282$, with $H'(-1/282)^2 - H(-1/282)H''(-1/282) < -2459 < 0$ (verified in both exact Python rational arithmetic and the axiom-free Lean 4 kernel).
   - **Lower bound ($m \le 744$)**: Every connected loopless rank-two matroid on $5 \le m \le 744$ elements has only simple negative zeros (certified across all 275,650 largest-class partition groups via exact integer ratio envelopes), while $m \le 4$ and all disconnected / looped rank-two matroids are real-rooted (with $U_{2,4}$ having $(1+t)^2$).

4. **Theorem 4 (Exact Orthogonality of Class Increments & Unbounded Real-Rooted Region).**
   Under the shifted Jacobi–Lobatto inner product $\langle A, B \rangle_m = \int_0^1 A(-u/(1-u)) B(-u/(1-u))(1-u)^{m-1}\frac{du}{u}$, the correction increments $D_i = p^*_{i,m} - p^*_{i-1,m}$ ($1 \le i < m/2$) are **pairwise orthogonal**:
   $$\langle D_i, D_j \rangle_m = \delta_{ij} \frac{i}{(m-2i)(m-i)}.$$
   Consequently, if a connected rank-two matroid has largest parallel class $b$ and remaining classes of total size $d+1$ ($d \ge 2$), then $b \ge d^3$ implies simple negative zeros. For $(4,a,a+q)$, the sharper quadratic threshold $4q > (a+3)(2a+13)$ suffices for all $a \ge 4$ (and $4q > (a+3)(2a+19)$ simultaneously for all $\lambda \vdash 4$). Combined with Theorem 3, every $(4,a,a+q)$ with $4 \le a \le 32$ — and every refinement $H_{\lambda,a,a+q}$ with $4 \le a \le 30$ — has only simple negative zeros for **every** offset $q \ge 0$.

---

## Repository Layout

| Path | Description |
|---|---|
| `paper/main.tex` | Standalone LaTeX manuscript with full proofs, tables, and bibliography |
| `docs/PROOF_NOTES.md` | Complete technical proof notes and derivation index |
| `docs/PROBLEM_BRIEF.md` | Initial literature audit (cutoff 2026-11-27) and problem specification |
| `src/ehrhart.py` | Dual-path exact coefficient engines (FJS eq. (2.1) & nonnegative $w_k$ Prop. 5.1), exact Sturm PRS, exact Laguerre jets |
| `src/bounds.py` | Exact Bernstein–Bessel sign certifiers, symbolic beta-integral norms, orthogonality norm bounds |
| `src/edge.py` | Uniform rational jet enclosures in $R=1/n$ and moving-point $x(R) = A/[B(1+\beta R)]$ certificates |
| `src/windows.py` | Offset-window ($30 \le q \le 58$, $59 \le q \le 87$) and second-loss ($q=88$) exact verifiers |
| `src/finite.py` | Exact rational alternating-sign bracket verification for finite base ranges and survey triples |
| `src/envelope.py` | Exact integer partition envelopes (knapsack + grouped ratio bounds) and affine dual-formula range check |
| `src/envelope_scan.cpp` | OpenMP + GMP exact integer accelerator verifying all 275,650 largest-class groups for $5 \le m \le 744$ |
| `tests/test_ehrhart.py` | Complete 19-test verification suite replaying all certificates and compiling/running `envelope_scan.cpp` live |
| `certificates/` | Machine-readable exact JSON certificates (`algebra.json`, `transitions.json`, `return-windows.json`, `second-transition.json`, `minimum-witness.json`, `order-scan.json`, `finite-signs.json`, `partition-envelopes.json`, `small-orders.json`, `witnesses.json`, `lean-audit.json`) |
| `lean/` | Standalone Lean 4.36.0 formalization (`RankTwo/Arithmetic.lean`, `RankTwo.lean`, `Audit.lean`) with 27 audited theorems |

---

## Verification Scope (Analytic vs. Exact Computation vs. Lean 4)

- **Lean 4.36.0 (`lean/RankTwo.lean`, `lean/Audit.lean`)**: Standalone, zero `sorry`, zero warnings, zero `Classical.choice`. Formally checks 27 exported theorems:
  - 19 symbolic algebraic/positivity theorems (axioms: `[propext, Quot.sound]` only): diagonal & outer critical-point multipliers, sharp Lobatto square inequality, diagonal beta-norm margin positivity (`normFourIdentity`/`normFourPositive`), Laguerre product rule & real-rooted linear-product inequality (`linearProductsLaguerre`), reversed & Euler moment reductions, and the cubic far-class margin (`farClassMargin`/`farClassPositive`).
  - 8 exact finite/witness theorems (empty axiom list `[]`, kernel-reduced via `decide +kernel`): base $(4,4,4)$ dual-path coefficients & alternating signs, all 27 degree-41 Bernstein–Bessel first-zero tables for $2 \le q \le 28$ (`endpointBernstein`), the 4-class Laguerre witness $(1,3,561,600)$ (`fourClassWitness`), both adjacent offset-29 edge boxes at $d=4887, 4888$ (`lastRealEdge`, `firstNonrealEdge`), and the 745-element minimum counterexample $(502, 1^{243})$ at $t=-1/282$ (`oneLongWitness`).
- **Exact Python + GMP C++ (`tests/test_ehrhart.py`)**: Replays every rational Bernstein enclosure, moving-point transition ($q=29..88$), beta-norm certificate, dual-formula equivalence up to $m=744$, exhaustive Sturm count ($m \le 32$, 43,531 connected partitions), knapsack partition envelopes ($5 \le m \le 160$), and live GMP C++ grouped ratio envelopes ($5 \le m \le 744$).
- **Analytic Bridges (`paper/main.tex`, `docs/PROOF_NOTES.md`)**: Standard Jacobi polynomial orthogonality, Jacobi–Gauss–Lobatto quadrature (Shen–Tang–Wang), singular-endpoint Sturm–Picone comparison with ${}_0F_1(;q;-s)$, intermediate value theorem sign splicing, and compact convergence of the two scaling limits.

---

## Reproducing All Checks

### 1. Python & GMP C++ Verification Suite

Requirements: Python 3.11+ (`pytest`, `sympy`, `mpmath`, `numpy`), plus `g++` with `libgmp-dev` (`-lgmpxx -lgmp -fopenmp`) for the fast C++ replay (if `g++` is absent, the test falls back to pure Python `ratio_scan`).

```bash
python3 -m venv .venv
.venv/bin/pip install pytest sympy mpmath numpy
.venv/bin/python -m pytest -v
```

Expected result: **19 passed** (~2 minutes on a 12-thread CPU including live compilation and execution of `src/envelope_scan.cpp` over all $5 \le m \le 744$).

### 2. Lean 4.36.0 Build and Axiom Audit

Requirements: Lean 4.36.0 (`leanprover/lean4:v4.36.0`).

```bash
cd lean
lake build
lake env lean Audit.lean
```

Expected result: **8/8 build jobs succeeded**, zero warnings/errors/`sorry`, 27 exported theorems with 8 axiom-free and 19 using only `[propext, Quot.sound]`.

### 3. LaTeX Manuscript

```bash
cd paper
pdflatex main.tex && pdflatex main.tex
```

---

## License

Released under the [MIT License](LICENSE).
