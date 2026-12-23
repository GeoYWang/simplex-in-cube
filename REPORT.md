# Largest regular simplex in the unit n-cube: n = 4 settled (edge √2); exact conjectural optima for n = 5, 6; explicit lower bounds for n = 8, 9, 10, 12, 13

Date: 2026-12-23 (worker session from 00:35 UTC; n = 4 proof run 00:47–01:04, exact check 01:05–01:09, second proof 01:30–01:37). Folder: `open-problems/simplex-in-cube/`.
Nothing here has been posted, submitted or shared anywhere.

## 1. Problem and status before this work

Let s(n) be the largest edge of a regular n-simplex contained in the unit cube [0,1]^n.

- Upper bound s(n) ≤ √((n+1)/2), with equality iff a Hadamard matrix of order n+1 exists
  (Schoenberg 1937; stated in Maehara–Ruzsa–Tokushige, *Period. Math. Hungar.* 58 (2009) 121–126, and
  Tamura, arXiv:1101.2707). So s(1)=1, s(3)=√2, s(7)=2, s(11)=√6, ... are known.
- s(2) = √6 − √2 = sec 15° (largest equilateral triangle in a square, classical).
- For n+1 not a Hadamard order (n = 4, 5, 6, 8, 9, 10, 12, ...) we found **no published exact value and no
  published proof**. The literature only has asymptotics (MRT 2009: ≥ (1/2 − ε)√n; Tamura 2011 for a common
  barycentre). Fred Lunnon (math-fun mailing list, 2013-09-30) conjectured s(8) = 2 and gave numerical lower
  bounds for n = 9 (2.0045 by search, 2.0655 from a guessed configuration); he calls the "smaller cases" solved,
  apparently meaning numerically (no values or proofs given there).

## 2. Reformulation (exact, short proof)

Put the simplex as the image of e_1..e_{n+1} ∈ R^{n+1} (edge √2) under an isometry of its affine hull onto R^n,
scaled by s/√2. Writing the linear part as an n×(n+1) matrix U with **orthonormal rows and zero row sums**
(equivalently, [1/√(n+1)·1 ; U] is an orthogonal matrix), vertex i has coordinates c + (s/√2)·U_{·i}. It fits in
the unit cube iff (s/√2)·(max_i U_ji − min_i U_ji) ≤ 1 for every j. Hence

    s(n) = √2 / g(n),   g(n) = min_U  W(U),   W(U) = max_j (max_i U_ji − min_i U_ji)   (row "width").

Symmetries: permuting columns (relabel vertices) and signed permutations of rows (symmetries of the cube) preserve
W and the constraints.

## 3. Main result: n = 4

**Theorem (computer-assisted, exact certificates).** s(4) = √2. Equivalently g(4) = 1. The optimum is unique up to the
symmetries of the cube: the regular 4-simplex with vertices

    e_1, e_2, e_3, e_4  and  (φ/2)(1,1,1,1),   φ = (1+√5)/2,

all of whose pairwise distances are √2 ((1−φ/2)² + 3(φ/2)² = 2 because 4p² − 2p − 1 = 0 for p = φ/2).
So the largest regular 4-simplex in the 4-cube is no larger than the largest regular tetrahedron in the 3-cube.

In the U-form: W0 = [ (1/√5)·1 | I_4 − a·J_4 ], a = (5+√5)/20; every row has width exactly 1.

Proof structure (all rigorous):
1. **Canonical form.** By symmetry assume U11 = max|U_ji|, U21 ≥ U31 ≥ U41 ≥ 0, U12 ≥ U13 ≥ U14 ≥ U15. If W(U) ≤ 1,
   then row 1 has entries ≥ U11 − 1 and sum 0, so U11 ≤ 4/5; and U11 ≥ 1/√5 > 7/16 (unit row of 5 entries).
   Root box: U11 ∈ [7/16, 4/5], column-1 entries of rows 2–4 in [0, 4/5], all others in [−4/5, 4/5].
2. **Local lemma** (`code/local4.py`, logs `logs/local_*.log`). For U = W0 + D feasible with r = ‖D‖_max ≤ R:
   each active pair (i,k) of row j (W0_ji − W0_jk = 1) gives width_j(U) ≥ 1 + (D_ji − D_jk); orthonormality gives
   W0Dᵀ + DW0ᵀ = −DDᵀ and W0ᵀD + DᵀW0 = −DᵀD, so with E = D/r: |(W0Eᵀ + EW0ᵀ)_jk| ≤ 5r, |(W0ᵀE + EᵀW0)_il| ≤ 4r. Homogenising (E = D/r) and solving one LP per facet
   E_pq = ±1 (40 facets; at R = 0.08 all are feasible, at R ≤ 0.06 eight are excluded by a separate bound max ±E_pq < 1) with interval weak
   duality (mpmath, 40 digits): **for R = 0.08, min over facets of the max active increment is ≥ 0.1838 > 0**, so
   W(U) ≥ 1 + 0.18·r > 1 for 0 < r ≤ 0.08. (τ ≥ 0.734 at R = 0; τ ≥ 0.043 at R = 0.1.) By symmetry the same holds
   around each image of W0 (6 images satisfy the canonical inequalities).
3. **Branch and bound** (`code/bb4.py`, log `logs/run1.log`). LP relaxation over a box: variables U (20), t,
   90 product variables (same-row and same-column pairs) with McCormick / secant / tangent rows, the equalities
   UUᵀ = I, UᵀU = I − J/5, zero row sums and their RLT products U_jl·Σ_i U_ji = 0 (elastic, slack penalty 10),
   width rows t ≥ U_ji − U_jk, canonical rows (elastic). Every true U in the box gives a feasible LP point of value
   W(U), so LP value > 1 excludes the box. Boxes inside a local ball are excluded by step 2. Widest-coordinate
   bisection, DFS. **Run: 126,535 LPs, 63,265 LP leaves, 6 ball leaves, 0 unresolved; 1022 s on one core.**
4. **Independent exact re-check** (`code/verify4.py`, log `logs/verify_run1.log`). Re-derives the variable layout
   and every LP row separately from bb4.py, replays the bisection tree from the exact root box with Fractions
   (the bisection points are exact rationals), rounds each stored dual vector to 2^-44 (clipped at 0) and evaluates
   the weak-duality bound min_box (c + Aᵀy)ᵀx − yᵀb exactly. Ball leaves: box contained in the 0.08-ball of some
   element of the full orbit of W0 (46,080 signed permutation images computed in interval arithmetic). Result:
   **PASS — all 63,265 LP leaves have bound > 1 (smallest margin 6.1·10⁻⁷), all 6 ball leaves inside a ball, all
   roots covered, tree fully consumed.** Sanity check (`code/verify4_sanity.py`, `logs/verify4_sanity.log`): on 300
   random leaves the true duals pass 300/300; zero duals pass 0/300; another leaf's duals pass 0/300.
5. **Second proof with a different relaxation** (independent B&B and checker; it shares steps 1–2) (`code/bbw.py`, `code/bbw4.py`, exact checker
   `code/verify_w4.py`; logs `logs/bbw4_run.log`, `logs/verify_w4.log`). Feasibility form with T = 1: new variables
   m_j (row minima, m_j ∈ [−4/5, 0]), window constraints m_j ≤ U_ji ≤ m_j + 1 and all their pairwise RLT products
   ((U_ji − m_j)(U_jl − m_j) ≥ 0, (m_j + 1 − U_ji)(m_j + 1 − U_jl) ≥ 0, (U_ji − m_j)(m_j + 1 − U_jl) ≥ 0, i = l included),
   lifted variables U·m and m², everything elastic; objective = total slack. LP value > 0 ⇒ no U with all widths ≤ 1 in
   the box. Same local balls. **Run: 20,207 LPs, 10,101 LP leaves, 6 ball leaves, 322 s. Exact re-check: PASS,
   all 10,101 leaves have certified slack bound > 0 (smallest 6.1·10⁻⁶).** This relaxation is ~6× smaller in tree size.
   (Debugging note: the first versions of bbw had hard window/RLT rows, which made some LPs infeasible without a
   certificate; these were treated as "not pruned", never as pruned, so they only cost time. Fixed by making them elastic.)
6. Conclusion: no feasible U has W(U) < 1, and W(U) = 1 only on the orbit of W0 (LP leaves have bound strictly
   > 1; inside balls W > 1 except at the centre). The width-1 condition also fixes the translation.

Numerics agree: 257 of 300 random SLSQP starts reach W = 1 and all of them are the same configuration up to symmetry
(`code/collect44.py`).

Not formalised in Lean. Checkers are our own Python (bb4 ≈ 180 lines, verify4 ≈ 160 lines, local4 ≈ 150 lines).

## 4. n = 5: exact candidate (lower bound proved exactly, optimality numerical)

Best configuration (2726 of 3000 random starts reach it, nothing better; `logs/big_5.log`):

    s(5) ≥ s5* = 2√3/(y+1) = 1.511173070871355392090679481252…,

where y ≈ 1.292326194735805 is the largest real root of 11y⁴ − 16y³ + 6y² − 4y − 1 (irreducible); s5* is a root of
the irreducible polynomial s⁸ − 28s⁶ + 248s⁴ − 1280s² + 1936. The matrix: entries ±P, ±Q, ±R, ±H divided by √6 with
P = y, Q = (4y+1)(y−1)/(y+1), R = Q − 2y + 2, H = 1 (sign pattern in `code/exact5.py`). Checked exactly in
Q[y]/(f): UUᵀ = I and zero row sums; every row has width exactly (y+1)/√6 (`logs/exact5.log`).
**Proved:** s(5) ≥ s5* (explicit simplex). **Conjectured:** s(5) = s5*. Known upper bound: √3 ≈ 1.732.

Attempts at a branch and bound for n = 5 were far too big for this session, even for weak targets (which would give
s(5) ≤ √2/T): McCormick LP (`code/bbn.py`, `code/knuthn.py`) at T = 0.88: Knuth estimate ~10⁷ nodes; window-RLT LP
(`code/bbw.py`, `code/knuthw.py`) at T = 0.85 / 0.88 / 0.92: estimates 3·10⁶ / 7·10⁵ / ≥10⁸ (heavy-tailed: ~10% of
random dives reach depth 10–27 in the 30-dimensional box). Likely reason: a width close to 2/√6 forces a row close to a
±1/√6 vector, and at most one such row can exist (two ±1 vectors orthogonal to 1 and to each other need 4 | 6), a parity
fact that LP relaxations do not see. Not pursued.

## 5. Other n (numerical, with certified lower bounds)

Search: `code/num_search2.py` (SLSQP on V ∈ O(n), U = VBᵀ, epigraph form; random starts), logs `logs/big_*.log`.
Certified lower bounds: `code/lower_bound.py` turns a numerical U into an exactly orthogonal one (product of Householder
reflections with rational vectors) and bounds the widths in interval arithmetic. Exact witnesses where noted.
"Sharp" = floating-point first-order test (`code/sharp_any.py`, `logs/sharpness.log`): the best configuration is a
strict local minimum with positive first-order growth (value given).

| n | upper bound √((n+1)/2) | best value found (s) | starts reaching it | rigorous lower bound | sharp |
|---|---|---|---|---|---|
| 2 | 1.2247 | 1.0352761804 = √6−√2 (classical, exact) | | | |
| 3 | √2 (Hadamard, exact) | | | | |
| 4 | 1.5811 | **√2 = 1.4142135624 — proved optimal here** | 257/300 | exact | 0.734 (rigorous) |
| 5 | 1.7321 | 1.5111730708713554 | 2726/3000 | exact algebraic (§4) | 0.056 |
| 6 | 1.8708 | 1.5869197874523549 | 476/3000 | **exact algebraic**: all 42 entries in Q(W), W a root of 10784w⁸−10336w⁶+1496w⁴−72w²+1; UUᵀ = I, zero row sums and all widths = W verified exactly mod that polynomial (`code/exact6.py`, `logs/exact6.log`); also ≥ 1.5869197874506 by `lower_bound.py` | 0.043 |
| 7 | 2 (Hadamard, exact) | | | | |
| 8 | 2.1213 | 2 | 2341/3000 | **exact: 9 vertices with coordinates in {0, 1/2, 1}, all squared edges 4** (`logs/exact_8_10.log`) | 0.25 |
| 9 | 2.2361 | 2.0657864346133632 | 15/1695 + 44/3051 (two seeds) | ≥ 2.0657864346110 (certified; vertices `logs/n9_vertices.txt`) | 0.0064 |
| 10 | 2.3452 | 2.1213203435596 = 3/√2 | 5/744 + 6/1499 (two seeds) | **exact: 10 vertices in {0,1/2,1}ⁿ plus one with coordinates c, 1−c, c = (13−3√11)/20** | – |
| 11 | √6 (Hadamard, exact) | | | | |
| 12 | 2.5495 | 2.4494897427831 = √6 | 22/172 | **exact: coordinates in {0, 1/2, 1, c, 1−c}, c = (4−√13)/6** (`logs/exact_8_10.log`) | – |
| 13 | 2.6458 | 2.5026251202640 (search far from saturated) | 2/90 | ≥ 2.50262512026 (certified, `logs/lower_bound_13.log`) | – |

High-precision refinement (`code/refine.py`, Gauss–Newton on the active system to 60 digits, then integer-relation
search) identifies: n = 5: W² is a root of 121u⁴ − 160u³ + 62u² − 14u + 1 (consistent with §4); n = 6: W² is a root of
10784u⁴ − 10336u³ + 1496u² − 72u + 1, i.e. s(6)² would be the smallest root of v⁴ − 144v³ + 5984v² − 82688v + 172544
(irreducible); the n = 6 witness was then made exact (table). (Which entry is a row's max/min is read off numerically at
160 digits; the gaps are of order 10⁻², so this is safe, but it was not done in interval arithmetic.) No relation of degree ≤ 16 found for n = 9.

Observations / conjectures:
- s(4) = s(3), and numerically s(8) = s(7) = 2 and s(12) = s(11) = √6. Conjecture: s(4k) = s(4k−1) = √(2k) whenever a
  Hadamard matrix of order 4k exists. (n = 4 is now proved; s(8) = 2 was already conjectured by Lunnon in 2013.)
- A pen-and-paper family containing the n = 4 optimum (proof is two lines): if H is a *regular* Hadamard matrix of
  order N = 4u² (all row sums 2u; these exist e.g. for N = 4, 16, 36, 64, 100, 144, ...), its rows r_i give N points
  v_i = (1 − r_i)/2 ∈ {0,1}^N of common weight w = 2u² − u and pairwise distance √(N/2); the point p·(1,…,1) with
  p = (2u − 1 + √(4u² + 1))/(4u) ∈ (0,1) is at distance √(N/2) from all of them (solve w(1−p)² + (N−w)p² = N/2).
  Hence s(4u²) ≥ √(2u²) = s(4u² − 1). For u = 1 (H = J − 2I) this is exactly the optimal simplex e_1..e_4, (φ/2)·1.
- n = 9: our certified 2.0657864346 beats Lunnon's 2013 lower bound 9(2√5 − 3√2) = 2.0654569… (his search gave 2.0045).

## 6. Crowding / literature check (2026-12-23, 00:37–00:50 UTC)

- Web: searches for "largest regular simplex" + cube/hypercube, small dimensions, the value 1.51117, "Bernert Reinhold"
  (cited in arXiv:2605.12268, turned out to be about cubes with vertices in Zⁿ, arXiv:2602.22202). Found only MRT 2009,
  Tamura 2011, Clemen–Dumitrescu–Liu (counting regular simplices; unrelated), arXiv:2605.12268 (rational squared edge
  lengths; unrelated), and the 2013 math-fun thread (Lunnon). No exact value or proof for n = 4, 5, 6.
- GitHub issues/PRs (`gh api search/issues`): '"regular simplex" cube' (36 issues, 31 PRs: none about this problem),
  'repo:lefttosolve2/open-math-agents simplex cube' (21 PRs; the only cube/simplex hits are "opg-cube-simplex-conjecture",
  which is Kalai's triangulation conjecture, a different problem), 'Maehara Ruzsa Tokushige' (0), 'regular pentatope
  tesseract largest' (0), 'tetrahedron hypercube largest' (5, unrelated), '"simplex in a cube"' (7, unrelated).
- Not on Tao's optimization-constants list or Epoch's FrontierMath open-problems list as far as we know (neither came up).

## 7. Candidates considered and dropped

Only this problem was examined in depth (chosen within ~10 minutes, 00:37–00:47 UTC). It matches the successful pattern
(old crisp convex-geometry question, finite-dimensional, LP-certifiable) and reuses the cube-in-cube machinery
(the width of a cube in a direction is an ℓ1 norm; here it is the width of a simplex, max_i u_i − min_i u_i).
Briefly considered and not pursued: Croft's problem for regular 4-polytopes (not an established open problem in the
literature), Heilbronn-type and disc-covering constants (on optimisation-benchmark lists used by AI systems), largest
small polygons (active optimisation community).

## 8. Files

- `code/num_search.py`, `code/num_search2.py` (fast SLSQP search), `code/collect44.py` (n=4 optima up to symmetry)
- `code/sic4.py` (W0, symmetry orbit), `code/local4.py` (local lemma), `code/bb4.py` (B&B), `code/verify4.py` (exact
  re-check), `code/verify4_sanity.py`
- `code/exact5.py` (exact n=5 witness), `code/exact_8_10.py` (exact n=8, 10, 12 witnesses), `code/refine.py`, `code/sharp_any.py`, `code/check_local4.py` (random test of the local lemma: 118,104 samples, min (W−1)/r = 0.66 ≥ 0.18), `code/lower_bound.py` (certified lower bound from any numerical U: exact
  rational orthogonal matrix from Householder reflections with rational vectors + interval evaluation)
- `code/bbn.py`, `code/knuthn.py`, `code/knuth4.py` (general-n B&B attempt and tree-size estimates)
- `logs/` (all logs; `*.npy` numerical optima). The 300 MB leaf file `run1.pkl` is kept in /home/user/sic only;
  `bb4.py 0.08 out.pkl` regenerates it in ~17 min.

## 9. Next steps

- n = 5: the window-RLT LP is not enough (see §4). Ideas: add cuts that encode the parity obstruction (at most one row
  near a ±1/√6 vector), bound propagation, an SDP layer, or branch on the combinatorial "contact pattern" (which entries
  attain each row's max/min) instead of on boxes. The local lemma around the n = 5 witness looks easy (first-order
  sharpness 0.056 > 0 in floating point).
- Prove s(8) = 2 (Lunnon's conjecture) or the general s(4k) = s(4k−1) pattern; n = 8 is far beyond box B&B (72 variables).
- Lean formalisation of the n = 4 certificate (10k LP leaves with the window-RLT relaxation) is large but mechanical.
- A short write-up is drafted in `DRAFT_note.md` (not posted).

Note on paths: some scripts read the numerical optima from /home/user/sic*/...; copies of all of them are in `logs/*.npy`
(`sic_best_5_5.npy`, `best2_*_s*.npy`). Big pickles (`run1.pkl` 300 MB, `bbw4.pkl`) are only in /home/user/sic.
