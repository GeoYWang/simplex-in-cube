# The largest regular 4-simplex in the 4-cube has edge √2

Let s(n) be the largest edge of a regular n-simplex contained in the unit cube [0,1]^n. It is known that
s(n) ≤ √((n+1)/2), with equality iff a Hadamard matrix of order n+1 exists (Schoenberg 1937; see Maehara–Ruzsa–Tokushige 2009),
and s(2) = √6 − √2. For the other n we found no exact value or proof in the literature.

**Theorem (computer-assisted).** s(4) = √2. Up to the symmetries of the cube the optimum is unique: the simplex with
vertices e₁, e₂, e₃, e₄ and (φ/2)(1,1,1,1), φ = (1+√5)/2.

So the largest regular 4-simplex in the 4-cube is no larger than the largest regular tetrahedron in the 3-cube.
Not formalised in Lean; the checkers are our own Python.

## Reformulation

Write the simplex as the image of e₁, …, e_{n+1} under an isometry of its affine hull. Its linear part is an
n×(n+1) matrix U with orthonormal rows and zero row sums, and the simplex fits in the cube iff
(s/√2)·(max_i U_ji − min_i U_ji) ≤ 1 for every row j. Hence

    s(n) = √2 / g(n),   g(n) = min over U of max_j (max_i U_ji − min_i U_ji).

For n = 4 the optimum is W₀ = [ (1/√5)·1 | I₄ − a·J₄ ], a = (5+√5)/20, with every row width exactly 1.

## Proof (n = 4)

1. **Canonical form.** By symmetry U₁₁ = max|U_ji| with sorted first row and column; if g ≤ 1 then U₁₁ ∈ [1/√5, 4/5].
2. **Local lemma** (`code/local4.py`, `logs/local_*.log`): every feasible U with ‖U − W₀‖_max = r ≤ 0.08 has width
   ≥ 1 + 0.18·r. One LP per facet of the max-norm ball (40 facets), with interval weak duality at 40 digits.
3. **Branch and bound** (`code/bb4.py`, `logs/run1.log`): McCormick/RLT relaxation of UUᵀ = I, UᵀU = I − J/5 and the
   zero row sums. 126,535 LPs; 63,265 LP leaves, 6 local-ball leaves, 0 unresolved; 1022 s on one core.
4. **Independent exact re-check** (`code/verify4.py`, `logs/verify_run1.log`): replays the tree from the exact root box,
   rebuilds every LP row, and evaluates the rounded dual bound in exact rationals. PASS: every LP leaf has bound > 1
   (smallest margin 6.1·10⁻⁷), every ball leaf lies in a ball around one of the 46,080 images of W₀.
   Sanity checks (`code/verify4_sanity.py`): true duals pass 300/300 sampled leaves, zero duals 0/300, another leaf's duals 0/300.
5. **Second proof** with a different relaxation (row minima m_j and the window products of m_j ≤ U_ji ≤ m_j + 1;
   `code/bbw.py`, `code/bbw4.py`, exact checker `code/verify_w4.py`): 20,207 LPs, 10,101 LP leaves, exact re-check PASS
   (`logs/bbw4_run.log`, `logs/verify_w4.log`).

Since every LP leaf bound is strictly above 1, width 1 is reached only on the orbit of W₀, which gives uniqueness.
Numerically, 257 of 300 random starts reach this optimum and nothing better (`code/collect44.py`).

The leaf files (`run1.pkl`, 300 MB) are not included; `python3 code/bb4.py 0.08 out.pkl` regenerates them in about
17 minutes, then `code/verify4.py` checks them.

## Other dimensions (lower bounds and conjectures, not proofs)

| n | best value found | status |
|---|---|---|
| 5 | 1.5111730708713554…, root of s⁸ − 28s⁶ + 248s⁴ − 1280s² + 1936 | exact witness (`code/exact5.py`); conjectured optimal |
| 6 | 1.5869197874523549… (s² the smallest root of v⁴ − 144v³ + 5984v² − 82688v + 172544) | exact witness (`code/exact6.py`); conjectured optimal |
| 8 | 2 | exact witness with coordinates in {0, 1/2, 1}; conjectured optimal (as F. Lunnon conjectured in 2013) |
| 9 | ≥ 2.0657864346110 | certified (`code/lower_bound.py`); beats Lunnon's 2013 bound 9(2√5 − 3√2) ≈ 2.0654569 |
| 10 | ≥ 3/√2 | exact witness |
| 12 | ≥ √6 | exact witness |
| 13 | ≥ 2.50262512026 | certified |

A two-line construction behind the n = 4 optimum: if H is a regular Hadamard matrix of order N = 4u² (row sums 2u), the
points (1 − r_i)/2 for the rows r_i, together with p·(1,…,1), p = (2u − 1 + √(4u²+1))/(4u), form a regular N-simplex of
edge √(N/2) in [0,1]^N. Hence s(4u²) ≥ s(4u² − 1). For u = 1 this is the optimal simplex above.

## Running

Python 3 with numpy, scipy, mpmath, sympy (HiGHS through scipy). Some search scripts read numerical optima from
absolute paths of the original machine; copies of all of them are in `logs/*.npy`.

```
cd code
python3 local4.py 0.08            # local lemma at radius 0.08 (logs/local_0.08.log)
python3 bb4.py 0.08 out.pkl       # branch and bound, about 17 min
python3 verify4.py out.pkl         # exact re-check
```

The exact arguments of every run are in `REPORT.md` §3 and the logs.

## Notes and references

- `REPORT.md` is the full research log (method, every run, attempts for n = 5, literature check).
- Literature checked on 2026-12-23: Maehara–Ruzsa–Tokushige, Period. Math. Hungar. 58 (2009) 121–126; Tamura,
  arXiv:1101.2707; the math-fun thread of F. Lunnon (2013-09-30). Y. Shmalo's
  [regular-simplex-cube-excess](https://github.com/yspennstate/regular-simplex-cube-excess) (Dec 2026) studies regular
  simplices from Hadamard matrices in the cube (interpolation projector norms), a different question.
  Web and GitHub issue/PR searches found no exact value of s(4).

License: MIT (see `LICENSE`). 
