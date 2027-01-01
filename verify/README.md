# Verification scripts

Every numerical statement of the paper that is quoted in a table or in a
proposition is recomputed here from scratch, in exact rational arithmetic
(sympy; no floating-point thresholds), and compared with the value quoted in
the paper. The scripts read nothing but their own sources: they contain no
absolute path, so they run from a fresh clone of this repository.

## Run

    python verify/run_verification.py

The script exits with code 0 if and only if every check passes. The captured
output of the deposited run is `verify/run_verification.out`; the JSON
results written by the individual modules are in `verify/results/`.

Requirements: Python 3.14 with sympy 1.14 and numpy 2.5 (sympy 1.14 and
numpy 2.5.3 were used for the deposited run). The cross-validation step of
the pivot certificates additionally uses scipy for the eigenvalue-based side
check.

## What is checked, and where it appears in the paper

| Paper section | Statement | Module |
|---|---|---|
| 3 | arithmetic genus $g_k = 1 + 2^{k-1}(k-2)$ and degree $2^k$, read off the Hilbert function of the complete intersection | `modules/genus_ci.py` |
| 2 | pivot certificates: Sturm cross-validation on 400 random matrices, replay of every certificate, eigenvalue side check on 299 matrices | `modules/cross_validate.py` with `modules/quadric_classify/` |
| 4 | the crossing-jump formula on thirteen rational examples of order four (root multiplicity $k+j$, jump $(\Delta p,-\Delta p,0)$), and the two configurations not covered by the table | `modules/local_jump.py` |
| 4 | the two configurations that pin down the revised statements: the sector jump governed by $D\|_{K_2}$ rather than by $\widehat{C}$, and the singular $M_2$ case with $\det(A^{*}+tB)=-t^{3}$, multiplicity $3$ and jump magnitude $1$ | `run_verification.py` |
| 4 | tangent cones at corank-three singularities: the local leading form and the crossing jumps along six directions | `modules/singularity_corank3.py` |
| 4 | the $(2,2)$ pencil example: degree-12 ambient discriminant with 10 real roots, $D_{1,0} = 4(s-t)^2(s^2-6st+t^2)$, the unique singularity $((1:1),(1:2))$ and its Hessian determinant 16 | `modules/search_seg_example.py`, `modules/seg_re2.py` |
| 7 | the hyperbolic net $W = \mathrm{span}\{I, D, R\}$: smooth irreducible quartic discriminant, smoothness certified on each of the three affine charts $z=1$, $y=1$, $x=1$, four simple real points on every line through $[I]$, the chord reading, the Cayley octad without real points | `modules/hyperbolic_net.py` |
| 8 | the inertia filtration, the $E^2$ page, the vanishing of all differentials, and the two independent checks | `modules/spectral_sequence.py` |
| 5 | the real type of the discriminant curve for five rational nets | `modules/real_type.py` |

## Layers of evidence

* `modules/quadric_classify/` implements the congruent elimination that
  produces the inertia triple and the pivot certificate, and the read-only
  replay verifier. The verifier receives the certificate and the original
  coefficients only; it never sees the classification rules.
* The modules above are the computation layer. They assert their own claims
  while running, so a failure stops the run with a non-zero exit code.
* `Quadric.lean` in the repository root is the machine-checked layer and
  covers the tabular statements only; the scope of that development is stated
  in `SCOPE.md`.
* The proofs of the continuum-level theorems are in the paper. Nothing in
  this directory is, or claims to be, a machine proof of them.

## Source of the modules

The modules were written during the research and are deposited unchanged apart
from the output paths, which were rewritten relative to this directory so
that the scripts run from a fresh clone. Their internal comments and
docstrings are in the author's original Chinese; the driver
`run_verification.py` and this file are in English.
