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

Section numbers below refer to the English manuscript *From a Single Quadratic Form to Pencils and Nets of Quadratic Forms*.

| Paper section | Statement | Module |
|---|---|---|
| 3 | arithmetic genus $g_k = 1 + 2^{k-1}(k-2)$ and degree $2^k$, read off the Hilbert function of the complete intersection | `modules/genus_ci.py` |
| 2 | pivot certificates: Sturm cross-validation on 400 random matrices, replay of every certificate, eigenvalue side check on 299 matrices | `modules/cross_validate.py` with `modules/quadric_classify/` |
| 6 | the crossing-jump formula on thirteen rational examples (root multiplicity $k+j$, jump $(\Delta p,-\Delta p,0)$), with two further candidates recorded as out-of-scope | `modules/local_jump.py` |
| 6 | the sector-jump configuration of revised Theorem 6.2(ii), the singular-$M_2$ configuration of Proposition 6.8, and the $k=2$, $j=1$ Table 5 row (both the reviewer's exact matrix and its coordinate relabelling) | `modules/revision_checks.py` |
| 6 | Table 5: all 16 $(k,j,\operatorname{in}(\widehat C))$ tuples of its ten rows realized by certified witness matrices on certified root-free intervals; symbolic proof that $\det M_2 = 0$ identically for $k=3$, $j\ge 2$ and pair exhaustiveness over $k\le 3$, $0\le j\le k$ | `modules/revision_checks.py` |
| 6 | tangent cones at corank-three singularities: the local leading form and the crossing jumps along six directions | `modules/singularity_corank3.py` |
| 4 | the $(2,2)$ pencil example: degree-12 ambient discriminant with 10 real roots, $D_{1,0} = 4(s-t)^2(s^2-6st+t^2)$, the unique singularity $((1:1),(1:2))$ and its Hessian determinant 16 | `modules/search_seg_example.py`, `modules/seg_re2.py` |
| 5 | the eight transversal paths of the four nets with seeds 20261205–20261208: Table `tab:nets` inertia sequences, the quartic polynomials and isolating intervals of Section 5, and the 15 rational sample points of Table `tab:net0` | `modules/net_inertia.py` |
| 7 | the hyperbolic net $W = \mathrm{span}\{I, D, R\}$: smooth irreducible quartic discriminant, smoothness certified on each of the three affine charts $z=1$, $y=1$, $x=1$, four simple real points on every line through $[I]$, the chord reading, the Cayley octad without real points | `modules/hyperbolic_net.py` |
| 8 | the inertia filtration, the $E^2$ page, the vanishing of all differentials, and the two independent checks (the first used only in the empty-base-locus case) | `modules/spectral_sequence.py` |
| 5 | the real type of the discriminant curve for five rational nets | `modules/real_type.py` |
| Appendix D | 22 unit tests of the local leading form, sector inertia and local type criterion of Listing D.5 | `test_singularity_local.py` for `modules/singularity_local.py` |

The driver also writes the JSON outputs of every module into `results/` (`genus_ci.json`, `cross_validate.json`, `local_jump.json`, `corank3.json`, `spectral_sequence.json`, `real_type.json`, `net_inertia.json`, `revision_checks.json`).

## Layers of evidence

* `modules/quadric_classify/` implements the congruent elimination that
  produces the inertia triple and the pivot certificate, and the read-only
  replay verifier. The verifier receives the certificate and the original
  coefficients only; it never sees the classification rules.
* The modules above are the computation layer. They assert their own claims
  while running, so a failure stops the run with a non-zero exit code. Where
  sample points are taken near a root (in `revision_checks.py`), exact interval
  root counts certify that no other root lies between the sample points and $0$.
* `Quadric.lean` in the repository root is the machine-checked layer and
  covers the tabular statements only; the scope of that development is stated
  in `SCOPE.md`.
* The proofs of the continuum-level theorems are in the paper. Nothing in
  this directory is, or claims to be, a machine proof of them.

## Source of the modules

Most modules were written during the research; output paths and package
imports were made relative to `modules/` so that the scripts run from a fresh
clone with no absolute paths. `net_inertia.py` and `singularity_local.py` are
deposited here so that the eight-path tables and Listing D.5 are reproduced by
the repository driver; in `net_inertia.py` the acceptance condition was also
tightened from at least one path to exactly two paths per net. Several research
modules retain the author's original Chinese docstrings; `revision_checks.py`,
the driver `run_verification.py` and this file are in English. Listings D.6–D.9 in
Appendix D of the paper are excerpts of the corresponding modules; the complete
modules live here and are run by `run_verification.py`.
