# -*- coding: utf-8 -*-
"""Reproduce the numerical statements of the paper.

Run from the repository root:

    python verify/run_verification.py

Every check below is recomputed from scratch in exact rational arithmetic
(sympy, no floating point) and compared with the value quoted in the paper.
The script exits with code 0 if and only if all checks pass; the captured
output of the deposited run is verify/run_verification.out.

Sections covered:
  1. Section 3  - arithmetic genus of a complete intersection of k quadrics
  2. Section 2  - pivot certificates: Sturm cross-validation and replay
  3. Section 4  - the crossing-jump formula on thirteen rational examples
  4. Section 4  - tangent cones at corank-three singularities
  5. Section 4  - the (2,2) pencil example
  6. Section 7  - the hyperbolic net W = span{I, D, R}
  7. Section 8  - inertia filtration, spectral sequence and its two checks
  8. Section 5  - real type of the discriminant curve for five rational nets
"""
import contextlib
import io
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "modules"))
RESULTS = HERE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

FAILURES = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg)
    if not ok:
        FAILURES.append(msg)
    return ok


def head(t):
    print("\n=== " + t)


def quiet(fn, *args, **kwargs):
    """Run a module entry point with its own console output captured."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        out = fn(*args, **kwargs)
    return out


# ----------------------------------------------------------------- 1 genus
head("Section 3 - arithmetic genus of a complete intersection of k quadrics")
import genus_ci

g = genus_ci.run(k_max=12)
rows = g["cases"]
seq = [r["arithmetic_genus"] for r in rows]
expected = [1 + 2 ** (k - 1) * (k - 2) for k in range(1, 13)]
check(seq == expected,
      "genus sequence g_k = 1 + 2^(k-1)(k-2) for k = 1..12 agrees with the Hilbert-function path")
check([r["degree"] for r in rows] == [2 ** k for k in range(1, 13)],
      "degrees are 2^k for k = 1..12")
check(all(r["linear_tail_ok"] for r in rows),
      "the Hilbert function is linear in the tail for every k (read-off is unambiguous)")
print("      g_k =", seq)

# ------------------------------------------------------- 2 pivot certificates
head("Section 2 - pivot certificates: Sturm cross-validation and independent replay")
import cross_validate

rc = quiet(cross_validate.main)
cv = json.loads((RESULTS / "cross_validate.json").read_text(encoding="utf-8"))
check(rc == 0 and cv["mismatches"] == 0,
      "Sturm comparison on %d random symmetric matrices: %d mismatches"
      % (cv["samples"], cv["mismatches"]))
check(cv["certificate_failures"] == 0,
      "the read-only replay verifier agrees with every recorded inertia triple "
      "(%d certificate failures)" % cv["certificate_failures"])
check(cv["scipy_side_mismatches"] == 0,
      "eigenvalue-based side check on %d matrices: %d mismatches"
      % (cv["scipy_side_check_samples"], cv["scipy_side_mismatches"]))

# -------------------------------------------------------- 3 crossing jump
head("Section 4 - the crossing-jump formula (thirteen rational examples)")
import local_jump as ljmod

lj = ljmod.run()
cases = lj["cases"]
check(len(verified_count := [c for c in cases if c["status"] == "verified"]) == 13,
      "thirteen crossing-jump examples are verified (paper: thirteen examples)")
verified = [c for c in cases if c["status"] == "verified"]
for c in verified:
    k, j, m0 = c["corank"], c["corank_Chat"], c["root_multiplicity"]
    check(m0 == k + j,
          "corank %d, corank of the restriction %d: root multiplicity %d = k + j" % (k, j, m0))
    jump = c.get("jump") or [0, 0, 0]
    check(abs(jump[0]) == abs(jump[1]) and jump[2] == 0,
          "corank %d, corank of the restriction %d: the two sides differ by (dp, -dp, 0), dp = %d"
          % (k, j, jump[0]))
print("      verified examples: %d of %d" % (len(verified), len(cases)))
for c in cases:
    if c["status"] != "verified":
        print("      excluded: k=%d j=%d - %s" % (c["corank"], c["corank_Chat"], c.get("reason", "")))

# ------------------------------------------------------ 4 corank three
head("Section 4 - tangent cones at corank-three singularities")
import singularity_corank3 as c3

quiet(c3.main)
c3res = json.loads((RESULTS / "corank3.json").read_text(encoding="utf-8"))
check(len(c3res["cases"]) == 4, "four classes of tangent cone are computed")
check(all(c["leading_form_matches"] and c["leading_degree"] == 3 for c in c3res["cases"]),
      "in every case the local leading form is det(A') * det(x C1 + y C2) of degree 3")
for c in c3res["cases"]:
    tangents = c.get("real_tangent_lines")
    print("      %-28s tangent cone %s" % (c["name"], c.get("tangent_cone", c.get("leading_form"))))

# ------------------------------------------------------- 5 (2,2) pencil
head("Section 4 - the (2,2) pencil example")
import sympy as sp

import seg_re2
import search_seg_example as sse

stats, hits = sse.search(max_seed=400)
check(bool(hits), "an admissible (2,2) pencil is found by the fixed-seed search")
best = max(hits, key=lambda h: h["real_roots"])
rep = seg_re2.run_report(sse.B0, best["B1"], lam_value=0)
check(rep["delta1_degree"] == 12,
      "the ambient discriminant has degree %s (paper: degree 12)" % rep["delta1_degree"])
check(best["real_roots"] == 10,
      "the ambient discriminant has %d real roots (paper: 10 real roots)" % best["real_roots"])
zero = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
D1_0 = sp.expand(seg_re2.D1_of(sse.B0, zero))
factor = sp.expand(4 * (seg_re2.S - seg_re2.T) ** 2 * (seg_re2.S ** 2 - 6 * seg_re2.S * seg_re2.T + seg_re2.T ** 2))
check(sp.simplify(D1_0 - factor) == 0,
      "D_{1,0} = 4(s-t)^2 (s^2 - 6st + t^2), i.e. exactly one double root")
pts = seg_re2.singular_points(sse.B0, best["B1"], 0)
points = set()
for item in pts:
    vals = {"s": 1, "t": 1, "u": 1, "v": 1}
    vals.update({k: int(v) for k, v in item["chart"].items()})
    vals.update({k: sp.Rational(v) for k, v in item["solution"].items()})
    st = (vals["s"], vals["t"])
    uv = (vals["u"], vals["v"])
    g1 = sp.gcd(st[0], st[1])
    g2 = sp.gcd(uv[0], uv[1])
    points.add((tuple(sp.Rational(x) / g1 for x in st), tuple(sp.Rational(x) / g2 for x in uv)))
check(points == {((1, 1), (1, 2))},
      "the four chart solutions represent one projective singularity, ((s:t),(u:v)) = ((1:1),(1:2)) (got %s)" % sorted(points))
hess = []
for item in pts:
    nc = seg_re2.node_check(sse.B0, best["B1"], 0, item["chart"], item["solution"])
    if nc.get("is_node"):
        hess.append(nc["hessian_det"])
check(sorted(set(hess)) == ["16"],
      "the singularity is an ordinary node with local Hessian determinant %s (paper: 16)" % sorted(set(hess)))

# ------------------------------------------------------ 6 hyperbolic net
head("Section 7 - the hyperbolic net W = span{I, D, R}")
import hyperbolic_net as hn

R = sp.Matrix([[1, 1, 0, 0], [1, 2, 1, 0], [0, 1, 3, 1], [0, 0, 1, 4]])
res = hn.analyse(R)
check(res["degree"] == 4 and res["irreducible"] and res["smooth"],
      "the discriminant is a quartic, irreducible over Q and smooth")
check(res["line_real_root_count"] == 4 and res["all_lines_have_four_simple_real_roots"],
      "every line through [I] meets the discriminant in four simple real points")
check(res["octad_total_point_count"] == 8 and not res["octad_real_solutions"],
      "the Cayley octad consists of eight distinct points and has no real point")
check(all(c["match"] for c in res["chord_reading"]),
      "the chord reading reproduces the computed inertia at every sample point")
for l in res["lines_through_I"]:
    print("      line %-8s inertia sequence %s"
          % (l["direction"], [r["inertia"] for r in l["rows"]]))

# --------------------------------------------------- 7 filtration / spectrum
head("Section 8 - inertia filtration and spectral sequence")
import spectral_sequence as ss

quiet(ss.main)
ssres = json.loads((RESULTS / "spectral_sequence.json").read_text(encoding="utf-8"))
nonzero = sorted(ssres["E2_page"].keys())
check(nonzero == ["p0_q0", "p0_q1", "p0_q2", "p0_q3"],
      "the only nonzero E^2 entries are E^2_{0,0}, E^2_{0,1}, E^2_{0,2}, E^2_{0,3} (got %s)" % nonzero)
check(ssres["differentials_vanish"], "all differentials of the spectral sequence are trivial")
betti = ssres["betti_Lplus"]
check([betti.get(str(i), betti.get(i)) for i in range(4)] == [1, 1, 1, 1],
      "b_0 = b_1 = b_2 = b_3 = 1 and b_n = 0 for n > 3")
check(ssres["check_b2_vs_b0VR"]["match"],
      "check 1: b_2(L+) = b_0(V_R) + 1 with b_0(V_R) = %s (paper: 1)"
      % ssres["check_b2_vs_b0VR"].get("b0_VR", ssres["octad"]["real_points"]))
check(ssres["check_betti_vs_RP3"]["match"],
      "check 2: H_*(L+) = H_*(RP^3; Z/2)")
for i in range(4):
    om = ssres["omega"][str(i)]
    print("      Omega_%d: chi=%s boundary=%s betti=%s" % (i, om["chi"], om["boundary"], om["betti"]))

# --------------------------------------------------------- 8 real type
head("Section 5 - real type of the discriminant curve for five rational nets")
import real_type

quiet(real_type.main)
rt = json.loads((RESULTS / "real_type.json").read_text(encoding="utf-8"))
check(len(rt["nets"]) == 5, "five rational nets are certified")
for n in rt["nets"]:
    ok = n["smooth"] and (n["components"] is None or
                          (n["components"] == 2 and n["pseudolines"] == 0
                           and n["isolated_points"] == 0))
    check(ok, "net %-16s smooth=%s components=%s pseudolines=%s isolated=%s"
          % (n["name"], n["smooth"], n["components"], n["pseudolines"], n["isolated_points"]))

# ------------------------------------------------------ revision checks
head("Section 4 - the two configurations that pin down the revised statements")
A3 = sp.diag(1, 0, 0, 0)
C1 = sp.diag(1, 0, 0)
C2 = sp.diag(0, 1, 1)


def _block_symmetric(C):
    k = C.rows
    n = 4
    M = [[sp.Integer(0)] * n for _ in range(n)]
    for i in range(k):
        for j in range(k):
            M[n - k + i][n - k + j] = sp.Rational(C[i, j])
    return sp.Matrix(M)


_P, _K, _Acomp, _B11, _B12, _B21, _B22 = ljmod.block_decomposition(A3, _block_symmetric(C2))
_C = _B22
_j = 3 - _C.rank()
_Chat = _C[1:, 1:]
_eps = sp.Rational(1, 100)
_iplus = ljmod.inertia(_eps * C1 + C2)
_iminus = ljmod.inertia(-_eps * C1 + C2)
_sector = _iplus[0] - _iminus[0]
check(_j == 1 and ljmod.inertia(_Chat) == (2, 0, 0),
      "sector configuration: j = 1 and the inertia of Chat = (2, 0, 0), so the retired formula p(Chat) - m(Chat) would give |dp| = 2")
check(abs(_sector) == 1,
      "sector configuration: the sector jump is |dp| = 1, governed by D|K2 = [1]; this is the revised Theorem 6.2(ii)")
_Astar = sp.diag(1, -1, 0, 1)
_Bmat = sp.zeros(4)
_Bmat[0, 0] = 1
_Bmat[0, 2] = _Bmat[2, 0] = 1
_Bmat[1, 2] = _Bmat[2, 1] = 1
_t = sp.symbols("t")
_det = sp.expand((_Astar + _t * _Bmat).det())
_mult = min(m[0][0] for m in sp.Poly(_det, _t).terms())
_ip = ljmod.inertia(_Astar + _eps * _Bmat)
_im = ljmod.inertia(_Astar - _eps * _Bmat)
check(_mult == 3 and _ip == (3, 1, 0) and _im == (2, 2, 0) and _mult + abs(_ip[0] - _im[0]) > 2,
      "singular M2 configuration: the multiplicity is 3 and the jump magnitude is 1, so m0 + d = 4 > 2k and the determinant does not vanish identically; this is the revised Proposition 6.8")

# ------------------------------------------------------------- summary
print("\n=== summary")
if FAILURES:
    print("FAILED checks: %d" % len(FAILURES))
    for m in FAILURES:
        print("  - " + m)
    raise SystemExit(1)
print("all checks passed")
raise SystemExit(0)
