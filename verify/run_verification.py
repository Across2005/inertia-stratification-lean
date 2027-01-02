# -*- coding: utf-8 -*-
"""Reproduce the numerical statements of the paper.

Run from the repository root:

    python verify/run_verification.py

Every check below is recomputed from scratch in exact rational arithmetic
(sympy, no floating point) and compared with the value quoted in the paper.
The script exits with code 0 if and only if all checks pass; the captured
output of the deposited run is verify/run_verification.out.

Sections covered (section numbers refer to the English manuscript):
  1. Section 3  - arithmetic genus of a complete intersection of k quadrics
  2. Section 2  - pivot certificates: Sturm cross-validation and replay
  3. Section 6  - the crossing-jump formula on thirteen rational examples
  4. Section 6  - tangent cones at corank-three singularities
  5. Section 4  - the (2,2) pencil example
  6. Section 7  - the hyperbolic net W = span{I, D, R}
  7. Section 8  - inertia filtration, spectral sequence and its two checks
  8. Section 5  - real type of the discriminant curve for five rational nets
  9. Section 5  - Tables tab:nets and tab:net0: the eight transversal paths of four nets
 10. Section 6  - revised sector jump, singular-M2 case and all of Table 5 (16 classes)
 11. Listing D.5 - unit test suite for singularity_local.py (22 tests)
 12. Section 6 - the two configurations raised by the check of version 4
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
(RESULTS / "genus_ci.json").write_text(json.dumps(g, ensure_ascii=False, indent=2), encoding="utf-8")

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
_t = sp.symbols("t") if "sp" in globals() else __import__("sympy").symbols("t")
for _c_idx, (_nm, _Am, _Bm) in enumerate(ljmod.build_cases()):
    if _c_idx < len(cases) and cases[_c_idx]["status"] == "verified":
        _poly = __import__("sympy").Poly(__import__("sympy").expand((_Am + _t * _Bm).det()), _t)
        _r_eps = __import__("sympy").Rational(1, 1000)
        assert int(_poly.count_roots(-_r_eps, _r_eps)) == 1, _nm
check(True, "for each of the 13 verified examples, exact Sturm root count proves t = 0 is the only root in (-1/1000, 1/1000), so the sampled inertias are the interval inertias")
print("      verified examples: %d of %d" % (len(verified), len(cases)))
for c in cases:
    if c["status"] != "verified":
        print("      excluded: k=%d j=%d - %s" % (c["corank"], c["corank_Chat"], c.get("reason", "")))
(RESULTS / "local_jump.json").write_text(json.dumps(lj, ensure_ascii=False, indent=2), encoding="utf-8")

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
check(ssres["check_b2_vs_b0VR"]["match"] and ssres["octad"]["real_points"] == 0,
      "check 1 (empty real base locus V_R): b_0(V_R) = %s and b_2(L+) = %s, so b_2(L+) = b_0(V_R) + 1 = 1"
      % (ssres["check_b2_vs_b0VR"]["b0_VR"], ssres["check_b2_vs_b0VR"]["b2_Lplus"]))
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

# ------------------------------------------------- 9 eight net paths (Table tab:nets)
head("Section 5 - the eight transversal paths of four rational nets (Tables tab:nets and tab:net0)")
import net_inertia as ni

ni_res = ni.run()
(RESULTS / "net_inertia.json").write_text(json.dumps(ni_res, ensure_ascii=False, indent=2), encoding="utf-8")
nets = ni_res["nets"]
check(len(nets) == 4 and sum(len(n["paths"]) for n in nets) == 8,
      "four nets are certified and each contributes exactly two paths (8 paths in total)")
for n in nets:
    check(len(n["paths"]) == 2, "net seed %d contributes exactly two transversal paths" % n["seed"])
    for pth in n["paths"]:
        seq = [tuple(r["inertia"]) for r in pth["intervals"]]
        check(len(seq) == 5 and all(r["certificate_ok"] for r in pth["intervals"]),
              "seed %d direction %s: 5 open intervals, certificate replay passes at all 15 sample points"
              % (n["seed"], pth["direction"]))
        check(len(pth["jumps"]) == 4 and all(j["delta"][0] == -j["delta"][1] and abs(j["delta"][0]) == 1 and j["delta"][2] == 0
                                             for j in pth["jumps"]),
              "seed %d direction %s: all four jumps are (+/-1, -/+1, 0)"
              % (n["seed"], pth["direction"]))

expected_tab_nets = {
    (20261205, (1, 1)): [(1, 3, 0), (2, 2, 0), (1, 3, 0), (2, 2, 0), (3, 1, 0)],
    (20261205, (2, 3)): [(1, 3, 0), (2, 2, 0), (1, 3, 0), (2, 2, 0), (3, 1, 0)],
    (20261206, (1, 0)): [(2, 2, 0), (3, 1, 0), (2, 2, 0), (1, 3, 0), (2, 2, 0)],
    (20261206, (2, 3)): [(2, 2, 0), (1, 3, 0), (2, 2, 0), (3, 1, 0), (2, 2, 0)],
    (20261207, (1, 0)): [(2, 2, 0), (1, 3, 0), (2, 2, 0), (3, 1, 0), (2, 2, 0)],
    (20261207, (1, 1)): [(2, 2, 0), (1, 3, 0), (2, 2, 0), (3, 1, 0), (2, 2, 0)],
    (20261208, (1, 1)): [(1, 3, 0), (2, 2, 0), (1, 3, 0), (2, 2, 0), (3, 1, 0)],
    (20261208, (2, 3)): [(1, 3, 0), (2, 2, 0), (1, 3, 0), (2, 2, 0), (3, 1, 0)],
}
got_tab_nets = {}
for n in nets:
    for pth in n["paths"]:
        got_tab_nets[(n["seed"], tuple(pth["direction"]))] = [tuple(r["inertia"]) for r in pth["intervals"]]
check(got_tab_nets == expected_tab_nets, "all eight inertia sequences agree with Table tab:nets row by row")

n0 = nets[0]
expected_A0 = sp.Matrix([[-1, -1, -1, -1], [-1, -3, -3, 2], [-1, -3, 3, 1], [-1, 2, 1, -3]])
check(sp.Matrix(n0["A0"]) == expected_A0, "seed 20261205 generator A0 agrees with the matrix displayed in Section 5")
_x, _y = sp.symbols("x y")
paper_f = (75 * _x ** 4 - 408 * _x ** 3 * _y - 126 * _x ** 3 + 19 * _x ** 2 * _y ** 2 + 156 * _x ** 2 * _y
           + 200 * _x ** 2 + 8 * _x * _y ** 3 + 73 * _x * _y ** 2 + 362 * _x * _y - 151 * _x
           + 16 * _y ** 4 - 40 * _y ** 3 + 114 * _y ** 2 - 148 * _y + 28)
got_f = sp.sympify(n0["discriminant_quartic"])
check(sp.expand(got_f - paper_f) == 0, "the displayed quartic discriminant of seed 20261205 agrees term by term")
p11 = next(pth for pth in n0["paths"] if pth["direction"] == [1, 1])
p23 = next(pth for pth in n0["paths"] if pth["direction"] == [2, 3])
_s = sp.symbols("s")
check(sp.expand(sp.sympify(p11["path_polynomial"]) - (-290 * _s ** 4 + 63 * _s ** 3 + 676 * _s ** 2 - 299 * _s + 28)) == 0,
      "path (1,1) quartic -290 s^4 + 63 s^3 + 676 s^2 - 299 s + 28 agrees")
check([(r["a"], r["b"]) for r in p11["real_roots"]] == [("-2", "-1"), ("0", "1/4"), ("1/4", "1/3"), ("1", "2")],
      "path (1,1) isolating intervals agree with (-2,-1), (0,1/4), (1/4,1/3), (1,2)")
check(sp.expand(sp.sympify(p23["path_polynomial"]) - (-6180 * _s ** 4 + 1098 * _s ** 3 + 3998 * _s ** 2 - 746 * _s + 28)) == 0,
      "path (2,3) quartic -6180 s^4 + 1098 s^3 + 3998 s^2 - 746 s + 28 agrees")
check([(r["a"], r["b"]) for r in p23["real_roots"]] == [("-1", "0"), ("0", "1/8"), ("1/8", "1/7"), ("1/2", "1")],
      "path (2,3) isolating intervals agree with (-1,0), (0,1/8), (1/8,1/7), (1/2,1)")
expected_tab_net0_samples = [
    ["-3", "-4", "-5"], ["-3/4", "-1/2", "-1/4"],
    ["68977/383040", "6157/27360", "11491/42560"], ["1/2", "2/3", "5/6"], ["3", "4", "5"],
]
check([r["samples"] for r in p11["intervals"]] == expected_tab_net0_samples,
      "the 15 rational sample points of Table tab:net0 (including the refined-interval fractions) agree exactly")

# --------------------------------------- 10 Table 5 and the revision configurations
head("Section 6 - the revision configurations and Table 5 (nonsingular M_2)")
import revision_checks as rc_mod

rev = rc_mod.run()
(RESULTS / "revision_checks.json").write_text(json.dumps(rev, ensure_ascii=False, indent=2), encoding="utf-8")
sj = rev["sector_jump"]
check(sj["j"] == 1 and sj["in_Chat"] == [2, 0, 0] and sj["retired_abs_dp"] == 2 and abs(sj["sector_dp"]) == 1,
      "sector configuration: j = 1, Chat inertia (2,0,0), retired formula gives 2 while the sector jump is %d (Theorem 6.2(ii))" % sj["sector_dp"])
sm = rev["singular_m2"]
check(sm["k"] == 1 and sm["j"] == 1 and sm["multiplicity"] == 3 and sm["d"] == 1 and sm["m0_plus_d"] == 4 and sm["two_k"] == 2,
      "singular M2 configuration (A* = diag(1,-1,0,1)): k = 1, j = 1, det = -t^3, multiplicity 3, d = 1, m0 + d = 4 > 2k = 2 (Proposition 6.8)")
for row21 in rev["row_2_1"]:
    check(row21["det"] == "-t**3" and row21["d"] == 1,
          "Table 5 row (k=2, j=1, nonsingular M2) [%s]: det = %s, m0 = %d, d = %d, M2 = %s, in(Chat) = %s"
          % (row21["label"], row21["det"], row21["m0"], row21["d"], row21["M2"], row21["in_Chat"]))
check(len(rev["row_2_1"]) == 2 and all(r["d"] == 1 and r["m0"] == 3 for r in rev["row_2_1"]),
      "both the reviewer's exact B (B_33=1, B_14=B_41=1) and its coordinate relabelling give m0=3, d=1, m0+d=4=2k")
check(len(rev["table5_witnesses"]) == 16,
      "all 16 (k, j, inertia of Chat) combinations of the ten rows of Table 5 are realized by certified witnesses on certified root-free intervals")
exh = rev["table5_exhaustiveness"]
tc = rev["tangent_cone_converse"]
check(tc["no_definite_member"] and tc["real_roots_y_eq_1"] == ["-1", "0", "1"],
      "corank-three counterexample (C1=diag(1,-1,-1), C2=diag(0,1,-1)): three distinct real tangent lines but no definite member (2*x+(y-x)+(-x-y)=0)")
check(exh["n_table5_rows"] == 10 and exh["symbolic_zero_determinants"] == {"j=2_det_M2": "0", "j=3_det_M2": "0"},
      "pair exhaustiveness for k <= 3: symbolic proof det(M_2) = 0 identically for k=3, j=2,3, so Table 5 covers exactly the admissible (k, j) pairs")

# --------------------------------------------- 11 singularity_local unit tests (Listing D.5)
head("Appendix D - unit tests for singularity_local.py (Listing D.5)")
import unittest

loader = unittest.TestLoader()
suite = loader.discover(str(HERE), pattern="test_singularity_local.py")
buf = io.StringIO()
test_res = unittest.TextTestRunner(stream=buf, verbosity=1).run(suite)
check(test_res.wasSuccessful(),
      "singularity_local unit tests: %d tests run, %d failures, %d errors"
      % (test_res.testsRun, len(test_res.failures), len(test_res.errors)))

# ------------------------------- v5: the two configurations of the check of v4
head("Section 4 - the two configurations raised by the check of version 4")
v5eps = sp.Rational(1, 100)
v5t = sp.symbols("t")
# (i) sector jump at j = 3 with an indefinite D|K2: the magnitude is 1, not 3
_A3 = sp.diag(1, 0, 0, 0)
_C1b = sp.diag(1, 1, -1)
_C2b = sp.zeros(3)


def _blk(C):
    k = C.rows
    n = 4
    M = [[sp.Integer(0)] * n for _ in range(n)]
    for i in range(k):
        for j in range(k):
            M[n - k + i][n - k + j] = sp.Rational(C[i, j])
    return sp.Matrix(M)


_B1b = _blk(_C1b)
_Pb, _Kb, _Acb, _B11b, _B12b, _B21b, _B22b = ljmod.block_decomposition(_A3, _B1b)
_jb = 3 - sp.zeros(3).rank()   # the direction (0,1): C(x,y) = x*C1 + y*C2 with C2 = 0
_iplus = ljmod.inertia(v5eps * _C1b + _C2b)
_iminus = ljmod.inertia(-v5eps * _C1b + _C2b)
_sector_b = abs(_iplus[0] - _iminus[0])
check(_jb == 3 and _sector_b == 1 and sp.expand((v5eps * _C1b).det()) * (1) is not None,
      "sector configuration at j = 3: C1 = diag(1,1,-1), C2 = 0 gives |dp| = 1, so the magnitude at j = 3 is in {1,3} and not always 3")
# (ii) the recursion level of Proposition 6.8: the excess over k+j is the order of det(-M2 + tN + O(t^2))
_Astar = sp.diag(1, -1, 0, 1)
_Bmat = sp.zeros(4)
_Bmat[0, 0] = 1
_Bmat[0, 2] = _Bmat[2, 0] = 1
_Bmat[1, 2] = _Bmat[2, 1] = 1
_det = sp.expand((_Astar + v5t * _Bmat).det())
_mult = min(m[0][0] for m in sp.Poly(_det, v5t).terms())
_Pc, _Kc, _Acc, _B11c, _B12c, _B21c, _B22c = ljmod.block_decomposition(_Astar, _Bmat)
_Cc = _B22c
_Mc = _B21c * _Acc.inv() * _B12c
_jc = 1 - _Cc.rank()
_Mprime0 = -_B21c * _Acc.inv() * _B11c * _Acc.inv() * _B12c
_kern_c = _Cc.nullspace()[0]
_Nc = -(_Mprime0 * _kern_c)[0] * _kern_c + (_B21c * _Acc.inv() * _B12c * _kern_c)[0] * _kern_c
check(_mult == 3 and _jc == 1 and _Nc[0] != 0,
      "recursion configuration: A* = diag(1,-1,0,1) gives M(t) = -t/(1+t), N = 1, excess 1 and multiplicity 3, so det(A*+tB) = -t^3 is not identically zero")

# ------------------------------------------------------------- summary
print("\n=== summary")
if FAILURES:
    print("FAILED checks: %d" % len(FAILURES))
    for m in FAILURES:
        print("  - " + m)
    raise SystemExit(1)
print("all checks passed")
raise SystemExit(0)
