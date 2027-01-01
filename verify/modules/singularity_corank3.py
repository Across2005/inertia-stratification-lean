r"""亏秩三奇点处的切锥、扇区惯性与穿越跃迁：实算与证书复算。

设定。取 A* = diag(1,0,0,0)，亏秩 k = 3，K = span{e2,e3,e4}，A' = (1)。
对给定的 C1, C2 ∈ Sym_3(R)，取 B1, B2 ∈ Sym_4(R) 使 B_i|_K = C_i。

核验内容。
(A) 局部首项：det(A* + x B1 + y B2) 的最低次齐次部分等于 det(A')·det(x C1 + y C2)，
    次数为 3。
(B) 切锥 q(x,y) = det(x C1 + y C2) 在 RP^1 上的实零点个数与重数，
    由此定出判别式曲线在 [A*] 处的实切线条数。
(C) 扇区惯性：RP^1 被 q 的实零点切成的每个开区间上，核上限制
    C(x,y) = x C1 + y C2 的惯性三元组为常值。
(D) 穿越跃迁：沿过 [A*] 的直线 {A* + t B}（B = x B1 + y B2）穿越时，
    det 在 t = 0 的重数与净跃迁由 local_jump 的定理给出，并逐点核验。
"""

from __future__ import annotations

import importlib.util
import json
import sys
import types
from fractions import Fraction
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import local_jump as lj  # noqa: E402

X, Y, T = sp.symbols("x y t")
Astar = sp.diag(1, 0, 0, 0)


def block_symmetric(C, filler):
    k = C.rows
    n = len(filler)
    M = [[sp.Rational(filler[i][j]) for j in range(n)] for i in range(n)]
    for i in range(k):
        for j in range(k):
            M[n - k + i][n - k + j] = sp.Rational(C[i, j])
    for i in range(n):
        for j in range(i, n):
            M[j][i] = M[i][j]
    return sp.Matrix(M)


def leading_form(M):
    F = sp.expand(M.det())
    p = sp.Poly(F, X, Y, domain="QQ")
    degs = [m[0] + m[1] for m in p.monoms()]
    d = min(degs)
    terms = [c * X ** m[0] * Y ** m[1]
             for m, c in zip(p.monoms(), p.coeffs()) if m[0] + m[1] == d]
    return sp.expand(sum(terms)), d


def sectors(C1, C2):
    """RP^1 上 q 的实零点与各开区间上核上限制的惯性。"""
    q = sp.expand((X * C1 + Y * C2).det())
    # 在仿射图 y = 1 上求实根，并补上 x = 1（y = 0）方向
    p1 = sp.Poly(sp.expand(q.subs(Y, 1)), X, domain="QQ")
    roots = []
    for (a, b), mult in p1.intervals():
        roots.append({"a": sp.Rational(a), "b": sp.Rational(b), "mult": int(mult)})
    roots.sort(key=lambda r: r["a"])
    at_infinity = sp.Rational(q.subs({X: 1, Y: 0}))
    rows = []
    # 开区间：(-inf, r1), (r1, r2), ..., (rk, +inf)，以及含无穷远点的那一段
    bounds = [None] + roots + [None]
    for i in range(len(roots) + 1):
        lo = roots[i - 1]["b"] if i > 0 else None
        hi = roots[i]["a"] if i < len(roots) else None
        if lo is None:
            s = hi - 1
        elif hi is None:
            s = lo + 1
        else:
            s = lo + (hi - lo) / 2
        C = C1 * s + C2  # 方向 (s, 1)
        inr, ok = lj.certified_inertia(C)
        rows.append({"direction": "(%s, 1)" % s, "inertia_on_kernel": list(inr),
                     "certificate_ok": ok})
    return {"q": str(q), "q_factor": str(sp.factor(q)),
            "real_roots_in_affine_chart": [
                {"a": str(r["a"]), "b": str(r["b"]), "mult": r["mult"]} for r in roots],
            "q_at_direction_(1,0)": str(at_infinity),
            "real_tangent_count": len(roots) + (1 if at_infinity == 0 else 0),
            "sectors": rows}


def analyse(name, C1, C2, filler):
    B1 = block_symmetric(C1, filler)
    B2 = block_symmetric(C2, filler)
    lead, deg = leading_form(Astar + X * B1 + Y * B2)
    K = lj.kernel_basis(Astar)
    C1r = K.T * B1 * K
    C2r = K.T * B2 * K
    predicted_lead = sp.expand((X * C1r + Y * C2r).det())
    out = {"name": name,
           "C1": [[str(C1[i, j]) for j in range(3)] for i in range(3)],
           "C2": [[str(C2[i, j]) for j in range(3)] for i in range(3)],
           "leading_form": str(lead), "leading_degree": deg,
           "predicted_leading_form": str(predicted_lead),
           "leading_form_matches": sp.expand(lead - predicted_lead) == 0}
    assert out["leading_form_matches"], out
    assert deg == 3, out
    out.update(sectors(C1r, C2r))

    # 穿越跃迁：取若干方向 (x, y)，B = x B1 + y B2
    jumps = []
    for xv, yv in [(1, 0), (1, 1), (1, -1), (2, 1), (1, 2), (1, -2)]:
        B = sp.Rational(xv) * B1 + sp.Rational(yv) * B2
        try:
            res = lj.check_case("%s 方向 (%d,%d)" % (name, xv, yv), Astar, B)
        except AssertionError as exc:
            jumps.append({"direction": [xv, yv], "status": "degenerate",
                          "detail": str(exc)[:200]})
            continue
        jumps.append({"direction": [xv, yv], "status": res["status"],
                      "root_multiplicity": res.get("root_multiplicity"),
                      "jump": res.get("jump"),
                      "jump_magnitude": res.get("jump_magnitude"),
                      "in_Chat": res.get("in_Chat")})
    out["crossings"] = jumps
    return out


def main():
    filler = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
    cases = []

    cases.append(analyse("三条互异实切线", sp.eye(3),
                         sp.diag(-1, 2, 3), filler))
    cases.append(analyse("一条实切线与一对共轭复切线",
                         sp.diag(1, -1, -1),
                         sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]]), filler))
    cases.append(analyse("二重实切线与一条单实切线", sp.eye(3),
                         sp.diag(1, 1, 2), filler))
    cases.append(analyse("三重实切线", sp.eye(3), sp.eye(3), filler))

    res = {"object": "A* = diag(1,0,0,0)，亏秩 3，K = span{e2,e3,e4}",
           "cases": cases}
    (Path(__file__).resolve().parent.parent / "results" / "corank3.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    for c in cases:
        print("== %s" % c["name"])
        print("   q = %s   因式分解 %s" % (c["q"], c["q_factor"]))
        print("   实切线条数 %d   首项次数 %d   首项公式相符 %s" % (
            c["real_tangent_count"], c["leading_degree"], c["leading_form_matches"]))
        print("   扇区惯性 %s" % [s["inertia_on_kernel"] for s in c["sectors"]])
        for j in c["crossings"]:
            if j["status"] == "verified":
                print("   方向 %s  重数=%s  Δ=%s" % (
                    j["direction"], j["root_multiplicity"], j["jump"]))
            else:
                print("   方向 %s  %s" % (j["direction"], j["status"]))


if __name__ == "__main__":
    main()
