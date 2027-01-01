r"""双曲网的三分支定理、弦上读数与 Cayley 八点组：实算与证书复算。

设定。取 W = span{I, D, R} ⊂ Sym_4(R)，其中 I 为四阶单位阵（正定），
D = diag(1,2,3,4)，R 为四阶实对称矩阵。判别式
    Δ(x,y,z) = det(x I + y D + z R)
是三元四次齐次式，其零点集 Δ_W ⊂ RP^2 为四次曲线。

本模块核验下列各项。

(A) Δ_W 光滑且在 Q 上不可约。
(B) 过 [I] 的任一直线 {x I + z R} 与 Δ_W 恰有四个实交点，且实轴口径下
    五个开区间上的惯性依次为 (4,0,0)、(3,1,0)、(2,2,0)、(3,1,0)、(4,0,0)
    或其正负互换型；射影口径下四个弧的惯性为
    {(4,0,0),(0,4,0)}、{(3,1,0),(1,3,0)}、(2,2,0)、{(3,1,0),(1,3,0)}。
(C) 弦上读数：记 u = x/z，四个实交点为 u_i = -ρ_i（ρ_i 为 R 的特征值），
    则 p(x I + z R) = #{i : u_i < u}，m = 4 - p。
(D) Cayley 八点组：{u ∈ P^3 : u^T I u = u^T D u = u^T R u = 0} 恰有八个互异复点，
    且无实点。

全部计算在 sympy 的有理数域上完成；惯性由主元证书生成并由独立复算器重放。
"""

from __future__ import annotations

import importlib.util
import json
import sys
import types
from fractions import Fraction
from pathlib import Path

import sympy as sp

KERNEL = Path(__file__).resolve().parent / "quadric_classify"


def _load_kernel():
    pkg = types.ModuleType("quadric_classify")
    pkg.__path__ = [str(KERNEL)]
    sys.modules["quadric_classify"] = pkg
    for name in ("inertia", "certificate"):
        spec = importlib.util.spec_from_file_location(
            "quadric_classify." + name, str(KERNEL / (name + ".py")))
        mod = importlib.util.module_from_spec(spec)
        sys.modules["quadric_classify." + name] = mod
        spec.loader.exec_module(mod)
    return sys.modules["quadric_classify.inertia"], sys.modules["quadric_classify.certificate"]


_inertia_mod, _cert_mod = _load_kernel()
inertia_of = _inertia_mod.inertia_of
eliminate = _inertia_mod.eliminate
verify = _cert_mod.verify

X, Y, Z, U = sp.symbols("x y z u")
N = 4


def to_frac_matrix(M):
    return [[Fraction(int(sp.Rational(M[i, j]).p), int(sp.Rational(M[i, j]).q))
             for j in range(M.cols)] for i in range(M.rows)]


def certified_inertia(M):
    fm = to_frac_matrix(M)
    red = eliminate(fm)
    chk = verify(fm, red.blocks, red.inertia)
    return tuple(red.inertia.as_tuple()), bool(chk["ok"])


def is_smooth(f):
    """三元齐次式 f 的射影曲线是否光滑。

    射影平面由三个仿射图 z=1、y=1、x=1 覆盖；曲线在其中一个图上奇异，
    当且仅当三个偏导在该图上有公共零点，即该图上三个偏导的 Groebner 基不为 {1}。
    因此三个图上的 Groebner 基都为 {1} 时，曲线在射影平面上处处光滑。
    """
    parts = []
    for fixed, rest in ((Z, (X, Y)), (Y, (X, Z)), (X, (Y, Z))):
        subs = {fixed: 1}
        gens = [sp.diff(f, v).subs(subs) for v in (X, Y, Z)]
        G = sp.groebner(gens, rest[0], rest[1], order="lex", domain="QQ")
        parts.append([str(g.as_expr()) for g in G.polys])
    return all(part == ["1"] for part in parts), parts


def is_irreducible(f):
    return sp.Poly(f, X, Y, Z, domain="QQ").is_irreducible


def line_through_I(R, yval=sp.Integer(0)):
    """直线 {x I + y D + z R} 取 y = yval 后关于 u = x/z 的判别式。"""
    M = X * sp.eye(N) + Y * sp.diag(1, 2, 3, 4) + Z * R
    f = sp.expand(M.det())
    g = sp.expand(f.subs({Y: yval, X: U * Z}))
    return sp.Poly(g, Z, domain="QQ"), f


def real_roots_isolated(poly_z, u_sym):
    """把 det(u Z I + Z R) = Z^4 det(uI + R) 化为关于 u 的多项式并隔离实根。"""
    g = sp.Poly(poly_z.as_expr() / poly_z.as_expr().subs(Z, 1), u_sym, domain="QQ")
    return g


def analyse(R):
    I4 = sp.eye(N)
    D = sp.diag(1, 2, 3, 4)
    M = X * I4 + Y * D + Z * R
    f = sp.expand(M.det())
    out = {"discriminant": str(f),
           "degree": sp.Poly(f, X, Y, Z, domain="QQ").total_degree()}
    out["irreducible"] = bool(is_irreducible(f))
    smooth, gb = is_smooth(f)
    out["smooth"] = bool(smooth)
    out["groebner_of_partials"] = gb[:4]

    # (B)(C)：过 [I] 的直线，y = 0
    g = sp.expand(f.subs({Y: 0, X: U * Z}))
    pu = sp.Poly(sp.expand(g.subs(Z, 1)), U, domain="QQ")
    out["line_polynomial_in_u"] = str(pu.as_expr())
    out["line_polynomial_factor"] = str(sp.factor(pu.as_expr()))
    intervals = []
    for (a, b), mult in pu.intervals():
        intervals.append({"a": str(sp.Rational(a)), "b": str(sp.Rational(b)),
                          "mult": int(mult)})
    intervals.sort(key=lambda r: sp.Rational(r["a"]))
    out["line_real_roots"] = intervals
    out["line_real_root_count"] = len(intervals)

    # 实轴口径五个开区间的代表点与惯性
    # 相邻隔离区间可能首尾相接（b_i = a_{i+1}），此时该开区间宽度为零，
    # 改用更细的隔离区间（eps = 10^-6）重新定出该开区间，再取三个四分点。
    refined = None

    def _bounds(i):
        nonlocal refined
        lo = sp.Rational(intervals[i - 1]["b"]) if i > 0 else None
        hi = sp.Rational(intervals[i]["a"]) if i < len(intervals) else None
        if lo is not None and hi is not None and hi <= lo:
            if refined is None:
                refined = []
                for (a, b), m in pu.intervals(eps=sp.Rational(1, 10 ** 6)):
                    refined.append({"a": sp.Rational(a), "b": sp.Rational(b),
                                    "mult": int(m)})
                refined.sort(key=lambda r: r["a"])
                assert len(refined) == len(intervals), "细化后的根数不应改变"
            lo = refined[i - 1]["b"]
            hi = refined[i]["a"]
        return lo, hi

    rows = []
    for i in range(len(intervals) + 1):
        lo, hi = _bounds(i)
        if lo is None:
            samples = [hi - 1, hi - 2, hi - 3]
        elif hi is None:
            samples = [lo + 1, lo + 2, lo + 3]
        else:
            w = hi - lo
            assert w > 0, "代表点所在开区间宽度必须为正：(%s, %s)" % (lo, hi)
            samples = [lo + w / 4, lo + w / 2, lo + 3 * w / 4]
        assert len(set(samples)) == 3, "同一区间的三个代表点必须互异：%s" % samples
        inertias, oks = [], []
        for s in samples:
            assert pu.as_expr().subs(U, s) != 0, "代表点落在判别式上：%s" % s
            Mat = sp.Rational(s) * I4 + R
            inr, ok = certified_inertia(Mat)
            inertias.append(list(inr))
            oks.append(ok)
        assert len({tuple(v) for v in inertias}) == 1, (i, inertias)
        assert all(oks)
        roots = pu.real_roots()
        counts = [sum(1 for r in roots if r < s) for s in samples]
        assert len(set(counts)) == 1, (i, counts)
        rows.append({"interval_index": i,
                     "samples": [str(s) for s in samples],
                     "inertia": inertias[0],
                     "count_below": counts[0],
                     "certificates_ok": all(oks)})
    out["line_intervals"] = rows

    # (C) 弦上读数
    chord = []
    for row in rows:
        uval = sp.Rational(row["samples"][0])
        roots = pu.real_roots()
        cnt = sum(1 for r in roots if r < uval)
        pred = (cnt, 4 - cnt, 0)
        chord.append({"u": str(uval), "count_below": cnt,
                      "predicted": list(pred), "actual": row["inertia"],
                      "match": list(pred) == row["inertia"]})
    out["chord_reading"] = chord
    assert all(c["match"] for c in chord), chord

    # (B')(C')：多条过 [I] 的直线 {x I + t B}，B 取 W 中与 I 无关的成员
    lines = []
    for bname, B in [("D", D), ("R", R), ("D+R", D + R), ("D-R", D - R),
                     ("2D+R", 2 * D + R), ("D+2R", D + 2 * R)]:
        pu2 = sp.Poly(sp.expand((U * sp.eye(N) + B).det()), U, domain="QQ")
        ivs = []
        for (a, b), mult in pu2.intervals():
            ivs.append({"a": sp.Rational(a), "b": sp.Rational(b), "mult": int(mult)})
        ivs.sort(key=lambda r: r["a"])
        rows2 = []
        roots = pu2.real_roots()
        for i in range(len(ivs) + 1):
            lo = ivs[i - 1]["b"] if i > 0 else None
            hi = ivs[i]["a"] if i < len(ivs) else None
            if lo is None:
                s = hi - 1
            elif hi is None:
                s = lo + 1
            else:
                s = lo + (hi - lo) / 2
            inr, ok = certified_inertia(sp.Rational(s) * sp.eye(N) + B)
            cnt = sum(1 for r in roots if r < s)
            rows2.append({"u": str(s), "inertia": list(inr),
                          "count_below": cnt,
                          "predicted": [cnt, 4 - cnt, 0],
                          "match": list(inr) == [cnt, 4 - cnt, 0],
                          "certificate_ok": ok})
        assert all(r["match"] and r["certificate_ok"] for r in rows2), (bname, rows2)
        lines.append({"direction": bname,
                      "polynomial": str(pu2.as_expr()),
                      "real_root_count": len(ivs),
                      "all_roots_simple": all(v["mult"] == 1 for v in ivs),
                      "rows": rows2})
    out["lines_through_I"] = lines
    out["all_lines_have_four_simple_real_roots"] = all(
        l["real_root_count"] == 4 and l["all_roots_simple"] for l in lines)

    # (D) Cayley 八点组
    u0, u1, u2 = sp.symbols("u0 u1 u2")
    vec = sp.Matrix([u0, u1, u2, 1])
    eqs = [sp.expand((vec.T * I4 * vec)[0]),
           sp.expand((vec.T * D * vec)[0]),
           sp.expand((vec.T * R * vec)[0])]
    sol = sp.solve(eqs, [u0, u1, u2], dict=True)
    real_sol = []
    for s in sol:
        vals = [s[k] for k in (u0, u1, u2)]
        if all(v.is_real for v in vals):
            real_sol.append({str(k): str(v) for k, v in s.items()})
    G = sp.groebner(eqs, u0, u1, u2, order="lex", domain="QQ")
    out["octad_groebner"] = [str(g) for g in G]
    # 无穷远点：u3 = 0，按 v2 = 1 仿射化后求解
    v0, v1 = sp.symbols("v0 v1")
    vecinf = sp.Matrix([v0, v1, 1, 0])
    eqs_inf = [sp.expand((vecinf.T * I4 * vecinf)[0]),
               sp.expand((vecinf.T * D * vecinf)[0]),
               sp.expand((vecinf.T * R * vecinf)[0])]
    sol_inf = sp.solve(eqs_inf, [v0, v1], dict=True)
    out["octad_affine_solution_count"] = len(sol)
    out["octad_infinity_solution_count"] = len(sol_inf)
    out["octad_total_point_count"] = len(sol) + len(sol_inf)
    out["octad_real_solutions"] = real_sol
    out["octad_real_solutions_at_infinity"] = [
        {str(k): str(v) for k, v in s.items()} for s in sol_inf
        if all(s[k].is_real for k in (v0, v1))]
    out["octad_has_no_real_point_reason"] = (
        "I 正定，u^T I u = 0 在 RP^3 中只有 u = 0，故底点集无实点")
    assert out["octad_total_point_count"] == 8, out["octad_total_point_count"]
    assert not real_sol and not out["octad_real_solutions_at_infinity"]
    return out


def main():
    R = sp.Matrix([[1, 1, 0, 0],
                   [1, 2, 1, 0],
                   [0, 1, 3, 1],
                   [0, 0, 1, 4]])
    res = analyse(R)
    res["R"] = [[str(R[i, j]) for j in range(N)] for i in range(N)]
    (Path(__file__).resolve().parent.parent / "results" / "hyperbolic_net.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print("判别式次数:", res["degree"], " 不可约:", res["irreducible"],
          " 光滑:", res["smooth"])
    print("过 [I] 的直线实根数:", res["line_real_root_count"])
    print("直线实根隔离区间:", res["line_real_roots"])
    for r in res["line_intervals"]:
        print("  区间 %d  代表点 %s  惯性 %s" % (
            r["interval_index"], r["samples"][0], r["inertia"]))
    print("弦上读数:", [(c["u"], c["count_below"], c["match"]) for c in res["chord_reading"]])
    print("过 [I] 的各直线均四个单实根:", res["all_lines_have_four_simple_real_roots"])
    for l in res["lines_through_I"]:
        print("  方向 %-6s 实根数=%d 惯性序列=%s" % (
            l["direction"], l["real_root_count"],
            [r["inertia"] for r in l["rows"]]))
    print("八点组: 仿射 %d + 无穷远 %d = %d，实点 %d" % (
        res["octad_affine_solution_count"], res["octad_infinity_solution_count"],
        res["octad_total_point_count"], len(res["octad_real_solutions"])))


if __name__ == "__main__":
    main()
