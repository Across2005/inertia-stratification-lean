r"""D1：网 W = span{A0, A1, A2} ⊂ Sym_4(R) 上的判别式曲线与惯性分层。

记 A(x, y) = A0 + x·A1 + y·A2，Δ_W = {(x,y) : det A(x,y) = 0}。
由于 A 的元素是 (x,y) 的线性函数，det A(x,y) 是 (x,y) 的四次齐次多项式，
故 Δ_W 在 RP^2 中是一条四次曲线。

定理（惯性分层）：
  (i)  惯性三元组在 W(R) \ Δ_W 的每个连通分支上为常值；
  (ii) 沿一条与 Δ_W 横截的路径穿过 Δ_W 的光滑点时，恰有一个特征值过零，
       故 Δr = 0 且 |Δp| + |Δm| = 2；
  (iii) Δ_W 是 RP^2 中的实四次曲线，分层的组合结构由 Δ_W(R) 的拓扑（分支与卵形）给出。

(ii) 的证明要点：若路径上 det 的零点为单根，则该点处 A 的亏秩恰为一
（亏秩 ≥ 2 时 det 沿任意曲线至少二阶消失）；亏秩一且单根时恰有一个特征值变号。

本模块对固定种子的若干个有理网，沿横截直线做精确有理算术的验证：
实根隔离、每区间三个有理代表点的惯性、证书复算、以及跨根的跳变幅度。
(iii) 的实四次曲线拓扑认证不在本模块范围内，相应结论在稿中按待证处理。
"""
from __future__ import annotations

import json
import random
import sys
from fractions import Fraction
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from quadric_classify.inertia import eliminate  # noqa: E402
from quadric_classify.certificate import verify  # noqa: E402

X, Y, S = sp.symbols("x y s")
N = 4
SEEDS = [20261205, 20261206, 20261207, 20261208]
PATHS = [((0, 0), (1, 0)), ((0, 0), (1, 1)), ((0, 0), (2, 3)), ((0, 0), (3, 1)),
         ((1, 1), (1, -1)), ((1, -1), (2, 1))]


def _frac(r):
    r = sp.Rational(r)
    return Fraction(int(r.p), int(r.q))


def random_symmetric(rng, n=N, lo=-3, hi=3):
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            v = rng.randint(lo, hi)
            M[i][j] = v
            M[j][i] = v
    return M


def discriminant(A0, A1, A2):
    M = sp.Matrix([[sp.Integer(A0[i][j]) + X * sp.Integer(A1[i][j]) + Y * sp.Integer(A2[i][j])
                    for j in range(N)] for i in range(N)])
    return sp.expand(M.det())


def net_inertia(A0, A1, A2, x, y):
    xr, yr = sp.Rational(x), sp.Rational(y)
    M = [[_frac(sp.Integer(A0[i][j]) + xr * sp.Integer(A1[i][j]) + yr * sp.Integer(A2[i][j]))
          for j in range(N)] for i in range(N)]
    red = eliminate(M)
    chk = verify(M, red.blocks, red.inertia)
    return red.inertia.as_tuple(), chk


def path_polynomial(f, base, direction):
    x0, y0 = base
    u, v = direction
    g = f.subs({X: sp.Rational(x0) + sp.Integer(u) * S,
                Y: sp.Rational(y0) + sp.Integer(v) * S})
    return sp.expand(g)


def isolating_intervals(g):
    p = sp.Poly(g, S, domain=sp.QQ)
    out = []
    for (a, b), mult in p.intervals():
        out.append({"a": sp.Rational(a), "b": sp.Rational(b), "mult": int(mult)})
    out.sort(key=lambda r: r["a"])
    return out


def refined_intervals(g, eps):
    """更细的实根隔离区间，用于相邻隔离区间首尾相接时取代表点。"""
    p = sp.Poly(g, S, domain=sp.QQ)
    out = []
    for (a, b), mult in p.intervals(eps=eps):
        out.append({"a": sp.Rational(a), "b": sp.Rational(b), "mult": int(mult)})
    out.sort(key=lambda r: r["a"])
    return out


def interval_samples(g, ivs):
    """由实根隔离区间构造 ℝ 上的开区间及每个区间三个互异有理代表点。

    相邻隔离区间可能首尾相接（b_i = a_{i+1}），此时零宽度上取不到三个互异代表点，
    改用更细的隔离区间定出该开区间，并断言宽度为正。
    """
    rows = []
    refined = None
    if not ivs:
        return [("(-inf, +inf)", [sp.Rational(0), sp.Rational(1), sp.Rational(-1)])]
    first = ivs[0]["a"]
    rows.append(("(-inf, %s)" % ivs[0]["a"], [first - 1, first - 2, first - 3]))
    for i in range(len(ivs) - 1):
        lo, hi = ivs[i]["b"], ivs[i + 1]["a"]
        if hi <= lo:
            if refined is None:
                refined = refined_intervals(g, sp.Rational(1, 10 ** 6))
            assert len(refined) == len(ivs), "细化后的根数不应改变"
            lo, hi = refined[i]["b"], refined[i + 1]["a"]
        assert hi > lo, "代表点所在开区间宽度必须为正：(%s, %s)" % (lo, hi)
        width = hi - lo
        rows.append(("(%s, %s)" % (lo, hi),
                     [lo + width / 4, lo + width / 2, lo + 3 * width / 4]))
    last = ivs[-1]["b"]
    rows.append(("(%s, +inf)" % last, [last + 1, last + 2, last + 3]))
    for label, samples in rows:
        for s in samples:
            assert g.subs(S, s) != 0, "代表点落在判别式上：%s" % s
        assert len(set(samples)) == 3, "同一区间的三个代表点必须互异：%s %s" % (label, samples)
    return rows


def verify_path(A0, A1, A2, f, base, direction):
    g = path_polynomial(f, base, direction)
    p = sp.Poly(g, S, domain=sp.QQ)
    if p.degree() != 4:
        return None
    ivs = isolating_intervals(g)
    if len(ivs) < 3:
        return None
    if any(iv["mult"] != 1 for iv in ivs):
        return None
    rows = interval_samples(g, ivs)
    out = []
    for label, samples in rows:
        inertias = []
        ok = True
        for s in samples:
            x = sp.Rational(base[0]) + sp.Integer(direction[0]) * s
            y = sp.Rational(base[1]) + sp.Integer(direction[1]) * s
            inr, chk = net_inertia(A0, A1, A2, x, y)
            assert chk["ok"], chk
            ok = ok and chk["ok"]
            inertias.append(inr)
        assert len(set(inertias)) == 1, "同一区间内惯性应常值：%s %s" % (label, inertias)
        out.append({"interval": label,
                    "samples": [str(s) for s in samples],
                    "inertia": list(inertias[0]),
                    "certificate_ok": ok})
    jumps = []
    for i in range(len(out) - 1):
        p0, m0, r0 = out[i]["inertia"]
        p1, m1, r1 = out[i + 1]["inertia"]
        dp, dm, dr = p1 - p0, m1 - m0, r1 - r0
        assert dr == 0, "跨单根时零惯性指数不应改变"
        assert abs(dp) + abs(dm) == 2, "跨单根时应恰有一个特征值过零"
        assert dp == -dm, "Δp 与 Δm 应互为相反数"
        jumps.append({"between": [out[i]["interval"], out[i + 1]["interval"]],
                      "delta": [dp, dm, dr]})
    # 有理根处可直接核验亏秩为一
    rational_roots = []
    for iv in ivs:
        if iv["a"] == iv["b"]:
            s = iv["a"]
            x = sp.Rational(base[0]) + sp.Integer(direction[0]) * s
            y = sp.Rational(base[1]) + sp.Integer(direction[1]) * s
            inr, chk = net_inertia(A0, A1, A2, x, y)
            assert chk["ok"], chk
            assert inr[2] == 1, "单根处应恰亏一秩"
            rational_roots.append({"s": str(s), "inertia": list(inr), "corank": inr[2]})
    return {
        "base": list(base),
        "direction": list(direction),
        "path_polynomial": str(g),
        "path_factorization": str(sp.factor(g)),
        "real_roots": [{"a": str(iv["a"]), "b": str(iv["b"]), "mult": iv["mult"]} for iv in ivs],
        "real_root_count": len(ivs),
        "intervals": out,
        "jumps": jumps,
        "rational_roots_checked": rational_roots,
        "assertions": {
            "inertia_constant_on_each_interval": True,
            "jump_is_single_eigenvalue_crossing": True,
            "certificates_replayed": True,
        },
    }


def run() -> dict:
    nets = []
    for seed in SEEDS:
        rng = random.Random(seed)
        found = None
        for attempt in range(200):
            A0 = random_symmetric(rng)
            A1 = random_symmetric(rng)
            A2 = random_symmetric(rng)
            f = discriminant(A0, A1, A2)
            if sp.Poly(f, X, Y).total_degree() != 4:
                continue
            paths = []
            for base, direction in PATHS:
                res = verify_path(A0, A1, A2, f, base, direction)
                if res is not None:
                    paths.append(res)
                if len(paths) == 2:
                    break
            if len(paths) == 2:
                assert len(paths) == 2
                found = {"seed": seed, "attempt": attempt,
                         "A0": A0, "A1": A1, "A2": A2,
                         "discriminant_quartic": str(f),
                         "discriminant_degree": sp.Poly(f, X, Y).total_degree(),
                         "paths": paths}
                break
        assert found is not None, "种子 %d 未找到可验证的网" % seed
        nets.append(found)
    assert len(nets) == 4, "论文给出四个网、共八条路径"
    return {
        "object": "W = span{A0,A1,A2} ⊂ Sym_4(R)，Δ_W = {det A(x,y) = 0}",
        "nets": nets,
        "theorem": {
            "i": "惯性三元组在 W(R)\Δ_W 的每个连通分支上为常值",
            "ii": "横截穿过 Δ_W 的光滑点时 Δr = 0 且 |Δp| + |Δm| = 2",
            "iii": "Δ_W 是 RP^2 中的实四次曲线，分层组合由 Δ_W(R) 的拓扑给出",
        },
        "verification_scope": {
            "i_verified_on_lines": True,
            "ii_verified_on_lines": True,
            "iii_topology_certified": False,
            "note": "(iii) 的实四次曲线分支与卵形结构未做认证，稿中按待证处理",
        },
    }


def main():
    res = run()
    out = Path(__file__).resolve().parent.parent / "results" / "net_inertia.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    return res


if __name__ == "__main__":
    print(json.dumps(main(), ensure_ascii=False, indent=2))
