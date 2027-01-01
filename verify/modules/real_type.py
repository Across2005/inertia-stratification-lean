"""一般有理网的判别式曲线实型判定：分支数、闭分支数、实奇点数、孤立实点数。

方法。取射影平面中的一点 P 为中心，用过 P 的直线束参数化平面。取与 P 构成基的两条
单位向量 c1, c2，纤维方向以 u 遍历仿射直线（u = 无穷对应于 c1 方向），纤维上的点写为
    P + (u c1 + c2) t .
在该纤维的仿射图卡上，纤维与判别式曲线 F 的交点由一元四次式
    G_u(t) = F(P + (u c1 + c2) t)
给出；G_u 关于 t 的判别式是 u 的单变量多项式，其实根即分岔方向。相邻分岔方向之间，
纤维与曲线的实交点数恒定，由此得到 Thom 剖面 r(u)。

由剖面读出分支数：光滑四次曲线的每个卵形在方向空间贡献一个区间，其两端各产生一次
实交点数的改变，故改变次数为卵形数的两倍；伪线数 p 由 r(u) 的奇偶性给出（卵形对任一
纤维贡献偶数个交点，伪线贡献奇数个），而光滑四次曲线的伪线数至多为一。于是
    分支数 b = (改变次数)/2 + p.
该读法要求中心不在任何卵形内部，故脚本只采用剖面最小值为零的中心，并在多个有理中心
上取多数读数。全程有理数运算，不使用浮点阈值。
"""

from __future__ import annotations

import json
import random
from collections import Counter
from fractions import Fraction
from pathlib import Path

import sympy as sp

X0, X1, X2, T = sp.symbols("x0 x1 x2 t")
US = sp.Symbol("u")

# 候选中心：射影点，符号整体翻转视为同一点，故只取互不同格的代表。
# 其中 (5,2,0) 与 (7,2,0) 对应签名不定的成员，(0,-1,1) 与 (0,1,-1) 亦然。
CANDIDATE_CENTERS = [
    (1, 0, 0), (0, 1, 0), (0, 0, 1),
    (5, 2, 0), (7, 2, 0), (11, 3, 0), (0, -1, 1), (0, 1, -1), (1, 0, -1),
    (1, 1, 1), (2, 1, 1), (1, -1, 1), (-1, 1, 1), (1, 1, -1),
]


def sym_matrix(M):
    return sp.Matrix([[sp.Rational(Fraction(v)) for v in row] for row in M])


def random_symmetric(rng, n, lo=-3, hi=3):
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            v = rng.randint(lo, hi)
            M[i][j] = v
            M[j][i] = v
    return M


def random_net(seed, n=4):
    """与论文附录所载生成规则一致：同一随机流依次取三个对称矩阵。"""
    rng = random.Random(seed)
    return random_symmetric(rng, n), random_symmetric(rng, n), random_symmetric(rng, n)


def discriminant_polynomial(A0, A1, A2):
    """判别式的齐次式 F(x0,x1,x2) = det(x0 A0 + x1 A1 + x2 A2)，次数为 4。"""
    n = len(A0)
    m0, m1, m2 = sym_matrix(A0), sym_matrix(A1), sym_matrix(A2)
    M = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = X0 * m0[i, j] + X1 * m1[i, j] + X2 * m2[i, j]
    return sp.expand(M.det())


def complement(P):
    k = next(i for i, c in enumerate(P) if c != 0)
    others = [i for i in range(3) if i != k]
    c1 = [1 if i == others[0] else 0 for i in range(3)]
    c2 = [1 if i == others[1] else 0 for i in range(3)]
    return c1, c2


def fiber_poly(F, P, c1, c2):
    subs = {}
    for i in range(3):
        subs[[X0, X1, X2][i]] = sp.Rational(P[i]) + (US * c1[i] + c2[i]) * T
    return sp.expand(F.subs(subs, simultaneous=True))


def count_at(F, P, c1, c2, uval):
    G = sp.expand(fiber_poly(F, P, c1, c2).subs(US, uval))
    p = sp.Poly(G, T, domain="QQ")
    n = int(p.count_roots(-sp.oo, sp.oo))
    if p.degree() < 4:
        n += 1
    return n


def count_at_infinity(F, P, c1):
    """u 无穷所对应的纤维（由 P 与 c1 张成）上的实交点数。"""
    H = sp.expand(F.subs({
        X0: sp.Rational(P[0]) * 1 + c1[0] * T,
        X1: sp.Rational(P[1]) * 1 + c1[1] * T,
        X2: sp.Rational(P[2]) * 1 + c1[2] * T,
    }, simultaneous=True))
    p = sp.Poly(H, T, domain="QQ")
    n = int(p.count_roots(-sp.oo, sp.oo))
    if p.degree() < 4:
        n += 1
    return n


def profile_for_center(F, P):
    c1, c2 = complement(P)
    G = fiber_poly(F, P, c1, c2)
    try:
        disc = sp.expand(sp.discriminant(sp.Poly(G, T, domain="QQ[u]").as_expr(), T))
    except Exception:
        return [], None
    pu = sp.Poly(disc, US, domain="QQ")
    if pu.degree() <= 0:
        return [], None
    roots = []
    for (a, b), _mult in pu.intervals():
        a = sp.Rational(a)
        b = sp.Rational(b)
        roots.append(a if a == b else (a + b) / 2)
    roots = sorted(set(roots))
    edges = []
    if roots:
        edges.append(("(-inf,%s)" % roots[0], roots[0] - 1))
        for i in range(len(roots) - 1):
            edges.append(("(%s,%s)" % (roots[i], roots[i + 1]), (roots[i] + roots[i + 1]) / 2))
        edges.append(("(%s,+inf)" % roots[-1], roots[-1] + 1))
    else:
        edges.append(("RP^1", sp.Rational(0)))
    rows = []
    for label, uval in edges:
        rows.append({
            "interval": label,
            "sample_u": str(uval),
            "real_intersections": count_at(F, P, c1, c2, uval),
        })
    n_inf = count_at_infinity(F, P, c1)
    # 方向 u 无穷若为分岔方向，则两端的计数不同；否则两端与无穷纤维同值
    wrap_critical = rows[-1]["real_intersections"] != rows[0]["real_intersections"]
    rows.append({
        "interval": "(u=inf)",
        "sample_u": "inf",
        "real_intersections": n_inf,
    })
    return rows, wrap_critical


def components_from_profile(rows, wrap_critical):
    counts = [r["real_intersections"] for r in rows[:-1]]
    n_inf = rows[-1]["real_intersections"]
    changes = sum(1 for i in range(len(counts) - 1) if counts[i] != counts[i + 1])
    if wrap_critical:
        if counts[-1] != counts[0]:
            changes += 1
    else:
        # 两端通过 u 无穷相连，合并为一个射影区间
        if counts[-1] != counts[0]:
            return None, None, changes, min(counts + [n_inf])
        counts = counts[:-1] + [counts[0]]
    pseudolines = counts[0] % 2
    if changes % 2 != 0:
        return None, None, changes, min(counts + [n_inf])
    return changes // 2 + pseudolines, pseudolines, changes, min(counts + [n_inf])


def smooth(F):
    """判别式曲线是否光滑：逐个仿射图卡检验 (f, f_x, f_y) 的 Groebner 基是否为 {1}。

    齐次理想 (F, F_x0, F_x1, F_x2) 恒含原点，不能直接作为判据。
    """
    charts = []
    for idx in range(3):
        others = [i for i in range(3) if i != idx]
        ua, ub = [X0, X1, X2][others[0]], [X0, X1, X2][others[1]]
        f = sp.expand(F.subs([X0, X1, X2][idx], 1))
        g = sp.groebner([f, sp.diff(f, ua), sp.diff(f, ub)], ua, ub, order="lex")
        basis = [sp.expand(p.as_expr()) for p in g.polys]
        charts.append(len(basis) == 1 and basis[0] == 1)
    return all(charts), charts


def real_points_at_infinity(F):
    g = sp.expand(F.subs(X2, 0))
    if g == 0:
        return 0, []
    p = sp.Poly(g, X0, X1, domain="QQ")
    n = 0
    if p.degree(X0) == p.degree():
        pu = sp.Poly(sp.expand(g.subs(X1, 1)), X0, domain="QQ")
        n += len(pu.intervals())
    else:
        pu = sp.Poly(sp.expand(g.subs(X0, 1)), X1, domain="QQ")
        n += len(pu.intervals())
    if sp.expand(g).subs({X0: 1, X1: 0}) == 0:
        n += 1
    return n, []


def analyse(name, A0, A1, A2):
    F = discriminant_polynomial(A0, A1, A2)
    triv, basis = smooth(F)
    m_inf, _ = real_points_at_infinity(F)
    per_center = []
    for P in CANDIDATE_CENTERS:
        rows, wrap = profile_for_center(F, P)
        if not rows:
            continue
        b, p, ch, mn = components_from_profile(rows, wrap)
        per_center.append({
            "center": [str(c) for c in P],
            "profile": rows,
            "changes": ch,
            "min_intersections": mn,
            "pseudolines": p,
            "components": b if mn == 0 else None,
            "clean": mn == 0,
        })
    clean = [c for c in per_center if c["clean"] and c["components"] is not None]
    votes = Counter(c["components"] for c in clean)
    certified = False
    b = p = None
    if votes:
        top, cnt = votes.most_common(1)[0]
        if cnt >= 2:
            certified = True
            b = top
            p = [c["pseudolines"] for c in clean if c["components"] == top][0]
    return {
        "name": name,
        "smooth": bool(triv),
        "groebner_basis_size": len(basis),
        "real_points_at_infinity": m_inf,
        "centers": per_center,
        "components_certified": bool(certified),
        "components": b,
        "pseudolines": p,
        "closed_components": (b - p) if (b is not None and p is not None) else None,
        "isolated_points": 0 if triv else None,
        "discriminant": str(sp.expand(F)),
    }


def main() -> int:
    out = {"theorem": "一般有理网的判别式曲线实型判定", "nets": []}

    I4 = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
    D = [[(i + 1) if i == j else 0 for j in range(4)] for i in range(4)]
    R = [[1, 1, 0, 0], [1, 2, 1, 0], [0, 1, 3, 1], [0, 0, 1, 4]]
    out["nets"].append(analyse("hyperbolic", I4, D, R))

    for seed in (20261205, 20261206, 20261207, 20261208):
        A0, A1, A2 = random_net(seed)
        rec = analyse("seed-%d" % seed, A0, A1, A2)
        rec["A0"] = A0
        rec["A1"] = A1
        rec["A2"] = A2
        out["nets"].append(rec)

    dest = Path(__file__).resolve().parent.parent / "results" / "real_type.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    for n in out["nets"]:
        print("%-16s smooth=%s components=%s closed=%s pseudolines=%s m_inf=%s certified=%s"
              % (n["name"], n["smooth"], n["components"], n["closed_components"],
                 n["pseudolines"], n["real_points_at_infinity"], n["components_certified"]))
        for c in n["centers"]:
            print("   center %-8s clean=%-5s changes=%-3s min=%-2s profile=%s"
                  % (",".join(c["center"]), c["clean"], c["changes"], c["min_intersections"],
                     [r["real_intersections"] for r in c["profile"]]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
