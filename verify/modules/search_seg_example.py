"""搜索一个合格的 (2,2) 束算例：Δ 为 12 次、12 个互异根，且 λ=0 为单根。

构造：B0 取成使 D1_0 = s^2 (t^2 - 4 s^2)，即恰有一个二重根（s=0）与两个单根；
再随机搜索 B1，要求 det(B0 - λB1) 不恒为零、Δ 的次数为 12、Δ 无重因子、Δ'(0) 不为零。
命中后把 B0、B1 提升回 4 阶对称矩阵 A0、A1（限制映射的核是 Segre 二次曲面的方程）。

用法：python search_seg_example.py [最大种子数]
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seg_re2 import (  # noqa: E402
    LAM,
    MONOMIAL_INDEX,
    XS,
    correct_B,
    discriminants,
    node_check,
    singular_points,
)

# 注意 D1_of 用的是 B 的**列**：第 j 列给出第 j 个纤维二次型系数在 (s^2, st, t^2) 上的展开。
# 取列 0 = (4,0,0)、列 1 = (2,-8,2)、列 2 = (0,0,1)，
# 则 q1 = 4s^2、q2 = 2s^2 - 8st + 2t^2、q3 = t^2，
# D1_0 = q2^2 - 4 q1 q3 = 4 (s-t)^2 (s^2 - 6st + t^2)：恰有一个二重根（s=t）与两个单根，
# 且 q1(p0) = 4、q3(p0) = 1 不为零（避免 p0 成为对所有 λ 恒成立的分支点）。
# 整数 4 阶对称矩阵的限制像还要求 B 在 (0,1),(1,0),(1,1),(1,2),(2,1) 处为偶数，B0 已满足。
B0 = [[4, 2, 0], [0, -8, 0], [0, 2, 1]]
EVEN_POSITIONS = ((0, 1), (1, 0), (1, 1), (1, 2), (2, 1))


def correct_B_sym(A):
    B = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
    for i in range(4):
        for j in range(i, 4):
            coeff = A[i][j] * (1 if i == j else 2)
            e = tuple(XS[i][k] + XS[j][k] for k in range(4))
            idx = MONOMIAL_INDEX.get(e)
            if idx is None:
                continue
            B[idx[0]][idx[1]] += coeff
    return B


def lift(B):
    """把一般 3x3 的 B 提升为 4 阶对称整数矩阵 A，使 correct_B(A) = B。"""
    idx = [(i, j) for i in range(4) for j in range(i, 4)]
    a = sp.symbols("a0:%d" % len(idx))
    A = [[None] * 4 for _ in range(4)]
    for k, (i, j) in enumerate(idx):
        A[i][j] = a[k]
        A[j][i] = a[k]
    Bc = correct_B_sym(A)
    eqs = [Bc[i][j] - sp.Integer(B[i][j]) for i in range(3) for j in range(3)]
    sol = sp.solve(eqs, list(a), dict=True)
    if not sol:
        return None
    s = sol[0]
    free = [x for x in a if x not in s]
    for val in (0, 1, -1, 2, -2, 3):
        sub = {f: val for f in free}
        try:
            A_int = [
                [int(sp.simplify(s.get(A[i][j], A[i][j]).subs(sub))) for j in range(4)]
                for i in range(4)
            ]
        except Exception:
            continue
        if correct_B(A_int) == [[sp.Integer(v) for v in row] for row in B]:
            return A_int
    return None


def search(max_seed: int = 400):
    stats = {"det_nonzero": 0, "deg12": 0, "squarefree": 0, "simple_at_zero": 0}
    hits = []
    for seed in range(max_seed):
        rng = random.Random(seed)
        B1 = [[rng.randint(-2, 2) for _ in range(3)] for _ in range(3)]
        for pos in EVEN_POSITIONS:
            B1[pos[0]][pos[1]] = 2 * rng.randint(-2, 2)
        detB = sp.expand(
            sp.Matrix(
                [
                    [
                        sp.Integer(B0[i][j]) - LAM * sp.Integer(B1[i][j])
                        for j in range(3)
                    ]
                    for i in range(3)
                ]
            ).det()
        )
        if detB == 0:
            continue
        stats["det_nonzero"] += 1
        _D1, d1, _d2 = discriminants(B0, B1)
        if d1 == 0:
            continue
        p1 = sp.Poly(d1, LAM)
        if p1.degree() != 12:
            continue
        stats["deg12"] += 1
        gg = sp.Poly(sp.gcd(p1, sp.Poly(sp.diff(d1, LAM), LAM)), LAM)
        if gg.degree() > 0:
            continue
        stats["squarefree"] += 1
        if sp.diff(d1, LAM).subs(LAM, 0) == 0:
            continue
        stats["simple_at_zero"] += 1
        nreal = len(sp.Poly(d1, LAM).real_roots())
        hits.append({"seed": seed, "B1": B1, "real_roots": nreal})
        if nreal == 12:
            break
    return stats, hits


def main() -> int:
    max_seed = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    stats, hits = search(max_seed)
    out = {"stats": stats, "hits": len(hits), "best": None}
    if hits:
        best = max(hits, key=lambda h: h["real_roots"])
        A0 = lift(B0)
        A1 = lift(best["B1"])
        out["best"] = {
            "seed": best["seed"],
            "B0": B0,
            "B1": best["B1"],
            "real_roots": best["real_roots"],
            "A0": A0,
            "A1": A1,
        }
        if A0 is not None and A1 is not None:
            pts = singular_points(B0, best["B1"], 0)
            out["best"]["singular_points_at_zero"] = pts
            checks = []
            for item in pts:
                checks.append(
                    node_check(B0, best["B1"], 0, item["chart"], item["solution"])
                )
            out["best"]["node_checks"] = checks
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
