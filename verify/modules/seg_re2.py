"""(2,2) 束的正确限制矩阵、判别式与奇点判据。

对象：P^1 x P^1 上的 (2,2) 型曲线族，由**一般 3x3 矩阵** B(λ) = B0 - λB1 表示
（九个单项式 s^2u^2, s^2uv, s^2v^2, stu^2, stuv, stv^2, t^2u^2, t^2uv, t^2v^2
与九个系数一一对应；内核旧实现把它们合并成对称 3x3，是已知缺陷）。

记 m(p) = (s^2, st, t^2)、n(q) = (u^2, uv, v^2)，则 (2,2) 型为 F = m^T B n。
对固定 p，纤维是 (u,v) 的二次型，其系数为 (A, Bc, C) = m(p)^T B，判别式

    D1_λ(p) = Bc(p)^2 - 4 A(p) C(p)

是 p 的四次式。C_λ 奇异当且仅当 D1_λ 有重根：曲线 C_λ 经第一投影是 P^1 的二重覆盖，
分支除子即 D1_λ 的零点；分支除子非约化当且仅当 D1_λ 有重根。

判别式取 Δ(λ) = disc_s(D1_λ(s,1))；另一图卡 disc_t(D1_λ(1,t)) 覆盖 s=0 处的重根。
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import sympy as sp

S, T, U, V, LAM = sp.symbols("s t u v lam")

MONOMIAL_INDEX = {
    (2, 0, 2, 0): (0, 0),
    (2, 0, 1, 1): (0, 1),
    (2, 0, 0, 2): (0, 2),
    (1, 1, 2, 0): (1, 0),
    (1, 1, 1, 1): (1, 1),
    (1, 1, 0, 2): (1, 2),
    (0, 2, 2, 0): (2, 0),
    (0, 2, 1, 1): (2, 1),
    (0, 2, 0, 2): (2, 2),
}
XS = [(1, 0, 1, 0), (1, 0, 0, 1), (0, 1, 1, 0), (0, 1, 0, 1)]


def correct_B(A):
    """4 阶对称矩阵 A 在 Segre 二次曲面上的限制所对应的**一般 3x3 矩阵**。

    行按 (s^2, st, t^2)，列按 (u^2, uv, v^2)。
    """
    B = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
    for i in range(4):
        for j in range(i, 4):
            coeff = sp.Integer(A[i][j]) * (1 if i == j else 2)
            if coeff == 0:
                continue
            e = tuple(XS[i][k] + XS[j][k] for k in range(4))
            idx = MONOMIAL_INDEX.get(e)
            if idx is None:
                continue
            B[idx[0]][idx[1]] += coeff
    return B


def form(B):
    """(2,2) 型 F = m^T B n。"""
    m = [S ** 2, S * T, T ** 2]
    n = [U ** 2, U * V, V ** 2]
    return sum(B[i][j] * m[i] * n[j] for i in range(3) for j in range(3))


def pencil_B(B0, B1):
    return [
        [sp.Integer(B0[i][j]) - LAM * sp.Integer(B1[i][j]) for j in range(3)]
        for i in range(3)
    ]


def D1_of(B0, B1):
    """D1_λ(p) = Bc(p)^2 - 4 A(p) C(p)，p 的四次式，系数含 λ。"""
    B = pencil_B(B0, B1)
    m = [S ** 2, S * T, T ** 2]
    A_ = sum(m[i] * B[i][0] for i in range(3))
    Bc = sum(m[i] * B[i][1] for i in range(3))
    C_ = sum(m[i] * B[i][2] for i in range(3))
    return sp.expand(Bc ** 2 - 4 * A_ * C_)


def discriminants(B0, B1):
    """返回 (Δ₁, Δ₂)：Δ₁ = disc_s(D1(s,1))，Δ₂ = disc_t(D1(1,t))。"""
    D1 = D1_of(B0, B1)
    if D1 == 0:
        return D1, sp.Integer(0), sp.Integer(0)
    d1 = sp.expand(sp.discriminant(sp.Poly(D1.subs(T, 1), S), S))
    d2 = sp.expand(sp.discriminant(sp.Poly(D1.subs(S, 1), T), T))
    return D1, d1, d2


def singular_points(B0, B1, lam_value):
    """在给定 λ 处按双图卡求 C_λ 的奇点（精确解）。"""
    B = [
        [
            sp.Integer(B0[i][j]) - sp.Rational(lam_value) * sp.Integer(B1[i][j])
            for j in range(3)
        ]
        for i in range(3)
    ]
    F = form(B)
    grads = [sp.diff(F, z) for z in (S, T, U, V)]
    found = []
    for sub, unknowns in (
        ({S: 1, U: 1}, [T, V]),
        ({S: 1, V: 1}, [T, U]),
        ({T: 1, U: 1}, [S, V]),
        ({T: 1, V: 1}, [S, U]),
    ):
        eqs = [sp.expand(g.subs(sub)) for g in grads]
        for sol in sp.solve(eqs, unknowns, dict=True):
            if any(x.free_symbols for x in sol.values()):
                continue
            found.append(
                {
                    "chart": {str(k): str(v) for k, v in sub.items()},
                    "solution": {str(k): str(v) for k, v in sol.items()},
                }
            )
    return found


def node_check(B0, B1, lam_value, chart, solution):
    """在给定点处检查是否为普通二重点：局部函数的海森行列式非零。

    chart 只含该图卡**被固定**的变量（例如 {"s": "1", "u": "1"}），
    solution 给出其余自由变量的取值。
    """
    B = [
        [
            sp.Integer(B0[i][j]) - sp.Rational(lam_value) * sp.Integer(B1[i][j])
            for j in range(3)
        ]
        for i in range(3)
    ]
    F = form(B)
    fixed = {sp.Symbol(k): sp.Rational(v) for k, v in chart.items()}
    sol = {sp.Symbol(k): sp.Rational(v) for k, v in solution.items()}
    free = [z for z in (S, T, U, V) if z not in fixed]
    if any(z not in sol for z in free):
        missing = [str(z) for z in free if z not in sol]
        return {"is_node": False, "reason": "解缺少自由变量：%s" % missing}
    f = sp.expand(F.subs(fixed))
    pt = {z: sol[z] for z in free}
    if sp.simplify(f.subs(pt)) != 0:
        return {"is_node": False, "reason": "该点不在曲线上"}
    hess = sp.Matrix([[sp.diff(f, a, b).subs(pt) for b in free] for a in free])
    det = sp.simplify(hess.det())
    return {
        "is_node": det != 0,
        "hessian_det": str(det),
        "free": [str(z) for z in free],
        "point": {str(z): str(sol[z]) for z in free},
    }


def run_report(B0, B1, lam_value=None):
    D1, d1, d2 = discriminants(B0, B1)
    out = {
        "B0": [[str(v) for v in row] for row in B0],
        "B1": [[str(v) for v in row] for row in B1],
        "D1": str(D1),
        "delta1": str(d1),
        "delta1_degree": int(sp.Poly(d1, LAM).degree()) if d1 != 0 else None,
        "delta1_factor": str(sp.factor(d1)),
        "delta2": str(d2),
        "delta2_degree": int(sp.Poly(d2, LAM).degree()) if d2 != 0 else None,
        "delta2_factor": str(sp.factor(d2)),
        "gcd_delta1_delta2": str(sp.gcd(sp.Poly(d1, LAM), sp.Poly(d2, LAM))),
    }
    if lam_value is not None:
        pts = singular_points(B0, B1, lam_value)
        out["lambda"] = str(lam_value)
        out["singular_points"] = pts
        checks = []
        for item in pts:
            chart = {"s": "1", "t": "1", "u": "1", "v": "1"}
            chart.update({k: v for k, v in item["chart"].items()})
            checks.append(node_check(B0, B1, lam_value, chart, item["solution"]))
        out["node_checks"] = checks
    return out


if __name__ == "__main__":
    B0 = [[1, 2, 0], [0, 1, 3], [2, 0, 1]]
    B1 = [[0, 1, 2], [3, 0, 1], [1, 2, 0]]
    print(json.dumps(run_report(B0, B1), ensure_ascii=False, indent=2))
