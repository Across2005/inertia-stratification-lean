r"""奇点处穿越跃迁的完全公式：实算与证书复算。

设定。设 W ⊂ Sym_n(R) 为线性子空间，A* ∈ W 亏秩 k，K = ker A*，
A' 为 A* 在 K 的正交补上的限制（非奇异）。取 B ∈ W，相对于分解
R^n = K^⊥ ⊕ K 把 B 分块为 [[B11, B12], [B21, B22]]，C = B22 = B|_K。

定理（穿越跃迁）。记 j = corank C，K2 = ker C ⊂ K，C^ = C|_{K2^⊥}，
M(t) = B21 (A' + t B11)^{-1} B12，M = M(0)，M2 = M|_{K2}。则

  (i)   det(A* + tB) = det(A' + tB11) · t^k · det(C - t M(t))；
  (ii)  若 M2 非奇异，则 det(A* + tB) 在 t = 0 处的根重数恰为 k + j；
  (iii) 在 (ii) 的前提下，存在 ε > 0 使 0 < |t| < ε 时
          in(A* + tB) = in(A') ⊕ in(C^) ⊕ in(-M2)     (t > 0),
          in(A* + tB) = in(A') ⊕ in(-C^) ⊕ in(-M2)    (t < 0)；
  (iv)  净跃迁 Δ = in(t>0) - in(t<0) 满足
          Δp = -Δm = p(C^) - m(C^)，Δr = 0。

推论（重数与跃迁幅度）。在 (ii) 的前提下记 m0 = k + j，d = |Δp| = |Δm|，则
  (a) m0 ≡ d (mod 2)；
  (b) m0 + d <= 2k，等号成立当且仅当 C^ 定号；
  (c) 若 k + j > n，则 det(A* + tB) 恒为零（det 关于 t 的次数不超过 n）；
  (d) 若 M2 奇异，则问题在 K2 上递归：限制束 (C|_{K2}, M2) 与本定理同型，
      其重数结构决定 det(A* + tB) 的重数，特殊情形下 det 恒为零。

本模块对 n = 4、k = 1, 2, 3 的有理算例逐条实算：根重数由 det 的 t 展开读出，
两侧惯性由主元证书生成并由独立复算器重放，预测值由 (iii) 给出。
全部计算在 sympy 的有理数域上完成，不使用浮点。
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
    """内核包依赖 numpy（canonical 模块），此处只加载 inertia 与 certificate。"""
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

T = sp.symbols("t")


def to_frac_matrix(M):
    return [[Fraction(int(sp.Rational(M[i, j]).p), int(sp.Rational(M[i, j]).q))
             for j in range(M.cols)] for i in range(M.rows)]


def inertia(M):
    """由内核主元消去给出惯性三元组；零维矩阵返回 (0,0,0)。"""
    if M.rows == 0:
        return (0, 0, 0)
    return tuple(inertia_of(to_frac_matrix(M)).as_tuple())


def certified_inertia(M):
    """生成证书并由独立复算器重放，返回 (惯性, 复算是否通过)。"""
    fm = to_frac_matrix(M)
    red = eliminate(fm)
    chk = verify(fm, red.blocks, red.inertia)
    return tuple(red.inertia.as_tuple()), bool(chk["ok"])


def add_inertia(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def flip_inertia(a):
    return (a[1], a[0], a[2])


def kernel_basis(A):
    ns = A.nullspace()
    return sp.Matrix.hstack(*ns) if ns else sp.zeros(A.rows, 0)


def complement_basis(A):
    rs = A.rowspace()
    return sp.Matrix.hstack(*[r.T for r in rs]) if rs else sp.zeros(A.cols, 0)


def block_decomposition(Astar, B):
    """相对于 R^n = K^⊥ ⊕ K 的分块。"""
    Kmat = kernel_basis(Astar)
    P = complement_basis(Astar)
    Acomp = P.T * Astar * P
    return (P, Kmat, Acomp,
            P.T * B * P, P.T * B * Kmat, Kmat.T * B * P, Kmat.T * B * Kmat)


def root_multiplicity(Astar, B):
    """det(A* + tB) 在 t = 0 处的根重数；恒零时返回 None。"""
    g = sp.expand((Astar + T * B).det())
    p = sp.Poly(g, T, domain="QQ")
    if p.is_zero:
        return None
    return int(min(m[0] for m in p.monoms() if p.coeff_monomial(T ** m[0]) != 0))


def predict(Astar, B):
    """由定理给出预测值。"""
    P, Kmat, Acomp, B11, B12, B21, B22 = block_decomposition(Astar, B)
    k = Kmat.cols
    n = Astar.rows
    j = B22.cols - B22.rank()
    inA = inertia(Acomp)
    M = B21 * Acomp.inv() * B12
    if j == 0:
        K2 = sp.zeros(B22.rows, 0)
        Pc = sp.eye(B22.rows)
        Chat = B22
    else:
        K2 = kernel_basis(B22)
        Pc = complement_basis(B22)
        Chat = Pc.T * B22 * Pc
    M2 = K2.T * M * K2
    j2 = M2.cols - M2.rank() if M2.rows else 0
    inC = inertia(Chat)
    inM = inertia(-M2)
    plus = add_inertia(add_inertia(inA, inC), inM)
    minus = add_inertia(add_inertia(inA, flip_inertia(inC)), inM)
    jump = (inC[0] - inC[1], inC[1] - inC[0], 0)
    return {"n": n, "k": k, "j": j, "j2": j2,
            "in_Aprime": list(inA), "in_Chat": list(inC), "in_negM2": list(inM),
            "predict_plus": list(plus), "predict_minus": list(minus),
            "predict_jump": list(jump), "predict_multiplicity": k + j}


def check_case(name, Astar, B, tval=sp.Rational(1, 1000)):
    """实算并核验定理与推论。

    退化情形分两类记录：k + j > n 时 det 恒为零（推论 (c)）；
    M2 奇异时问题递归（推论 (d)），此时只核验 det 恒为零或重数超过 k + j。
    """
    pred = predict(Astar, B)
    mult = root_multiplicity(Astar, B)
    n, k, j, j2 = pred["n"], pred["k"], pred["j"], pred["j2"]

    if k + j > n:
        assert mult is None, (name, mult, pred)
        return {"name": name, "status": "excluded_by_degree", "corank": k,
                "corank_Chat": j, "corank_M2": j2, "dimension": n,
                "predict_multiplicity": k + j,
                "reason": "k + j = %d > n = %d，故 det(A*+tB) 恒为零" % (k + j, n)}

    if j2 > 0:
        assert mult is None or mult > k + j, (name, mult, pred)
        return {"name": name, "status": "recursive", "corank": k,
                "corank_Chat": j, "corank_M2": j2, "dimension": n,
                "root_multiplicity": mult, "predict_multiplicity": k + j,
                "reason": "M2 奇异，限制束 (C|_{K2}, M2) 与定理同型；"
                          "此处 det 恒为零" if mult is None else
                          "M2 奇异，重数 %d 超过 k + j = %d" % (mult, k + j)}

    in_plus, ok_plus = certified_inertia(Astar + tval * B)
    in_minus, ok_minus = certified_inertia(Astar - tval * B)
    jump = (in_plus[0] - in_minus[0], in_plus[1] - in_minus[1], in_plus[2] - in_minus[2])
    d = abs(jump[0])
    conds = {
        "multiplicity_matches": mult == pred["predict_multiplicity"],
        "plus_matches": list(in_plus) == pred["predict_plus"],
        "minus_matches": list(in_minus) == pred["predict_minus"],
        "jump_matches": list(jump) == pred["predict_jump"],
        "jump_antisymmetric": jump[0] == -jump[1] and jump[2] == 0,
        "parity": (mult % 2) == (d % 2),
        "bound": mult + d <= 2 * k,
        "equality_iff_Chat_definite":
            (mult + d == 2 * k) == (pred["in_Chat"][0] == 0 or pred["in_Chat"][1] == 0),
        "multiplicity_le_n": mult <= n,
        "certificates_replayed": ok_plus and ok_minus,
    }
    assert all(conds.values()), (name, conds, mult, in_plus, in_minus, pred)
    return {"name": name, "status": "verified", "corank": k,
            "corank_Chat": j, "corank_M2": j2, "root_multiplicity": mult,
            "inertia_plus": list(in_plus), "inertia_minus": list(in_minus),
            "jump": list(jump), "jump_magnitude": d,
            "in_Aprime": pred["in_Aprime"], "in_Chat": pred["in_Chat"],
            "in_negM2": pred["in_negM2"], "conditions": conds}


def diag(*d):
    return sp.diag(*[sp.Rational(v) for v in d])


def build_cases():
    cases = []
    A1 = diag(1, 1, 0, 1)
    cases.append(("k=1 核上限制正定", A1, diag(0, 0, 1, 0)))
    cases.append(("k=1 核上限制负定", A1, diag(0, 0, -1, 0)))
    cases.append(("k=1 核上限制为零", A1,
                  sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 0],
                             [1, 0, 0, 0], [0, 0, 0, 0]])))

    A2 = diag(1, 1, 0, 0)
    cases.append(("k=2 核上限制正定", A2, diag(0, 0, 1, 1)))
    cases.append(("k=2 核上限制负定", A2, diag(0, 0, -1, -1)))
    cases.append(("k=2 核上限制不定", A2, diag(0, 0, 1, -1)))
    cases.append(("k=2 核上限制不定（负）", A2, diag(0, 0, -1, 1)))
    cases.append(("k=2 核上限制为零", A2,
                  sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1],
                             [1, 0, 0, 0], [0, 1, 0, 0]])))
    cases.append(("k=2 核上限制亏一（M2 奇异）", A2,
                  sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 0],
                             [1, 0, 1, 0], [0, 0, 0, 0]])))

    A3 = diag(1, 0, 0, 0)
    cases.append(("k=3 核上限制正定", A3, diag(0, 1, 1, 1)))
    cases.append(("k=3 核上限制负定", A3, diag(0, -1, -1, -1)))
    cases.append(("k=3 核上限制 (2,1,0)", A3, diag(0, 1, 1, -1)))
    cases.append(("k=3 核上限制 (1,2,0)", A3, diag(0, 1, -1, -1)))
    cases.append(("k=3 核上限制亏一", A3,
                  sp.Matrix([[0, 0, 0, 1], [0, 1, 0, 0],
                             [0, 0, 1, 0], [1, 0, 0, 0]])))
    cases.append(("k=3 核上限制亏二", A3,
                  sp.Matrix([[0, 0, 0, 1], [0, 1, 0, 0],
                             [0, 0, 0, 0], [1, 0, 0, 0]])))
    return cases


def run():
    return {"theorem": "奇点处穿越跃迁的完全公式",
            "cases": [check_case(n, A, B) for n, A, B in build_cases()]}


if __name__ == "__main__":
    res = run()
    (Path(__file__).resolve().parent.parent / "results" / "local_jump.json").write_text(
        json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    for c in res["cases"]:
        if c["status"] == "verified":
            print("%-28s k=%d j=%d  重数=%d  Δ=%s  |Δ|=%d  全部通过" % (
                c["name"], c["corank"], c["corank_Chat"],
                c["root_multiplicity"], c["jump"], c["jump_magnitude"]))
        else:
            print("%-28s k=%d j=%d j2=%d  %s" % (
                c["name"], c["corank"], c["corank_Chat"], c["corank_M2"], c["reason"]))
