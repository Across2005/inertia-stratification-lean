"""独立实现交叉验证。

三方对照：
1. 本包的有理算术惯性（精确，合同消去）；
2. sympy 的特征多项式配合 Sturm 计数，得到正负零特征值个数（独立方法，精确有理数）；
3. scipy 的对称特征值分解（浮点，仅作旁证，样本取条件良好的随机矩阵）。

同时对每个样本重放证书，确认主元序列可被独立复算。
结果写入 results.json，供写作侧直接引用。
"""
from __future__ import annotations

import json
import random
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

from quadric_classify.certificate import verify
from quadric_classify.inertia import eliminate

SAMPLES = 400
SEED = 20261203


def random_symmetric(rng, n):
    """生成对称矩阵：只随机上三角，再镜像到下三角。"""
    upper = [[int(rng.randint(-6, 6)) for _ in range(n)] for _ in range(n)]
    return [[Fraction(upper[i][j] if i <= j else upper[j][i]) for j in range(n)] for i in range(n)]


def sturm_inertia(A):
    """用特征多项式的实根列举得到惯性：正根数、负根数、零根数（均计重数）。

    对称矩阵的全部特征值为实数。real_roots 返回带重数的实根，
    按符号累加即得精确的符号分布；相比 Sturm 计数，它不会把重根折算成单根。
    """
    M = sp.Matrix([[int(v) for v in row] for row in A])
    lam = sp.Symbol("x")
    poly = sp.Poly(M.charpoly(lam).as_expr(), lam, domain=sp.ZZ)
    roots = poly.real_roots()
    pos = sum(1 for r in roots if r > 0)
    neg = sum(1 for r in roots if r < 0)
    zero = sum(1 for r in roots if r == 0)
    return (int(pos), int(neg), int(zero))


def scipy_inertia(A):
    """浮点旁证：只用于条件良好的样本（无接近零的特征值）。"""
    M = np.array([[float(v) for v in row] for row in A], dtype=float)
    vals = np.linalg.eigvalsh(M)
    scale = max(1.0, float(np.abs(vals).max()))
    if np.abs(vals).min() < 1e-6 * scale:
        return None
    p = int((vals > 0).sum())
    q = int((vals < 0).sum())
    return (p, q, len(vals) - p - q)


def main():
    rng = random.Random(SEED)
    mismatches = []
    checked = 0
    cert_failures = []
    for _ in range(SAMPLES):
        n = rng.choice([2, 3, 4, 5, 6])
        A = random_symmetric(rng, n)
        red = eliminate(A)
        rep = verify(A, red.blocks, red.inertia)
        if not rep["ok"]:
            cert_failures.append({"matrix": [[str(v) for v in row] for row in A], "problems": rep["problems"]})
        ref = sturm_inertia(A)
        checked += 1
        if ref != red.inertia.as_tuple():
            mismatches.append({
                "matrix": [[str(v) for v in row] for row in A],
                "ours": red.inertia.as_tuple(),
                "sturm_reference": ref,
            })
    sc = []
    sc_compared = 0
    for _ in range(300):
        n = rng.choice([2, 3, 4, 5])
        A = random_symmetric(rng, n)
        red = eliminate(A)
        ref = scipy_inertia(A)
        if ref is None:
            continue
        sc_compared += 1
        if ref != red.inertia.as_tuple():
            sc.append({"matrix": [[str(v) for v in row] for row in A],
                       "ours": red.inertia.as_tuple(), "scipy": ref})
    out = {
        "samples": SAMPLES,
        "sturm_compared": checked,
        "mismatches": len(mismatches),
        "mismatch_detail": mismatches[:10],
        "certificate_failures": len(cert_failures),
        "certificate_failure_detail": cert_failures[:5],
        "scipy_side_check_samples": sc_compared,
        "scipy_side_mismatches": len(sc),
        "scipy_side_detail": sc[:5],
        "seed": SEED,
    }
    (Path(__file__).resolve().parent.parent / "results" / "cross_validate.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in out.items() if not k.endswith("detail")}, ensure_ascii=False))
    return 0 if (out["mismatches"] == 0 and out["certificate_failures"] == 0 and out["scipy_side_mismatches"] == 0) else 1


if __name__ == "__main__":
    raise SystemExit(main())
