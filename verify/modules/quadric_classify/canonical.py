"""标准形与焦点—准线构造。

标准形用对称特征分解给出，浮点计算，容差可调；
分类判据本身不依赖此处，惯性判定与临界值走精确有理算术。
"""
from __future__ import annotations

from fractions import Fraction
from typing import Dict, List, Optional, Sequence

import numpy as np


def standard_form(A, b, c=0, tol: float = 1e-9) -> Dict:
    """返回标准形信息：特征值、中心、配方后的方程描述。"""
    Aa = np.array([[float(v) for v in row] for row in A], dtype=float)
    bb = np.array([float(v) for v in b], dtype=float)
    n = Aa.shape[0]
    vals, vecs = np.linalg.eigh(Aa)
    # 中心：A x0 = -b 在值域上的最小范数解
    x0, *_ = np.linalg.lstsq(Aa, -bb, rcond=None)
    const = float(c) - float(bb @ x0)
    # 方程化为 sum vals_i * (v_i^T (x - x0))^2 = -const
    terms = []
    for lam, v in zip(vals, vecs.T):
        if abs(lam) > tol:
            terms.append((float(lam), [float(t) for t in v]))
    return {
        "eigenvalues": [float(v) for v in vals],
        "center": [float(t) for t in x0],
        "constant_after_shift": const,
        "right_hand_side": -const,
        "terms": terms,
        "dimension": n,
    }


def focus_directrix(kind: str, a: float, b: float = 0.0) -> Dict:
    """由标准形参数给出焦点与准线。

    椭圆：x^2/a^2 + y^2/b^2 = 1（a > b）；双曲线：x^2/a^2 - y^2/b^2 = 1；抛物线：y^2 = 4 a x。
    """
    if kind in ("椭圆", "圆"):
        c = (a * a - b * b) ** 0.5
        return {"foci": [[c, 0.0], [-c, 0.0]], "directrices": [a * a / c, -a * a / c], "eccentricity": c / a}
    if kind == "双曲线":
        c = (a * a + b * b) ** 0.5
        return {"foci": [[c, 0.0], [-c, 0.0]], "directrices": [a * a / c, -a * a / c], "eccentricity": c / a}
    if kind == "抛物线":
        return {"foci": [[a, 0.0]], "directrices": [-a], "eccentricity": 1.0}
    raise ValueError("未知曲线类型：" + kind)
