"""二次型零等值面的完备分类判据。

判据只依赖三个量：二次部分的惯性 (p, q, r)、核方向上一次项是否为零、临界值 c0 的符号。
三者均由精确有理算术的主元证书复算，故分类结论可被独立检验。

几何判读的次序：
1. 二次部分退化到零（秩零）：零等值面是超平面、全空间或空集。
2. 有临界点（核方向上一次项为零）：零等值面是某型二次曲面与核空间的直积，
   具体型由不定部分的符号与临界值 c0 的符号共同决定。
3. 无临界点（核方向上存在一次项）：零等值面是抛物型，即抛物面（线）与若干自由方向的直积。
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from typing import Dict, List, Optional, Sequence

from .inertia import Block, Inertia, as_fraction, eliminate


@dataclass
class Quadric:
    """分类结果。"""

    dimension: int
    inertia: Inertia
    kind: str
    kind_en: str
    has_critical_point: bool
    critical_value: Optional[Fraction]
    nullity: int
    infinite_points: str
    infinite_points_en: str
    blocks: List[Block] = field(default_factory=list)
    notes: str = ""

    def as_dict(self) -> Dict:
        return {
            "dimension": self.dimension,
            "inertia": self.inertia.as_tuple(),
            "rank": self.inertia.rank,
            "nullity": self.nullity,
            "kind": self.kind,
            "kind_en": self.kind_en,
            "has_critical_point": self.has_critical_point,
            "critical_value": None if self.critical_value is None else str(self.critical_value),
            "infinite_points": self.infinite_points,
            "infinite_points_en": self.infinite_points_en,
            "notes": self.notes,
        }


def infinite_behaviour(inertia: Inertia) -> tuple:
    """无穷远线与零等值面的交点情形。

    三类情形不可混同：
    1. 二次部分为零时，整条无穷远线都在零等值面内；
    2. 二次部分定号（正定或负定）时，无穷远线上无实交点，其射影交点是两个相异的复共轭点；
    3. 二次部分半定且亏秩时，射影交点是一个二重无穷远点（抛物型所对应者）；
    4. 二次部分不定时，交点为两个相异实无穷远点。
    """
    n = inertia.p + inertia.q + inertia.r
    if inertia.rank == 0:
        return ("整条无穷远线（退化）", "the whole line at infinity (degenerate)")
    if inertia.p == n or inertia.q == n:
        return ("无实交点（射影交点为两个相异复点）",
                "no real intersection (two distinct complex points)")
    if inertia.p == 0 or inertia.q == 0:
        return ("一个二重无穷远点", "one double point at infinity")
    return ("两个相异实无穷远点", "two distinct real points at infinity")


def _cylinder_name(base: str, base_en: str) -> tuple:
    table = {
        "椭球面": ("椭圆柱面", "an elliptic cylinder"),
        "单叶双曲面": ("单叶双曲柱面", "a one-sheeted hyperbolic cylinder"),
        "双叶双曲面": ("双叶双曲柱面", "a two-sheeted hyperbolic cylinder"),
        "锥面": ("锥柱面", "a cylinder over a cone"),
    }
    return table.get(base, (base + "的柱面推广", "a cylinder over " + base_en))


def _plane_name(base: str, nullity: int, sign_k: int, is_circle: bool) -> tuple:
    """二元情形的惯用名。"""
    if base == "椭球面":
        if nullity == 0:
            return ("圆" if is_circle else "椭圆"), ("a circle" if is_circle else "an ellipse")
        if sign_k > 0:
            return "两条平行直线", "two parallel lines"
        if sign_k == 0:
            return "一条直线（重直线）", "a single (double) line"
        return "空集", "the empty set"
    table = {
        "单叶双曲面": ("双曲线", "a hyperbola"),
        "双叶双曲面": ("双曲线", "a hyperbola"),
        "锥面": ("两条相交直线", "two intersecting lines"),
        "抛物面": ("抛物线", "a parabola"),
        "超平面": ("直线", "a straight line"),
        "全空间": ("全平面", "the whole plane"),
        "空集": ("空集", "the empty set"),
    }
    if base == "退化到一点":
        if nullity == 0:
            return "一点", "a single point"
        return "一条直线（重直线）", "a single (double) line"
    return table.get(base, (base, base))


def _is_circle(A) -> bool:
    """二次部分为 λI 时，平面情形的零等值面是圆。"""
    if len(A) != 2:
        return False
    a, b = as_fraction(A[0][0]), as_fraction(A[0][1])
    c = as_fraction(A[1][1])
    return b == 0 and a == c and a != 0


def classify_from_matrix(A, b, c=0, notes: str = "") -> Quadric:
    """由二次型矩阵 A、一次项 b、常数 c 判定零等值面类型。"""
    n = len(A)
    red = eliminate(A, b, c)
    inertia = red.inertia
    rank = inertia.rank
    nullity = inertia.nullity
    has_cp = not red.null_b
    c0 = red.critical_value
    inf, inf_en = infinite_behaviour(inertia)

    # 一、秩零
    if rank == 0:
        if not has_cp:
            base, base_en = "超平面", "an affine hyperplane"
        elif c0 == 0:
            base, base_en = "全空间", "the whole space"
        else:
            base, base_en = "空集", "the empty set"
        kind, kind_en = (base, base_en)
        if n == 2:
            kind, kind_en = _plane_name(base, nullity, 0, False)
        return Quadric(n, inertia, kind, kind_en, has_cp, c0, nullity, inf, inf_en, red.blocks, notes)

    # 二、无临界点：抛物型
    if not has_cp:
        if rank == 1:
            base, base_en = ("抛物面", "a paraboloid") if nullity == 1 else ("抛物柱面", "a parabolic cylinder")
        elif inertia.q == 0 or inertia.p == 0:
            base, base_en = "椭圆型抛物面", "an elliptic paraboloid"
        else:
            base, base_en = "双曲型抛物面", "a hyperbolic paraboloid"
        kind, kind_en = base, base_en
        if n == 2:
            kind, kind_en = _plane_name(base, nullity, 0, False)
        return Quadric(n, inertia, kind, kind_en, has_cp, c0, nullity, inf, inf_en, red.blocks, notes)

    # 三、有临界点：配方后化为 sum(pos) - sum(neg) = k
    assert c0 is not None
    k = -c0
    sign_k = 0 if k == 0 else (1 if k > 0 else -1)
    p, q = inertia.p, inertia.q

    if q == 0:  # 正定
        if sign_k > 0:
            base, base_en = "椭球面", "an ellipsoid"
        elif sign_k == 0:
            base, base_en = "退化到一点", "a single point"
        else:
            base, base_en = "空集", "the empty set"
    elif p == 0:  # 负定
        if sign_k < 0:
            base, base_en = "椭球面", "an ellipsoid"
        elif sign_k == 0:
            base, base_en = "退化到一点", "a single point"
        else:
            base, base_en = "空集", "the empty set"
    else:  # 不定
        if sign_k > 0:
            base, base_en = "单叶双曲面", "a one-sheeted hyperboloid"
        elif sign_k < 0:
            base, base_en = "双叶双曲面", "a two-sheeted hyperboloid"
        else:
            base, base_en = "锥面", "a cone"

    kind, kind_en = base, base_en
    if base not in ("空集", "退化到一点") and nullity > 0:
        kind, kind_en = _cylinder_name(base, base_en)

    if n == 2:
        kind, kind_en = _plane_name(base, nullity, sign_k, _is_circle(A))

    return Quadric(n, inertia, kind, kind_en, has_cp, c0, nullity, inf, inf_en, red.blocks, notes)


def coefficients_to_matrix(coeffs: Sequence[Fraction]):
    """二元方程 Ax^2 + Bxy + Cy^2 + Dx + Ey + F = 0 转 (A矩阵, b, c)。"""
    A, B, C, D, E, F = [Fraction(v) for v in coeffs]
    M = [[A, B / 2], [B / 2, C]]
    b = [D / 2, E / 2]
    return M, b, F


def classify(coeffs: Sequence[Fraction], notes: str = "") -> Quadric:
    """二元情形入口，系数顺序 (A, B, C, D, E, F)。"""
    M, b, c = coefficients_to_matrix(coeffs)
    return classify_from_matrix(M, b, c, notes)
