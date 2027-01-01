"""二次型零等值面的分类判据：精确有理算术的惯性证书与完备分类。

设计原则：
1. 惯性签名用精确有理算术（fractions.Fraction）计算，避免浮点阈值带来的误判。
2. 分类判据只依赖惯性、临界值与核空间三个量，全部可由证书复算。
3. 证书由主元序列构成，第三方可独立重放并复算。
"""
from .inertia import Inertia, Block, eliminate, inertia_of
from .classify import Quadric, classify, classify_from_matrix
from .canonical import standard_form, focus_directrix

__all__ = [
    "Inertia", "Block", "eliminate", "inertia_of",
    "Quadric", "classify", "classify_from_matrix",
    "standard_form", "focus_directrix",
]
