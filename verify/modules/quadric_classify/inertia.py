"""对称矩阵的惯性签名与主元证书（精确有理数算术）。

实现方式：显式合同变换。每一主元步构造一个有理矩阵 E，使新的矩阵为 E^T M E，
全部运算在 fractions.Fraction 上完成，故不存在浮点阈值的误判。

主元只取两类：
- 一阶主元 d = M[i][i] != 0，E 的第 i 行按 E[i][k] = -M[i][k] / d（k > i）改写，
  该步把矩阵化为 [[d, 0], [0, S - v v^T / d]]，d 的符号即该步贡献；
- 二阶主元 P = [[0, a], [a, c]]，a != 0，
  E 的第 i、i+1 行按 E[i:i+2, i+2:] = -P^{-1} B^T 改写，
  该步把矩阵化为 [[P, 0], [0, S - B P^{-1} B^T]]，P 的行列式为 -a^2 < 0，贡献一正一负。

合同变换保持惯性，逐步累加符号即得惯性三元组 (p, q, r)。
线性项同步作 Schur 补更新：消去结束后，核方向上一次项是否为零决定有无临界点，
临界值 c0 = c - b^T A^+ b 由配方常数精确给出。

约定二次型写作 q(x) = x^T A x + 2 b^T x + c。
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from typing import List, Optional, Sequence, Tuple


@dataclass(frozen=True)
class Inertia:
    """惯性三元组：p 正惯性指数，q 负惯性指数，r 零惯性指数。"""

    p: int
    q: int
    r: int

    @property
    def rank(self) -> int:
        return self.p + self.q

    @property
    def nullity(self) -> int:
        return self.r

    @property
    def signature(self) -> int:
        return self.p - self.q

    def as_tuple(self) -> Tuple[int, int, int]:
        return (self.p, self.q, self.r)


@dataclass(frozen=True)
class Block:
    """主元块。kind 取 'pivot1' 或 'pivot2'；value 是 1x1 主元值
    或 2x2 的交叉项 a；signs 是该块贡献的符号。"""

    kind: str
    index: int
    value: Fraction
    signs: Tuple[int, ...]


@dataclass
class Reduction:
    """消去结果，含证书与化简后的分块数据。"""

    inertia: Inertia
    blocks: List[Block]
    diag: List[Tuple[Fraction, Fraction]] = field(default_factory=list)
    pairs: List[Tuple[List[List[Fraction]], List[Fraction]]] = field(
        default_factory=list
    )
    null_b: List[Fraction] = field(default_factory=list)
    critical_value: Optional[Fraction] = None


def as_fraction(x) -> Fraction:
    """把输入转为精确有理数。

    浮点输入只在「其二进制值与十进制表示相同」时接受（例如 0.5、-2.0），
    否则报错：0.1 之类的浮点其二进制值并不等于 1/10，静默近似会破坏精确性主张。
    """
    if isinstance(x, Fraction):
        return x
    if isinstance(x, bool):
        raise ValueError("布尔值不能作为有理数输入")
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, float):
        if x != x or x in (float("inf"), float("-inf")):
            raise ValueError("浮点输入为 NaN 或无穷，不能精确转换")
        exact = Fraction(x)
        decimal = Fraction(str(x))
        if exact != decimal:
            raise ValueError(
                "浮点输入 %r 无法精确转为有理数"
                "（其二进制值与十进制表示不同），请传入 int 或 Fraction" % x
            )
        return exact
    if isinstance(x, str):
        text = x.strip()
        if not text:
            raise ValueError("空字符串不能转为有理数")
        try:
            return Fraction(text)
        except Exception:
            raise ValueError("字符串 %r 不是有理数，请形如 3 或 -5/7" % x)
    fr = Fraction(x).limit_denominator(10 ** 12)
    if abs(float(fr) - float(x)) > 1e-9:
        raise ValueError("输入无法精确转为有理数，请传入 int 或 Fraction")
    return fr


def _check_symmetric(A: Sequence[Sequence]) -> None:
    n = len(A)
    for i in range(n):
        if len(A[i]) != n:
            raise ValueError("矩阵必须方阵")
        for j in range(n):
            if as_fraction(A[i][j]) != as_fraction(A[j][i]):
                raise ValueError("矩阵必须对称")


def _swap(M, bb, i, j):
    """同时交换矩阵的第 i、j 行与第 i、j 列，以及线性项的两个分量。"""
    if i == j:
        return
    M[i], M[j] = M[j], M[i]
    for row in M:
        row[i], row[j] = row[j], row[i]
    bb[i], bb[j] = bb[j], bb[i]


def _matmul(X, Y):
    n = len(X)
    m = len(Y)
    k = len(Y[0])
    return [
        [sum(X[i][t] * Y[t][j] for t in range(k)) for j in range(m)]
        for i in range(n)
    ]


def _transpose(X):
    return [list(col) for col in zip(*X)]


def eliminate(A: Sequence[Sequence], b: Optional[Sequence] = None, c=0) -> Reduction:
    """合同消去，返回惯性、证书、分块数据与临界值。"""
    n = len(A)
    _check_symmetric(A)
    M = [[as_fraction(A[i][j]) for j in range(n)] for i in range(n)]
    bb = [as_fraction(v) for v in (b if b is not None else [0] * n)]
    const = as_fraction(c)

    blocks: List[Block] = []
    diag: List[Tuple[Fraction, Fraction]] = []
    pairs: List[Tuple[List[List[Fraction]], List[Fraction]]] = []
    null_b: List[Fraction] = []
    p = q = r = 0

    i = 0
    while i < n:
        if M[i][i] != 0:
            d = M[i][i]
            b1 = bb[i]
            blocks.append(Block("pivot1", i, d, (1 if d > 0 else -1,)))
            diag.append((d, b1))
            if d > 0:
                p += 1
            else:
                q += 1
            # E 的第 i 行改写：E[i][k] = -M[i][k] / d
            E = [[Fraction(0)] * n for _ in range(n)]
            for t in range(n):
                E[t][t] = Fraction(1)
            for k in range(i + 1, n):
                E[i][k] = -M[i][k] / d
            M = _matmul(_matmul(_transpose(E), M), E)
            # 线性项同步：b_new = E^T b
            bb = [sum(E[t][u] * bb[t] for t in range(n)) for u in range(n)]
            i += 1
            continue

        k = None
        for cand in range(i + 1, n):
            if M[i][cand] != 0:
                k = cand
                break
        if k is None:
            blocks.append(Block("pivot1", i, Fraction(0), (0,)))
            if bb[i] != 0:
                null_b.append(bb[i])
            r += 1
            i += 1
            continue

        _swap(M, bb, i, k)
        if k != i + 1:
            _swap(M, bb, i + 1, k)

        a = M[i][i + 1]
        c00 = M[i + 1][i + 1]
        b0, b1v = bb[i], bb[i + 1]
        blocks.append(Block("pivot2", i, a, (1, -1)))
        p += 1
        q += 1
        P = [[Fraction(0), a], [a, c00]]
        det = -a * a
        Pinv = [[c00 / det, -a / det], [-a / det, Fraction(0) / det]]
        pairs.append(([row[:] for row in P], [b0, b1v]))

        # E 的第 i、i+1 行改写：E[i:i+2, i+2:] = -P^{-1} B^T，其中 B^T = M[i:i+2, i+2:]
        E = [[Fraction(0)] * n for _ in range(n)]
        for t in range(n):
            E[t][t] = Fraction(1)
        Bt = [[M[i + r][i + 2 + c2] for c2 in range(n - i - 2)] for r in range(2)]
        for rr in range(2):
            for c2 in range(n - i - 2):
                E[i + rr][i + 2 + c2] = -(
                    Pinv[rr][0] * Bt[0][c2] + Pinv[rr][1] * Bt[1][c2]
                )
        M = _matmul(_matmul(_transpose(E), M), E)
        bb = [sum(E[t][u] * bb[t] for t in range(n)) for u in range(n)]
        i += 2

    inertia = Inertia(p, q, r)
    critical = None
    if not null_b:
        shift = Fraction(0)
        for d, b1 in diag:
            shift += b1 * b1 / d
        for P, b2 in pairs:
            det = P[0][0] * P[1][1] - P[0][1] * P[1][0]
            inv = [[P[1][1] / det, -P[0][1] / det], [-P[1][0] / det, P[0][0] / det]]
            shift += (
                inv[0][0] * b2[0] * b2[0]
                + (inv[0][1] + inv[1][0]) * b2[0] * b2[1]
                + inv[1][1] * b2[1] * b2[1]
            )
        critical = const - shift

    return Reduction(
        inertia=inertia,
        blocks=blocks,
        diag=diag,
        pairs=pairs,
        null_b=null_b,
        critical_value=critical,
    )


def inertia_of(A: Sequence[Sequence]) -> Inertia:
    """只求惯性签名。"""
    return eliminate(A).inertia
