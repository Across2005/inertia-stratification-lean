"""主元证书的独立复算。

复算与生成完全解耦：只依据证书里的主元序列重放一遍合同变换，逐步核对记录的主元值，
再累加符号得到惯性。第三方拿到 (矩阵, 证书) 即可自行验证，不必信任生成方的分类结论。

重放规则与生成端一致：一阶主元按行改写合同矩阵，二阶主元按主元行改写合同矩阵。
"""
from __future__ import annotations

from fractions import Fraction
from typing import List, Sequence

from .inertia import Block, Inertia, as_fraction


def _swap(M, i, j):
    if i == j:
        return
    M[i], M[j] = M[j], M[i]
    for row in M:
        row[i], row[j] = row[j], row[i]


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


def replay(A: Sequence[Sequence], blocks: Sequence[Block]) -> List[str]:
    """重放合同变换，核对每个记录的主元值。返回问题列表，空列表表示通过。"""
    problems: List[str] = []
    n = len(A)
    M = [[as_fraction(A[i][j]) for j in range(n)] for i in range(n)]
    i = 0
    for blk in blocks:
        if blk.kind == "pivot1":
            if i >= n:
                problems.append("主元序列越界")
                break
            if M[i][i] != blk.value:
                problems.append(f"第 {i} 步主元值不符：记录 {blk.value}，重算 {M[i][i]}")
            d = M[i][i]
            if d == 0:
                i += 1
                continue
            E = [[Fraction(0)] * n for _ in range(n)]
            for t in range(n):
                E[t][t] = Fraction(1)
            for k in range(i + 1, n):
                E[i][k] = -M[i][k] / d
            M = _matmul(_matmul(_transpose(E), M), E)
            i += 1
        elif blk.kind == "pivot2":
            if i + 1 >= n:
                problems.append("二阶主元越界")
                break
            k = None
            for cand in range(i + 1, n):
                if M[i][cand] != 0:
                    k = cand
                    break
            if k is None:
                problems.append(f"第 {i} 步找不到非零耦合项")
                break
            _swap(M, i, k)
            if k != i + 1:
                _swap(M, i + 1, k)
            a = M[i][i + 1]
            if a != blk.value:
                problems.append(f"第 {i} 步交叉项不符：记录 {blk.value}，重算 {a}")
            if a == 0:
                problems.append(f"第 {i} 步交叉项为零，无法复算")
                break
            c00 = M[i + 1][i + 1]
            det = -a * a
            Pinv = [[c00 / det, -a / det], [-a / det, Fraction(0) / det]]
            Bt = [[M[i + rr][i + 2 + c2] for c2 in range(n - i - 2)] for rr in range(2)]
            E = [[Fraction(0)] * n for _ in range(n)]
            for t in range(n):
                E[t][t] = Fraction(1)
            for rr in range(2):
                for c2 in range(n - i - 2):
                    E[i + rr][i + 2 + c2] = -(
                        Pinv[rr][0] * Bt[0][c2] + Pinv[rr][1] * Bt[1][c2]
                    )
            M = _matmul(_matmul(_transpose(E), M), E)
            i += 2
        else:
            problems.append(f"未知主元类型 {blk.kind}")
            break
    return problems


def _swap_full(M, bb, i, j):
    """同时交换矩阵的第 i、j 行与第 i、j 列，以及线性项的两个分量。"""
    if i == j:
        return
    M[i], M[j] = M[j], M[i]
    for row in M:
        row[i], row[j] = row[j], row[i]
    bb[i], bb[j] = bb[j], bb[i]


def replay_full(A: Sequence[Sequence], blocks: Sequence[Block], b=None, c=0):
    """重放合同变换并同时跟踪线性项与常数项。

    返回 (problems, null_b, critical_value)：
    - null_b 为核方向上一次项的非零分量列表（与生成端同口径）；
    - critical_value 为配方后的常数项；存在核方向一次项时为 None。
    """
    problems: List[str] = []
    n = len(A)
    M = [[as_fraction(A[i][j]) for j in range(n)] for i in range(n)]
    bb = [as_fraction(v) for v in (b if b is not None else [0] * n)]
    const = as_fraction(c)
    diag = []
    pairs = []
    null_b = []
    i = 0
    for blk in blocks:
        if blk.kind == "pivot1":
            if i >= n:
                problems.append("主元序列越界")
                break
            if M[i][i] != blk.value:
                problems.append(f"第 {i} 步主元值不符：记录 {blk.value}，重算 {M[i][i]}")
            d = M[i][i]
            if d == 0:
                if bb[i] != 0:
                    null_b.append(bb[i])
                i += 1
                continue
            b1 = bb[i]
            diag.append((d, b1))
            E = [[Fraction(0)] * n for _ in range(n)]
            for t in range(n):
                E[t][t] = Fraction(1)
            for k in range(i + 1, n):
                E[i][k] = -M[i][k] / d
            M = _matmul(_matmul(_transpose(E), M), E)
            bb = [sum(E[t][u] * bb[t] for t in range(n)) for u in range(n)]
            i += 1
        elif blk.kind == "pivot2":
            if i + 1 >= n:
                problems.append("二阶主元越界")
                break
            k = None
            for cand in range(i + 1, n):
                if M[i][cand] != 0:
                    k = cand
                    break
            if k is None:
                problems.append(f"第 {i} 步找不到非零耦合项")
                break
            _swap_full(M, bb, i, k)
            if k != i + 1:
                _swap_full(M, bb, i + 1, k)
            a = M[i][i + 1]
            if a != blk.value:
                problems.append(f"第 {i} 步交叉项不符：记录 {blk.value}，重算 {a}")
            if a == 0:
                problems.append(f"第 {i} 步交叉项为零，无法复算")
                break
            c00 = M[i + 1][i + 1]
            det = -a * a
            Pinv = [[c00 / det, -a / det], [-a / det, Fraction(0) / det]]
            b0, b1v = bb[i], bb[i + 1]
            pairs.append(([[Fraction(0), a], [a, c00]], [b0, b1v]))
            Bt = [[M[i + r][i + 2 + c2] for c2 in range(n - i - 2)] for r in range(2)]
            E = [[Fraction(0)] * n for _ in range(n)]
            for t in range(n):
                E[t][t] = Fraction(1)
            for rr in range(2):
                for c2 in range(n - i - 2):
                    E[i + rr][i + 2 + c2] = -(
                        Pinv[rr][0] * Bt[0][c2] + Pinv[rr][1] * Bt[1][c2]
                    )
            M = _matmul(_matmul(_transpose(E), M), E)
            bb = [sum(E[t][u] * bb[t] for t in range(n)) for u in range(n)]
            i += 2
        else:
            problems.append(f"未知主元类型 {blk.kind}")
            break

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
    return problems, null_b, critical


def signs_of(blocks: Sequence[Block]) -> Inertia:
    """仅由证书累加符号，得到惯性三元组。"""
    p = q = r = 0
    for blk in blocks:
        for s in blk.signs:
            if s > 0:
                p += 1
            elif s < 0:
                q += 1
            else:
                r += 1
    return Inertia(p, q, r)


def verify(
    A: Sequence[Sequence],
    blocks: Sequence[Block],
    claimed: Inertia,
    b=None,
    c=0,
    claimed_null_b=None,
    claimed_critical=None,
) -> dict:
    """核验证书：重放一致性、符号累加、与声称惯性比对。

    给定线性项 b 与常数项 c 时，额外重放线性项与常数项，并核对核方向一次项
    （claimed_null_b）与临界值（claimed_critical）。不给 b 时只核验惯性，
    这时不得据以声称类型声明已被核验。
    """
    problems = replay(A, blocks)
    derived = signs_of(blocks)
    if derived != claimed:
        problems.append(f"符号累加得 {derived.as_tuple()}，声称 {claimed.as_tuple()}")
    report = {
        "ok": not problems,
        "problems": problems,
        "derived_inertia": derived.as_tuple(),
        "claimed_inertia": claimed.as_tuple(),
    }
    if b is not None:
        full_problems, null_b, critical = replay_full(A, blocks, b, c)
        problems.extend(full_problems)
        report["derived_null_b"] = [str(v) for v in null_b]
        report["derived_critical_value"] = None if critical is None else str(critical)
        if claimed_null_b is not None:
            want = [as_fraction(v) for v in claimed_null_b]
            if want != list(null_b):
                problems.append(f"核方向一次项不符：记录 {want}，重算 {list(null_b)}")
        if claimed_critical is not None:
            want_c = as_fraction(claimed_critical)
            if critical is None or want_c != critical:
                problems.append(f"临界值不符：记录 {want_c}，重算 {critical}")
        report["ok"] = not problems
    return report
