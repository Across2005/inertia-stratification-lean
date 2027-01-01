"""完全交亏格的第一条路径：由 Hilbert 级数读出次数与算术亏格。

对象：k 个二次超曲面在 P^(k+1) 中的完全交（一条曲线）。其 Hilbert 级数为
    (1 - t^2)^k / (1 - t)^(k+2)，
系数 h(n) 在 n 充分大时是 n 的线性多项式 d*n + (1 - g)，其中 d 为曲线次数，g 为算术亏格。

本模块只做整数与有理数的精确运算，不含浮点量。

用法：python genus_ci.py [k_max]，输出 JSON。
"""
from __future__ import annotations

import json
import sys
from math import comb


def hilbert_function(k: int, n: int) -> int:
    """完全交（k 个二次超曲面在 P^(k+1)）的 Hilbert 函数 h(n)。"""
    total = 0
    for j in range(0, k + 1):
        m = n - 2 * j
        if m < 0:
            continue
        sign = (-1) ** j
        total += sign * comb(k, j) * comb(m + k + 1, k + 1)
    return total


def degree_and_genus(k: int, tail: int = 6) -> dict:
    """由 Hilbert 函数在尾部的线性关系读出次数 d 与算术亏格 g。

    取 n0 与 n0+1 两点：d = h(n0+1) - h(n0)，1 - g = h(n0) - d*n0。
    """
    n0 = 2 * k + tail
    h0 = hilbert_function(k, n0)
    h1 = hilbert_function(k, n0 + 1)
    d = h1 - h0
    b = h0 - d * n0          # b = 1 - g
    g = 1 - b
    # 线性性自检：此后相邻差应恒为 d
    diffs = [hilbert_function(k, n0 + 1 + i) - hilbert_function(k, n0 + i) for i in range(4)]
    return {
        "k": k,
        "ambient": "P^%d" % (k + 1),
        "hilbert_series": "(1-t^2)^%d/(1-t)^%d" % (k, k + 2),
        "degree": d,
        "arithmetic_genus": g,
        "tail_differences": diffs,
        "linear_tail_ok": all(v == d for v in diffs),
    }


def run(k_max: int = 6) -> dict:
    rows = [degree_and_genus(k) for k in range(1, k_max + 1)]
    return {
        "method": "hilbert_series",
        "description": "h(n) = sum_j (-1)^j C(k,j) C(n-2j+k+1, k+1)；由尾部线性关系读出 d 与 g",
        "cases": rows,
    }


def main():
    k_max = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    print(json.dumps(run(k_max), ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
