"""网判别式曲线在亏秩 k 实点处的局部首项、核上限制束与扇区惯性。

设 W 是由三个实对称矩阵张成的网，[A*] 是判别式曲线 Delta_W 上的实点，
亏秩 k，K 为 A* 的核，AP 为 A* 在 K 的正交补上的限制（可逆）。
本模块给出并核验三件事：

1. 局部首项：det(A* + tB) = t^k det(AP) det(B|_K) + O(t^{k+1})，
   因而在射影图 A = A* + x B1 + y B2 中，Delta_W 在 [A*] 处的局部方程首项为
   q_k(x,y) = det((x B1 + y B2)|_K)，是二元 k 次齐次型。
2. 扇区惯性：t>0 充分小且 B|_K 非奇异时，
   in(A* + tB) = in(AP) 直和 in(B|_K)。
3. k=2 时的局部型：q_2 = a x^2 + b xy + c y^2 的判别式 D = b^2 - 4ac 决定
   D>0 普通实节点、D<0 孤立实点、D=0 切触或更高重数；q_2 不可能正定。

全部计算在 sympy 的有理数域上完成，惯性由内核 quadric_classify.inertia 的
主元消去给出，不使用浮点。
"""

from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path

import sympy as sp

try:  # quadric_classify package on sys.path (verify/modules)
    from quadric_classify.inertia import inertia_of
except ImportError:  # running singularity_local.py directly from verify/modules
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from quadric_classify.inertia import inertia_of

X, Y, T = sp.symbols("x y t")


def _rat(v):
    if isinstance(v, Fraction):
        return sp.Rational(v.numerator, v.denominator)
    return sp.Rational(v)


def to_sym(M):
    """把嵌套序列（int / Fraction / sympy 有理数）转为 sympy 矩阵。"""
    return sp.Matrix([[_rat(M[i][j]) for j in range(len(M[i]))] for i in range(len(M))])


def to_frac_matrix(M):
    """把 sympy 有理矩阵转为内核接受的 Fraction 嵌套列表。"""
    out = []
    for i in range(M.rows):
        row = []
        for j in range(M.cols):
            r = sp.Rational(M[i, j])
            row.append(Fraction(int(r.p), int(r.q)))
        out.append(row)
    return out


def inertia_sym(M):
    """由内核主元消去给出 sympy 有理矩阵的惯性三元组。"""
    return inertia_of(to_frac_matrix(M)).as_tuple()


def kernel_matrix(A):
    """列向量张成 A 的核。"""
    ns = A.nullspace()
    if not ns:
        return sp.zeros(A.rows, 0)
    return sp.Matrix.hstack(*ns)


def complement_matrix(A):
    """列向量张成 A 的核的正交补（对称矩阵时即 A 的行空间）。"""
    rs = A.rowspace()
    if not rs:
        return sp.zeros(A.cols, 0)
    return sp.Matrix.hstack(*[r.T for r in rs])


def restricted(M, K):
    """双线性型 M 限制到子空间 K（K 的列向量为基）上的矩阵。"""
    return K.T * M * K


def local_leading_form(Astar, B1, B2):
    """返回 (det(A* + x B1 + y B2) 的最低次齐次部分, 该次数)。"""
    F = sp.expand((Astar + X * B1 + Y * B2).det())
    poly = sp.Poly(F, X, Y, domain="QQ")
    monoms = poly.monoms()
    coeffs = poly.coeffs()
    degs = [m[0] + m[1] for m in monoms]
    d = min(degs)
    terms = [c * X ** m[0] * Y ** m[1] for m, c in zip(monoms, coeffs) if m[0] + m[1] == d]
    return sp.expand(sum(terms)), d


def normalized_complement_determinant(Astar):
    """A* 在核的正交补上的限制的行列式，与所取基无关。

    取 Q = [P | K]，则 det(A* + tB) = det(Q)^{-2} det(Q^T A* Q + t Q^T B Q)，
    而 Q^T A* Q = [[P^T A* P, 0], [0, 0]]，故首项系数为
    det(Q)^{-2} det(P^T A* P) det(K^T B K)。
    """
    K = kernel_matrix(Astar)
    P = complement_matrix(Astar)
    Q = sp.Matrix.hstack(P, K)
    return sp.Rational((P.T * Astar * P).det(), Q.det() ** 2)


def predicted_form(Astar, B1, B2):
    """由公式给出的局部首项：det(AP) 乘 det((x B1 + y B2)|_K)。"""
    K = kernel_matrix(Astar)
    eps = normalized_complement_determinant(Astar)
    M = restricted(X * B1 + Y * B2, K)
    return sp.expand(eps * M.det())


def corank(Astar):
    return Astar.cols - Astar.rank()


def kernel_restriction(Astar, B):
    """B 限制到 A* 的核上的矩阵。"""
    return restricted(B, kernel_matrix(Astar))


def predicted_inertia(Astar, B):
    """in(AP) 直和 in(B|_K)。"""
    K = kernel_matrix(Astar)
    P = complement_matrix(Astar)
    pa, qa, ra = inertia_sym(P.T * Astar * P)
    pb, qb, rb = inertia_sym(restricted(B, K))
    return (pa + pb, qa + qb, ra + rb)


def actual_inertia(Astar, B, t):
    """A* + t B 的惯性（t 为有理数）。"""
    return inertia_sym(Astar + sp.Rational(t) * B)


def quadratic_coeffs(q):
    """把二元二次型 q 读成 (a, b, c)，q = a x^2 + b xy + c y^2。"""
    poly = sp.Poly(sp.expand(q), X, Y, domain="QQ")
    a = sp.Rational(poly.coeff_monomial(X ** 2))
    b = sp.Rational(poly.coeff_monomial(X * Y))
    c = sp.Rational(poly.coeff_monomial(Y ** 2))
    return a, b, c


def discriminant_of_q(q):
    a, b, c = quadratic_coeffs(q)
    return sp.Rational(b ** 2 - 4 * a * c)


def discriminant_formula(C1, C2):
    """det(C1)^2 乘 (tr(C1^{-1}C2)^2 - 4 det(C1^{-1}C2))，C1 非奇异。"""
    M = C1.inv() * C2
    return sp.Rational(C1.det() ** 2 * (M.trace() ** 2 - 4 * M.det()))


def local_type(q):
    """由 D 的符号给出局部型名称。"""
    D = discriminant_of_q(q)
    if D > 0:
        return "node"
    if D < 0:
        return "acnode"
    return "tangent_or_higher"


def pencil_has_real_singular_member(C1, C2):
    """限制束 x C1 + y C2 是否有实奇异成员（det(C1 + t C2) 是否有实根）。"""
    g = sp.Poly(sp.expand((C1 + T * C2).det()), T, domain="QQ")
    if g.degree() <= 0:
        return False
    return len(g.real_roots()) > 0


def random_symmetric(rng, n, lo=-3, hi=3):
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            v = rng.randint(lo, hi)
            M[i][j] = v
            M[j][i] = v
    return to_sym(M)


def block_symmetric(C, filler):
    """把 k 阶对称块 C 放到 n 阶对称矩阵的右下角，其余位置取 filler(i, j)。

    用于由核上的限制 C 构造一个整体对称矩阵 B，使 B|_K 合同于 C。
    """
    k = C.rows
    n = len(filler)
    M = [[sp.Rational(filler[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i, n):
            M[j][i] = M[i][j]
    off = n - k
    for i in range(k):
        for j in range(k):
            M[off + i][off + j] = sp.Rational(C[i, j])
    for i in range(n):
        for j in range(i, n):
            M[j][i] = M[i][j]
    return sp.Matrix(M)
