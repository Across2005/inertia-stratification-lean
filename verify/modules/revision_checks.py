# -*- coding: utf-8 -*-
"""Revision configurations and Table 5 exhaustiveness checks.

Checks in exact rational arithmetic (sympy, with pivot-certificate replay and
exact interval root counts, no floating-point thresholds):

1. The sector-jump configuration of revised Theorem 6.2(ii): j = 1, inertia of
   Chat = (2,0,0), retired formula would give |dp| = 2, actual sector jump = 1
   governed by D|_{K_2} = [1].
2. The singular-M2 configuration of revised Proposition 6.8: det = -t^3,
   multiplicity 3, jump magnitude 1, m0 + d = 4 > 2k, not identically zero.
3. The nonsingular-M2 Table 5 row k = 2, j = 1, in both the reviewer's explicit
   matrix (B_{33} = 1, B_{14} = B_{41} = 1) and a coordinate relabelling.
4. All 16 (k, j, inertia of Chat) tuples listed in the ten rows of Table 5,
   each realized by an explicit rational witness matrix certified by replay and
   verified on certified root-free intervals on both sides of t = 0.
5. Symbolic proof that for k = 3 and j >= 2, M_2 is always singular (since A' has
   order 1, M = B_{21} A'^{-1} B_{12} has rank at most 1), so pairs (3,2) and (3,3)
   never occur with nonsingular M_2; together with k + j <= 4 this shows the pair
   exhaustiveness of Table 5 for k <= 3 and 0 <= j <= k.
"""
from __future__ import annotations

import sympy as sp

import local_jump as lj

T = sp.symbols("t")
EPS = sp.Rational(1, 1000)


def certified_side_inertias(A, B, eps=EPS):
    """Return (inertia at +eps, inertia at -eps) after proving the intervals
    (-eps, 0) and (0, eps) contain no root of det(A + tB) other than t = 0.

    Root counts on rational intervals are exact (Sturm sequence), and inertia
    is constant on a root-free interval by eigenvalue continuity.
    """
    p = sp.Poly(sp.expand((A + T * B).det()), T, domain=sp.QQ)
    assert p.eval(eps) != 0 and p.eval(-eps) != 0, "sample point is a root"
    assert int(p.count_roots(-eps, eps)) == 1, "extra root in (-eps, eps)"
    ip, okp = lj.certified_inertia(A + eps * B)
    im, okm = lj.certified_inertia(A - eps * B)
    assert okp and okm, "pivot certificate replay failed"
    return ip, im


def sector_jump_config():
    C1 = sp.diag(1, 0, 0)
    C2 = sp.diag(0, 1, 1)
    # Work directly in the direction-space coordinate block on K (order 3):
    # C(x,y) = x C1 + y C2 on K = R^3. At (x0,y0) = (0,1), C0 = C2 has corank 1,
    # K2 = ker C2 = span(e1), Chat = C0 on K2^perp = diag(1,1).
    C0 = C2
    D = C1  # directional derivative along the crossing parameter t of C0 + t*D
    j = 3 - C0.rank()
    K2 = lj.kernel_basis(C0)
    Pc = lj.complement_basis(C0)
    Chat = Pc.T * C0 * Pc
    DK2 = K2.T * D * K2
    assert j == 1 and DK2.rows == 1 and DK2.det() != 0
    in_Chat = lj.inertia(Chat)
    retired = in_Chat[0] - in_Chat[1]
    # certified sector inertias on t = +/- eps along C0 + t D (root count on det(C0+tD))
    p = sp.Poly(sp.expand((C0 + T * D).det()), T, domain=sp.QQ)
    assert p.eval(EPS) != 0 and p.eval(-EPS) != 0
    assert int(p.count_roots(-EPS, EPS)) == 1
    ip = lj.inertia(C0 + EPS * D)
    im = lj.inertia(C0 - EPS * D)
    dp = ip[0] - im[0]
    assert retired == 2 and abs(dp) == 1
    return {"j": j, "in_Chat": list(in_Chat), "retired_abs_dp": abs(retired),
            "sector_dp": dp, "in_plus": list(ip), "in_minus": list(im),
            "D_on_K2_det": str(DK2.det())}


def singular_m2_config():
    A = sp.diag(1, -1, 0, 1)
    B = sp.zeros(4)
    B[0, 0] = 1
    B[0, 2] = B[2, 0] = 1
    B[1, 2] = B[2, 1] = 1
    det = sp.expand((A + T * B).det())
    assert det == -T ** 3, det
    _P, _K, _Ac, _B11, _B12, _B21, C = lj.block_decomposition(A, B)
    M = _B21 * _Ac.inv() * _B12
    k = 4 - A.rank()
    j = C.rows - C.rank()  # corank within K of dimension k = 1
    assert k == 1 and C.rank() == 0 and j == 1
    K2 = lj.kernel_basis(C)
    M2 = K2.T * M * K2
    assert M2 == sp.zeros(1, 1)
    ip, im = certified_side_inertias(A, B)
    assert ip == (3, 1, 0) and im == (2, 2, 0), (ip, im)
    mult = 3
    d = abs(ip[0] - im[0])
    assert mult == 3 and d == 1 and mult + d == 4 and 2 * k == 2
    return {"det": str(det), "k": k, "j": j, "multiplicity": mult, "d": d,
            "m0_plus_d": mult + d, "two_k": 2 * k, "in_plus": list(ip), "in_minus": list(im)}


def row_2_1_configs():
    out = []
    # (a) the reviewer's explicit 1-based matrix: B_{33} = 1, B_{14} = B_{41} = 1
    A = sp.diag(1, 1, 0, 0)
    B = sp.zeros(4)
    B[2, 2] = 1
    B[0, 3] = B[3, 0] = 1
    # (b) the permutation of coordinates 3 and 4 (0-based indices 2 and 3)
    B2 = sp.zeros(4)
    B2[3, 3] = 1
    B2[0, 2] = B2[2, 0] = 1
    for label, Bmat in (("reviewer_matrix", B), ("coordinate_relabelling", B2)):
        det = sp.expand((A + T * Bmat).det())
        assert det == -T ** 3, det
        _P, _K, _Ac, _B11, _B12, _B21, C = lj.block_decomposition(A, Bmat)
        assert 2 - C.rank() == 1  # j = 1 inside k = 2
        K2 = lj.kernel_basis(C)
        Pc = lj.complement_basis(C)
        Chat = Pc.T * C * Pc
        M = _B21 * _Ac.inv() * _B12
        M2 = K2.T * M * K2
        assert M2.rows == 1 and M2.det() != 0
        in_Chat = lj.inertia(Chat)
        ip, im = certified_side_inertias(A, Bmat)
        assert ip == (3, 1, 0) and im == (2, 2, 0), (ip, im)
        d = abs(ip[0] - im[0])
        assert in_Chat in ((1, 0, 0), (0, 1, 0)) and d == 1 and 3 + d == 4 == 2 * 2
        out.append({"label": label, "det": str(det), "m0": 3, "d": d,
                    "in_Chat": list(in_Chat), "M2": [str(x) for x in M2],
                    "in_plus": list(ip), "in_minus": list(im)})
    return out


# The ten rows of Table 5 (tab:crossing), each with the set of Chat inertias
# listed in that row. Row order matches the LaTeX table.
TABLE5_ROWS = [
    (1, 0, {(1, 0, 0), (0, 1, 0)}, 1, 1),
    (1, 1, {(0, 0, 0)}, 2, 0),
    (2, 0, {(2, 0, 0), (0, 2, 0)}, 2, 2),
    (2, 0, {(1, 1, 0)}, 2, 0),
    (2, 1, {(1, 0, 0), (0, 1, 0)}, 3, 1),
    (2, 2, {(0, 0, 0)}, 4, 0),
    (3, 0, {(3, 0, 0), (0, 3, 0)}, 3, 3),
    (3, 0, {(2, 1, 0), (1, 2, 0)}, 3, 1),
    (3, 1, {(2, 0, 0), (0, 2, 0)}, 4, 2),
    (3, 1, {(1, 1, 0)}, 4, 0),
]

# One rational witness per (k, j, inertia(Chat)) tuple appearing in Table 5.
# Each A* has corank k; all are verified below, none is trusted blindly.
WITNESSES = {
    (1, 0, (1, 0, 0)): ([1, 1, 1, 0], [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1]]),
    (1, 0, (0, 1, 0)): ([1, 1, 1, 0], [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, -1]]),
    (1, 1, (0, 0, 0)): ([1, 1, 1, 0], [[0, 0, 0, 1], [0, 0, 0, 0], [0, 0, 0, 0], [1, 0, 0, 0]]),
    (2, 0, (2, 0, 0)): ([1, 1, 0, 0], [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]),
    (2, 0, (0, 2, 0)): ([1, 1, 0, 0], [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]),
    (2, 0, (1, 1, 0)): ([1, 1, 0, 0], [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, 1]]),
    (2, 1, (1, 0, 0)): ([1, 1, 0, 0], [[0, 0, 1, 0], [0, 0, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1]]),
    (2, 1, (0, 1, 0)): ([1, 1, 0, 0], [[0, 0, 0, 1], [0, 0, 0, 0], [0, 0, -1, 0], [1, 0, 0, 0]]),
    (2, 2, (0, 0, 0)): ([1, 1, 0, 0], [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]]),
    (3, 0, (3, 0, 0)): ([1, 0, 0, 0], [[0, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]),
    (3, 0, (0, 3, 0)): ([1, 0, 0, 0], [[0, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]),
    (3, 0, (2, 1, 0)): ([1, 0, 0, 0], [[0, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]),
    (3, 0, (1, 2, 0)): ([1, 0, 0, 0], [[0, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, 1]]),
    (3, 1, (2, 0, 0)): ([1, 0, 0, 0], [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]),
    (3, 1, (0, 2, 0)): ([1, 0, 0, 0], [[0, 0, 0, 1], [0, -1, 0, 0], [0, 0, -1, 0], [1, 0, 0, 0]]),
    (3, 1, (1, 1, 0)): ([1, 0, 0, 0], [[0, 0, 1, 0], [0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1]]),
}


def table5_witnesses():
    expected_keys = set()
    for k, j, chat_set, m0, d in TABLE5_ROWS:
        for chat in chat_set:
            expected_keys.add((k, j, chat))
            # verify the row's stated d against in(Chat) for each listed Chat
            assert abs(chat[0] - chat[1]) == d, (k, j, chat, d)
            assert m0 == k + j
    assert set(WITNESSES) == expected_keys
    results = []
    for key, (adiag, blist) in sorted(WITNESSES.items()):
        k_exp, j_exp, chat_exp = key
        A = sp.diag(*adiag)
        B = sp.Matrix(blist)
        assert A.is_symmetric() and B.is_symmetric()
        res = lj.check_case("Table5 " + str(key), A, B)
        assert res["status"] == "verified", res
        # additionally certify that t = +/- 1/1000 are in the two intervals adjacent to 0
        ip, im = certified_side_inertias(A, B)
        assert list(ip) == res["inertia_plus"] and list(im) == res["inertia_minus"]
        assert res["corank"] == k_exp and res["corank_Chat"] == j_exp
        assert tuple(res["in_Chat"]) == chat_exp
        results.append({"k": key[0], "j": key[1], "in_Chat": list(key[2]),
                        "m0": res["root_multiplicity"], "d": res["jump_magnitude"],
                        "certificates_replayed": True})
    assert len(results) == 16
    return results


def table5_pair_exhaustiveness():
    # Symbolic proof for k = 3: A' is 1x1 with nonzero entry a, B_{21} = u a-row,
    # M = (1/a) u u^T, so M2 = K2^T M K2 on K2 of dimension j has identically zero
    # determinant for j = 2 and j = 3.
    a = sp.symbols("a", nonzero=True)
    u = sp.symbols("u1:4")
    uvec = sp.Matrix(3, 1, list(u))
    M = uvec * uvec.T / a
    zero_dets = {}
    for j in (2, 3):
        K2 = sp.Matrix([[sp.Symbol(f"k_{i}_{c}") for c in range(j)] for i in range(3)])
        M2 = K2.T * M * K2
        d = sp.expand(M2.det())
        assert d == 0, (j, d)
        zero_dets[f"j={j}_det_M2"] = "0"
    # Every (k, j) with 1 <= k <= 3 and 0 <= j <= k that can have nonsingular M2
    # and k + j <= 4:
    admissible_pairs = set()
    for k in range(1, 4):
        for j in range(0, k + 1):
            if k == 3 and j >= 2:
                continue  # M2 singular by the rank bound above
            if k + j > 4:
                continue
            admissible_pairs.add((k, j))
    table_pairs = {(r[0], r[1]) for r in TABLE5_ROWS}
    assert table_pairs == admissible_pairs, (table_pairs, admissible_pairs)
    assert (3, 2) not in table_pairs and (3, 3) not in table_pairs
    return {"admissible_pairs": sorted(admissible_pairs),
            "symbolic_zero_determinants": zero_dets,
            "n_table5_rows": len(TABLE5_ROWS), "n_inertia_classes": len(WITNESSES)}



def tangent_cone_converse():
    """Verify the counterexample to the converse of the sufficient condition:
    three real tangent lines without a definite member in the kernel pencil."""
    x, y = sp.symbols("x y")
    C1 = sp.diag(1, -1, -1)
    C2 = sp.diag(0, 1, -1)
    C = x * C1 + y * C2
    q = sp.expand(C.det())
    assert q == x ** 3 - x * y ** 2
    # chart y = 1: det(x C1 + C2) = x^3 - x has three distinct integer roots -1,0,1
    g = sp.Poly(sp.expand((x * C1 + 1 * C2).det()), x, domain=sp.QQ)
    roots = sorted(r for r in g.all_roots() if r.is_real)
    assert roots == [-1, 0, 1], roots
    # point at infinity of direction space [1:0]: C(1,0) nonsingular
    assert (1 * C1 + 0 * C2).det() != 0
    # positive combination identity rules out both positive and negative definite members:
    # 2*x + (y - x) + (-x - y) = 0 identically, so diagonal entries cannot all be >0 or all <0
    assert sp.expand(2 * x + (y - x) + (-x - y)) == 0
    # diagonal entries are x, y-x, -x-y on the diagonal of C(x,y)
    assert [C[i, i] for i in range(3)] == [x, y - x, -x - y]
    # forward direction check: with positive definite C1 the three zeros are real
    D1 = sp.diag(1, 1, 1)
    D2 = sp.diag(1, -2, 4)
    gd = sp.Poly(sp.expand((x * D1 + y * D2).subs(y, 1).det()), x, domain=sp.QQ)
    r_d = [r for r in gd.all_roots() if r.is_real]
    assert len(r_d) == 3
    return {"det": str(q), "factor": str(sp.factor(q)), "real_roots_y_eq_1": [str(r) for r in roots],
            "diagonal_forms": [str(C[i, i]) for i in range(3)],
            "positive_combination_identity": "2*x + (y-x) + (-x-y) = 0", "no_definite_member": True}

def run():
    return {
        "tangent_cone_converse": tangent_cone_converse(),
        "sector_jump": sector_jump_config(),
        "singular_m2": singular_m2_config(),
        "row_2_1": row_2_1_configs(),
        "table5_witnesses": table5_witnesses(),
        "table5_exhaustiveness": table5_pair_exhaustiveness(),
    }


if __name__ == "__main__":
    import json
    r = run()
    print(json.dumps(r, ensure_ascii=False, indent=2))
