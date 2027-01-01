"""singularity_local 的单元测试：局部首项、扇区惯性与二次首项的局部型判据。"""

from __future__ import annotations

import random
import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent / "modules"))

import singularity_local as sl  # noqa: E402

X, Y = sl.X, sl.Y

A2 = sp.diag(1, 1, 0, 0)
A3 = sp.diag(2, 0, 0, 0)


def block2(C, filler=None):
    """把 2 阶对称块 C 放进 4 阶对称矩阵的右下角。"""
    if filler is None:
        filler = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
    return sl.block_symmetric(C, filler)


class TestLocalLeadingForm(unittest.TestCase):
    def test_corank_two_degree_and_identity(self):
        rng = random.Random(20261205)
        for _ in range(5):
            B1 = sl.random_symmetric(rng, 4)
            B2 = sl.random_symmetric(rng, 4)
            self.assertEqual(sl.corank(A2), 2)
            q, d = sl.local_leading_form(A2, B1, B2)
            self.assertEqual(d, 2)
            self.assertEqual(sp.expand(q - sl.predicted_form(A2, B1, B2)), 0)

    def test_corank_three_degree_and_identity(self):
        rng = random.Random(20261206)
        for _ in range(5):
            B1 = sl.random_symmetric(rng, 4)
            B2 = sl.random_symmetric(rng, 4)
            self.assertEqual(sl.corank(A3), 3)
            q, d = sl.local_leading_form(A3, B1, B2)
            self.assertEqual(d, 3)
            self.assertEqual(sp.expand(q - sl.predicted_form(A3, B1, B2)), 0)

    def test_degree_equals_corank_for_random_star(self):
        rng = random.Random(20261207)
        for _ in range(5):
            D = sp.diag(1, 2, 3, 0)
            B1 = sl.random_symmetric(rng, 4)
            B2 = sl.random_symmetric(rng, 4)
            _, d = sl.local_leading_form(D, B1, B2)
            self.assertEqual(d, sl.corank(D))

    def test_predicted_form_is_homogeneous_of_degree_corank(self):
        rng = random.Random(20261208)
        B1 = sl.random_symmetric(rng, 4)
        B2 = sl.random_symmetric(rng, 4)
        q = sl.predicted_form(A2, B1, B2)
        poly = sp.Poly(q, X, Y, domain="QQ")
        self.assertTrue(all(m[0] + m[1] == 2 for m in poly.monoms()))


class TestSectorInertia(unittest.TestCase):
    def test_corank_two_matches_formula(self):
        rng = random.Random(20261209)
        for _ in range(12):
            x, y = rng.randint(-3, 3), rng.randint(-3, 3)
            if (x, y) == (0, 0):
                continue
            B = sl.to_sym([[0] * 4 for _ in range(4)]) + x * sl.random_symmetric(rng, 4) + y * sl.random_symmetric(rng, 4)
            if sl.kernel_restriction(A2, B).det() == 0:
                continue
            got = sl.actual_inertia(A2, B, sp.Rational(1, 1000))
            want = sl.predicted_inertia(A2, B)
            self.assertEqual(got, want)

    def test_corank_three_matches_formula(self):
        rng = random.Random(20261210)
        for _ in range(8):
            B = sl.random_symmetric(rng, 4)
            if sl.kernel_restriction(A3, B).det() == 0:
                continue
            got = sl.actual_inertia(A3, B, sp.Rational(1, 1000))
            want = sl.predicted_inertia(A3, B)
            self.assertEqual(got, want)

    def test_inertia_depends_only_on_kernel_restriction(self):
        """同一核上限制的两个方向给出同一惯性。"""
        rng = random.Random(20261211)
        C = sp.Matrix([[2, 1], [1, 3]])
        B1 = block2(C)
        B2 = block2(C, [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])
        B2 = B2 + sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
        self.assertEqual(sl.actual_inertia(A2, B1, sp.Rational(1, 1000)), sl.actual_inertia(A2, B2, sp.Rational(1, 1000)))


class TestQuadraticDiscriminant(unittest.TestCase):
    def test_discriminant_formula_identity(self):
        rng = random.Random(20261212)
        checked = 0
        while checked < 20:
            C1 = sl.random_symmetric(rng, 2)
            if C1.det() == 0:
                continue
            C2 = sl.random_symmetric(rng, 2)
            q = sp.expand((X * C1 + Y * C2).det())
            self.assertEqual(sl.discriminant_of_q(q), sl.discriminant_formula(C1, C2))
            checked += 1

    def test_type_matches_real_singular_member(self):
        rng = random.Random(20261213)
        seen = {"node": 0, "acnode": 0, "tangent_or_higher": 0}
        checked = 0
        while checked < 30:
            C1 = sl.random_symmetric(rng, 2)
            if C1.det() == 0:
                continue
            C2 = sl.random_symmetric(rng, 2)
            q = sp.expand((X * C1 + Y * C2).det())
            kind = sl.local_type(q)
            seen[kind] += 1
            has = sl.pencil_has_real_singular_member(C1, C2)
            if kind == "acnode":
                self.assertFalse(has)
            elif kind == "node":
                self.assertTrue(has)
            checked += 1
        self.assertGreaterEqual(seen["node"], 1)

    def test_q2_never_positive_definite(self):
        rng = random.Random(20261214)
        for _ in range(200):
            C1 = sl.random_symmetric(rng, 2)
            C2 = sl.random_symmetric(rng, 2)
            a, b, c = sl.quadratic_coeffs(sp.expand((X * C1 + Y * C2).det()))
            D = b ** 2 - 4 * a * c
            self.assertFalse(a > 0 and D < 0, "出现正定的二元二次首项")
            self.assertFalse(c > 0 and D < 0, "出现正定的二元二次首项")

    def test_acnode_example(self):
        C1 = sp.Matrix([[1, 0], [0, -1]])
        C2 = sp.Matrix([[0, 1], [1, 0]])
        q = sp.expand((X * C1 + Y * C2).det())
        self.assertEqual(q, -(X ** 2 + Y ** 2))
        self.assertEqual(sl.local_type(q), "acnode")
        self.assertFalse(sl.pencil_has_real_singular_member(C1, C2))

    def test_node_example(self):
        C1 = sp.eye(2)
        C2 = sp.Matrix([[0, 1], [1, 0]])
        q = sp.expand((X * C1 + Y * C2).det())
        self.assertEqual(q, X ** 2 - Y ** 2)
        self.assertEqual(sl.local_type(q), "node")
        self.assertTrue(sl.pencil_has_real_singular_member(C1, C2))

    def test_tangent_example(self):
        C1 = sp.eye(2)
        C2 = 2 * sp.eye(2)
        q = sp.expand((X * C1 + Y * C2).det())
        self.assertEqual(sl.discriminant_of_q(q), 0)
        self.assertEqual(sl.local_type(q), "tangent_or_higher")


class TestSectorPattern(unittest.TestCase):
    def test_node_four_sectors(self):
        C1 = sp.eye(2)
        C2 = sp.Matrix([[0, 1], [1, 0]])
        B1 = block2(C1)
        B2 = block2(C2)
        t = sp.Rational(1, 1000)
        self.assertEqual(sl.actual_inertia(A2, 2 * B1, t), (4, 0, 0))
        self.assertEqual(sl.actual_inertia(A2, 2 * B2, t), (3, 1, 0))
        self.assertEqual(sl.actual_inertia(A2, -2 * B1, t), (2, 2, 0))
        self.assertEqual(sl.actual_inertia(A2, -2 * B2, t), (3, 1, 0))

    def test_node_sector_pattern_matches_prediction(self):
        C1 = sp.Matrix([[2, 1], [1, 3]])
        C2 = sp.Matrix([[1, -1], [-1, 0]])
        q = sp.expand((X * C1 + Y * C2).det())
        self.assertEqual(sl.local_type(q), "node")
        B1 = block2(C1)
        B2 = block2(C2)
        t = sp.Rational(1, 1000)
        self.assertEqual(sl.actual_inertia(A2, B1, t), sl.predicted_inertia(A2, B1))
        self.assertEqual(sl.actual_inertia(A2, -B1, t), sl.predicted_inertia(A2, -B1))

    def test_acnode_inertia_is_constant_nearby(self):
        C1 = sp.Matrix([[1, 0], [0, -1]])
        C2 = sp.Matrix([[0, 1], [1, 0]])
        B1 = block2(C1)
        B2 = block2(C2)
        t = sp.Rational(1, 1000)
        seen = set()
        for i in range(-3, 4):
            for j in range(-3, 4):
                if (i, j) == (0, 0):
                    continue
                seen.add(sl.actual_inertia(A2, i * B1 + j * B2, t))
        self.assertEqual(len(seen), 1)
        self.assertEqual(seen.pop(), (3, 1, 0))


class TestCorrectedSectorStatements(unittest.TestCase):
    """定理 5.5(iv) 与推论 5.6 的陈述经反例校正后的回归。"""

    def test_sector_inertia_is_driven_by_sign_of_q(self):
        C1 = sp.Matrix([[1, 0], [0, -1]])
        C2 = sp.Matrix([[2, 1], [1, 2]])
        q = sp.expand((X * C1 + Y * C2).det())
        self.assertEqual(sl.local_type(q), "node")
        # 旧陈述「四扇区依次为 C1 的惯性、(1,1,0)、-C1 的惯性、(1,1,0)」在此失效
        self.assertEqual(sl.inertia_sym(C1), (1, 1, 0))
        for x, y in ((2, 0), (0, 2), (-2, 0), (0, -2), (2, 2), (-2, -2)):
            M = x * C1 + y * C2
            sgn = sp.expand(q.subs({X: x, Y: y}))
            got = sl.inertia_sym(M)
            if sgn < 0:
                self.assertEqual(got, (1, 1, 0), (x, y))
            else:
                self.assertIn(got, ((2, 0, 0), (0, 2, 0)), (x, y))

    def test_positive_sectors_are_opposite_types(self):
        rng = random.Random(20261216)
        checked = 0
        while checked < 20:
            C1 = sl.random_symmetric(rng, 2)
            C2 = sl.random_symmetric(rng, 2)
            q = sp.expand((X * C1 + Y * C2).det())
            if sl.local_type(q) != "node":
                continue
            pos = []
            for x, y in ((2, 0), (0, 2), (-2, 0), (0, -2), (2, 2), (-2, -2), (-2, 2), (2, -2)):
                if sp.expand(q.subs({X: x, Y: y})) > 0:
                    pos.append(sl.inertia_sym(x * C1 + y * C2))
            self.assertEqual(set(pos) - {(2, 0, 0), (0, 2, 0)}, set())
            checked += 1

    def test_tangent_mu_positive_jump_is_two(self):
        C1 = sp.eye(2)
        C2 = 2 * sp.eye(2)
        q = sp.expand((X * C1 + Y * C2).det())
        self.assertEqual(sl.discriminant_of_q(q), 0)
        self.assertEqual(sl.inertia_sym(2 * C1), (2, 0, 0))
        self.assertEqual(sl.inertia_sym(-2 * C1), (0, 2, 0))

    def test_tangent_mu_negative_jump_is_zero(self):
        C1 = sp.Matrix([[1, 0], [0, -1]])
        C2 = sp.Matrix([[2, 0], [0, -2]])
        q = sp.expand((X * C1 + Y * C2).det())
        self.assertEqual(sp.expand(q + (X + 2 * Y) ** 2), 0)
        self.assertEqual(sl.discriminant_of_q(q), 0)
        seen = set()
        for x, y in ((2, 0), (0, 2), (-2, 0), (0, -2), (2, 2), (-2, 2), (-2, -2), (2, -2)):
            seen.add(sl.inertia_sym(x * C1 + y * C2))
        self.assertEqual(seen, {(1, 1, 0)})


class TestNetLevel(unittest.TestCase):
    def test_star_is_a_real_point_of_the_discriminant(self):
        self.assertEqual(A2.det(), 0)
        self.assertEqual(sl.corank(A2), 2)

    def test_net_discriminant_leading_form(self):
        rng = random.Random(20261215)
        A1 = sl.random_symmetric(rng, 4)
        A2m = sl.random_symmetric(rng, 4)
        q, d = sl.local_leading_form(A2, A1, A2m)
        self.assertEqual(d, 2)
        self.assertEqual(sp.expand(q - sl.predicted_form(A2, A1, A2m)), 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
