"""유닛 테스트: python3 -m unittest -v"""

import math
import random
import unittest

from factoring import METHODS
from factoring.common import (L, default_bound, factor_base, find_dependencies,
                              is_probable_prime, knuth_schroeppel, legendre,
                              make_semiprime, primes_up_to, trial_factor)
from factoring.qs import sqrt_mod


class TestCommon(unittest.TestCase):
    def test_primes_up_to(self):
        self.assertEqual(primes_up_to(30), [2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
        self.assertEqual(len(primes_up_to(10000)), 1229)

    def test_is_probable_prime(self):
        small = set(primes_up_to(5000))
        for k in range(5000):
            self.assertEqual(is_probable_prime(k), k in small, k)
        # 카마이클 수와 강한 유사소수
        for c in (561, 41041, 3215031751, 3825123056546413051):
            self.assertFalse(is_probable_prime(c))
        self.assertTrue(is_probable_prime(2**61 - 1))

    def test_make_semiprime(self):
        rng = random.Random(1)
        for bits in (32, 64, 100):
            n, p, q = make_semiprime(bits, rng)
            self.assertEqual(n, p * q)
            self.assertEqual(n.bit_length(), bits)
            self.assertTrue(is_probable_prime(p) and is_probable_prime(q))
            self.assertEqual(p.bit_length(), q.bit_length())

    def test_legendre_and_sqrt_mod(self):
        for p in primes_up_to(400)[1:]:
            for a in range(1, p):
                if legendre(a, p) == 1:
                    t = sqrt_mod(a, p)
                    self.assertEqual(t * t % p, a)

    def test_trial_factor(self):
        fb = [-1, 2, 3, 5, 7]
        mask, exps = trial_factor(-2**3 * 3 * 7**2, fb)
        self.assertEqual(exps, [1, 3, 1, 0, 2])
        self.assertEqual(mask, 0b00111)
        self.assertIsNone(trial_factor(2 * 11, fb))

    def test_find_dependencies(self):
        rng = random.Random(7)
        masks = [rng.getrandbits(20) for _ in range(30)]
        deps = find_dependencies(masks, 20)
        self.assertGreaterEqual(len(deps), 10)  # 30행 20열이면 최소 10개
        for d in deps:
            acc = 0
            for i, m in enumerate(masks):
                if d >> i & 1:
                    acc ^= m
            self.assertEqual(acc, 0)

    def test_factor_base(self):
        n = 1649
        fb = factor_base(n, 30, quadratic=True, include_minus_one=True)
        self.assertEqual(fb[0], -1)
        for p in fb[2:]:
            self.assertEqual(legendre(n, p), 1)

    def test_knuth_schroeppel_returns_valid_k(self):
        n, _, _ = make_semiprime(64, random.Random(3))
        ks = knuth_schroeppel(n)
        self.assertTrue(ks)
        for k in ks:
            self.assertNotEqual(math.isqrt(k * n) ** 2, k * n)

    def test_L_and_bound(self):
        self.assertGreater(L(2**64), L(2**32))
        self.assertGreaterEqual(default_bound(1649), 30)


class TestMethods(unittest.TestCase):
    def check(self, name, bits, count):
        rng = random.Random(bits)
        for i in range(count):
            n, p, q = make_semiprime(bits, rng)
            r = METHODS[name](n, seed=i)
            self.assertTrue(r.ok, f"{name} {n}")
            self.assertIn(r.factor, (p, q))
            self.assertGreaterEqual(r.relations, r.fb_size + 10)

    def test_slide_example(self):  # 중간 슬라이드의 예: 1649 = 17 × 97
        for name, f in METHODS.items():
            r = f(1649)
            self.assertTrue(r.ok, name)
            self.assertIn(r.factor, (17, 97))

    def test_dixon(self):
        self.check("dixon", 32, 3)

    def test_cfrac(self):
        for bits in (32, 48, 64):
            self.check("cfrac", bits, 3)

    def test_qs(self):
        for bits in (32, 48, 64):
            self.check("qs", bits, 3)


if __name__ == "__main__":
    unittest.main()
