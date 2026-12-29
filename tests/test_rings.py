import random
import unittest

from fastalg import PolyRing, PrimeField, BinaryField

AES = [1, 1, 0, 1, 1, 0, 0, 0, 1]  # x^8 + x^4 + x^3 + x + 1


def bits(v):
    return [(v >> i) & 1 for i in range(v.bit_length())]


class TestDivision(unittest.TestCase):
    def check(self, K, sample):
        R = PolyRing(K)
        for _ in range(200):
            a = R.trim([sample() for _ in range(random.randint(0, 20))])
            b = R.trim([sample() for _ in range(random.randint(1, 10))])
            if not b:
                continue
            q, r = R.divmod(a, b)
            self.assertEqual(R.add(R.mul(q, b), r), a)
            self.assertLess(len(r), len(b))

    def test_prime_fields(self):
        for p in (2, 7, 65537):
            self.check(PrimeField(p), lambda: random.randrange(p))

    def test_binary_field(self):
        self.check(BinaryField(AES), lambda: bits(random.randrange(256)))

    def test_inverses_in_f256(self):
        K = BinaryField(AES)
        for v in range(1, 256):
            self.assertEqual(K.mul(bits(v), K.inv(bits(v))), K.one)


if __name__ == "__main__":
    unittest.main()
