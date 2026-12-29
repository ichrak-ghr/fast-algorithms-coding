"""Rings behind one interface: zero, one, add, sub, mul, divmod.

A polynomial is a list of coefficients, lowest degree first, with no
trailing zeros: 1 + x^2 is [1, 0, 1] and the zero polynomial is [].
"""


class ZZRing:
    zero, one = 0, 1

    def add(self, a, b): return a + b
    def sub(self, a, b): return a - b
    def mul(self, a, b): return a * b
    def divmod(self, a, b): return divmod(a, b)


class PrimeField:
    """F_p, with p prime (not checked). Elements are ints in [0, p)."""
    zero, one = 0, 1

    def __init__(self, p): self.p = p
    def add(self, a, b): return (a + b) % self.p
    def sub(self, a, b): return (a - b) % self.p
    def mul(self, a, b): return (a * b) % self.p
    def inv(self, a):
        if a % self.p == 0:
            raise ZeroDivisionError("0 has no inverse")
        return pow(a, -1, self.p)


class PolyRing:
    """K[x] for a field K."""

    def __init__(self, field):
        self.K = field
        self.zero, self.one = [], [field.one]

    def trim(self, a):
        a = list(a)
        while a and a[-1] == self.K.zero:
            a.pop()
        return a

    def _combine(self, a, b, op):
        n = max(len(a), len(b))
        a = a + [self.K.zero] * (n - len(a))
        b = b + [self.K.zero] * (n - len(b))
        return self.trim([op(x, y) for x, y in zip(a, b)])

    def add(self, a, b): return self._combine(a, b, self.K.add)
    def sub(self, a, b): return self._combine(a, b, self.K.sub)

    def mul(self, a, b):
        """Schoolbook product, O(n^2)."""
        if not a or not b:
            return []
        K = self.K
        res = [K.zero] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                res[i + j] = K.add(res[i + j], K.mul(x, y))
        return self.trim(res)

    def divmod(self, a, b):
        """Long division: a = q*b + r with deg r < deg b.

        Cost: (m - n + 1) * n coefficient operations.
        """
        if not b:
            raise ZeroDivisionError("division by the zero polynomial")
        K = self.K
        r = list(a)
        n = len(b) - 1
        q = [K.zero] * max(len(a) - n, 0)
        lead_inv = K.inv(b[-1])
        for i in range(len(a) - 1 - n, -1, -1):
            q[i] = K.mul(r[i + n], lead_inv)
            for j, y in enumerate(b):
                r[i + j] = K.sub(r[i + j], K.mul(q[i], y))
        return self.trim(q), self.trim(r[:n])


class BinaryField:
    """F_{2^n} = F_2[x]/(f). f must be irreducible (not checked).

    Elements are reduced polynomials over F_2 (lists of 0 and 1).
    """

    def __init__(self, modulus):
        self.P = PolyRing(PrimeField(2))
        self.f = self.P.trim(modulus)
        self.zero, self.one = [], [1]

    def add(self, a, b): return self.P.add(a, b)
    def sub(self, a, b): return self.P.sub(a, b)
    def mul(self, a, b):
        return self.P.divmod(self.P.mul(a, b), self.f)[1]

    def inv(self, a):
        """a^(2^n - 2); to be replaced by xgcd."""
        if not a:
            raise ZeroDivisionError("0 has no inverse")
        result, square = self.one, a
        for _ in range(len(self.f) - 2):
            square = self.mul(square, square)
            result = self.mul(result, square)
        return result
