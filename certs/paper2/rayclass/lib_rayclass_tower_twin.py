"""Shared exact-arithmetic helpers for the tower unit adversarial twin. No floats anywhere."""

from math import isqrt


def sieve_primes(n):
    """All primes < n."""
    s = bytearray([1]) * n
    s[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n) if s[i]]


def kron_prime(a, p):
    """Kronecker symbol (a/p) for p prime (hand-rolled, exact)."""
    if p == 2:
        if a % 2 == 0:
            return 0
        return 1 if a % 8 in (1, 7) else -1
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return 1 if r == 1 else -1


# --- F_9 = O_K/3 for K = Q(sqrt(-7)), O_K = Z[om], om = (1+sqrt(-7))/2, om^2 = om - 2 ---
# mod 3: om^2 = om + 1.  Elements are pairs (x, y) meaning x + y*om, x,y in {0,1,2}.


def f9_mul(a, b):
    """(x1 + y1 om)(x2 + y2 om) with om^2 = om - 2, reduced mod 3."""
    x1, y1 = a
    x2, y2 = b
    # om^2 = om - 2
    x = x1 * x2 - 2 * y1 * y2
    y = x1 * y2 + y1 * x2 + y1 * y2
    return (x % 3, y % 3)


def f9_dlog_table():
    """Powers of om in F_9^x; om is a generator of order 8 (verified by caller)."""
    tbl = {}
    e = (1, 0)
    for k in range(8):
        tbl[e] = k
        e = f9_mul(e, (0, 1))
    return tbl


DLOG = f9_dlog_table()


def norm_form(x, y):
    """N(x + y*om) = x^2 + xy + 2y^2  (norm form of disc -7)."""
    return x * x + x * y + 2 * y * y


def split_pi(p):
    """For p with (-7/p) != -1 return (x, y) with p = x^2+xy+2y^2, else None."""
    ymax = isqrt(4 * p // 7) + 1
    for y in range(ymax + 1):
        s2 = 4 * p - 7 * y * y
        if s2 < 0:
            break
        s = isqrt(s2)
        if s * s == s2:
            # s == y (mod 2) automatically, so x is integral
            x = (-y + s) // 2
            if norm_form(x, y) == p:
                return (x, y)
    return None


def psi_dlog(x, y):
    """dlog (base om) of x + y*om mod 3 in F_9^x; None if it is 0 mod 3."""
    key = (x % 3, y % 3)
    if key == (0, 0):
        return None
    return DLOG[key]


def a_p(p):
    """Coefficient a_p = 2*Re(psi(prime above p)) of the weight-1 theta series,
    for p not dividing 21 (p != 3, 7)."""
    if kron_prime(-7, p) == -1:
        return 0
    xy = split_pi(p)
    assert xy is not None, f"no representation p = x^2+xy+2y^2 for split p={p}"
    k = psi_dlog(*xy)
    assert k is not None, f"pi = 0 mod 3 for p={p}"
    return [2, 0, -2, 0][k % 4]


class Checker:
    def __init__(self, name):
        self.name = name
        self.passed = 0
        self.failed = 0

    def check(self, label, ok, detail=""):
        tag = "[PASS]" if ok else "[FAIL]"
        if ok:
            self.passed += 1
        else:
            self.failed += 1
        msg = f"{tag} {label}"
        if detail:
            msg += f"  ({detail})"
        print(msg)

    def finish(self):
        print(f"-- {self.name}: {self.passed} passed, {self.failed} failed")
        if self.failed == 0:
            print("ALL_CHECKS_PASSED")
        return self.failed
