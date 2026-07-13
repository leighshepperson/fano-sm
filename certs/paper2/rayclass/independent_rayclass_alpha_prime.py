"""ADVERSARIAL TWIN for claim 2.2 (investigation 2): the "alpha = pi" identity.

Fresh code written against the status board statement only (status_board.md claim 2.2).
No helpers shared with the primary script. Pure Python / fractions.

Statement under test:
  alpha = (-1 + sqrt(-7))/2 satisfies alpha*conj(alpha) = 2 and
  alpha + conj(alpha) = -1; 2 splits in k = Q(sqrt(-7)); h(-7) = 1;
  -conj(alpha) = (1 + sqrt(-7))/2 =: omega is a prime of O_k above 2;
  and the Frobenius trace a_2 of E = X_0(49) : y^2 + xy = x^3 - x^2 - 2x - 1
  (counted from scratch over F_2) relates to alpha by a_2 = -(alpha + conj(alpha)).

Conventions used HERE (stated explicitly, independent of the primary):
  * k = Q(sqrt(-7)), element (a, b) means a + b*sqrt(-7), a, b in Q.
  * conj(a + b*sqrt(-7)) = a - b*sqrt(-7);  N(x) = x*conj(x) = a^2 + 7 b^2.
  * O_k = Z[(1+sqrt(-7))/2] = { (u + v*sqrt(-7))/2 : u, v in Z, u == v mod 2 }.
  * a_p = p + 1 - #E(F_p), with #E(F_p) counting affine points + 1 at infinity.
  * Frobenius pi at a good prime p satisfies pi^2 - a_p*pi + p = 0.

Run: ../../.venv/bin/python independent_rayclass_alpha_prime.py
"""
from fractions import Fraction as F
from itertools import product

RESULTS = []


def check(name, cond):
    RESULTS.append((name, bool(cond)))
    print(("PASS  " if cond else "FAIL  ") + name)


# ---------------------------------------------------------------- k = Q(sqrt(-7))
def kadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def kmul(x, y):
    return (x[0] * y[0] - 7 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def kconj(x):
    return (x[0], -x[1])


def kneg(x):
    return (-x[0], -x[1])


def knorm(x):
    return x[0] * x[0] + 7 * x[1] * x[1]


def in_O(x):
    """x in O_k = Z[(1+sqrt(-7))/2]: x = (u+v sqrt(-7))/2, u,v in Z, u==v mod 2."""
    u, v = 2 * x[0], 2 * x[1]
    return u.denominator == 1 and v.denominator == 1 and (u - v) % 2 == 0


alpha = (F(-1, 2), F(1, 2))          # (-1 + sqrt(-7))/2
alphabar = kconj(alpha)              # (-1 - sqrt(-7))/2
omega = (F(1, 2), F(1, 2))           # (1 + sqrt(-7))/2
omegabar = kconj(omega)
ONE = (F(1), F(0))
TWO = (F(2), F(0))

print("== (1) alpha arithmetic ==")
check("alpha * conj(alpha) = 2", kmul(alpha, alphabar) == TWO)
check("alpha + conj(alpha) = -1", kadd(alpha, alphabar) == (F(-1), F(0)))
# minimal polynomial of alpha: x^2 + x + 2
mp = kadd(kadd(kmul(alpha, alpha), alpha), TWO)
check("alpha satisfies x^2 + x + 2 = 0", mp == (F(0), F(0)))
check("-conj(alpha) = (1+sqrt(-7))/2 = omega", kneg(alphabar) == omega)
check("alpha and omega lie in O_k", in_O(alpha) and in_O(omega))

print("\n== (2) 2 splits in k ==")
# omega has minimal polynomial x^2 - x + 2 (trace 1, norm 2); O_k = Z[omega].
check("omega*conj(omega) = 2, omega+conj(omega) = 1",
      kmul(omega, omegabar) == TWO and kadd(omega, omegabar) == ONE)
# splitting criterion: min poly of omega factors into distinct linears mod 2.
# x^2 - x + 2 == x^2 + x == x(x+1) (mod 2): roots 0, 1, distinct.
roots_mod2 = [x for x in (0, 1) if (x * x - x + 2) % 2 == 0]
check("x^2 - x + 2 has two distinct roots mod 2 (so 2 splits in Z[omega])",
      roots_mod2 == [0, 1])
# equivalently -7 = 1 mod 8  (Kronecker (-7/2) = +1)
check("-7 == 1 (mod 8)", (-7) % 8 == 1)
# the two primes (omega), (conj omega) are DISTINCT: omega/conj(omega) not in O_k
q = kmul(omega, kconj(omegabar))     # omega * conj(conj(omega)) = omega^2
q = (q[0] / knorm(omegabar), q[1] / knorm(omegabar))   # omega/conj(omega)
check("omega / conj(omega) not integral -> (omega) != (conj omega)", not in_O(q))
check("2 is unramified at 2 (2 does not divide disc = -7)", (-7) % 2 != 0)

print("\n== (3) h(-7) = 1, units ==")
# Count reduced primitive binary quadratic forms of discriminant -7:
# a x^2 + b x y + c y^2, b^2 - 4ac = -7, -a < b <= a <= c, and b >= 0 if a == c or b == a.
reduced = []
for a in range(1, 4):                 # a <= sqrt(7/3) < 2 in fact; search generously
    for b in range(-a, a + 1):
        num = b * b + 7
        if num % (4 * a):
            continue
        c = num // (4 * a)
        if c < a:
            continue
        if b <= -a:
            continue
        if (a == c or b == a) and b < 0:
            continue
        reduced.append((a, b, c))
check("exactly one reduced form of disc -7 (it is (1,1,2)) => h(-7) = 1",
      reduced == [(1, 1, 2)])
# units of O_k: solve a^2 + 7 b^2 = 4 over integers u=2a', ... i.e. u^2+7v^2=4, u==v mod 2
units = [(u, v) for u in range(-3, 4) for v in range(-3, 4)
         if u * u + 7 * v * v == 4 and (u - v) % 2 == 0]
check("O_k^x = {+1, -1}", sorted(units) == [(-2, 0), (2, 0)])

print("\n== (4) omega = -conj(alpha) is a prime above 2 ==")
# N(omega) = 2 is a rational prime => omega is irreducible/prime in the PID O_k.
check("N(omega) = 2 (rational prime) and h = 1 => omega is a prime element",
      knorm(omega) == 2)
check("(omega) lies above 2: omega * conj(omega) = 2", kmul(omega, omegabar) == TWO)
check("omega != +-conj(omega) (the two primes above 2 are distinct)",
      omega != omegabar and omega != kneg(omegabar))

print("\n== (5) point count on E = X_0(49): y^2 + xy = x^3 - x^2 - 2x - 1 ==")
a1, a2c, a3, a4, a6 = 1, -1, 0, -2, -1
# discriminant of this Weierstrass model (standard b-invariant formulas)
b2 = a1 * a1 + 4 * a2c
b4 = 2 * a4 + a1 * a3
b6 = a3 * a3 + 4 * a6
b8 = a1 * a1 * a6 + 4 * a2c * a6 - a1 * a3 * a4 + a2c * a3 * a3 - a4 * a4
disc = -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6
print(f"   model discriminant = {disc}")
check("model discriminant = -343 = -7^3 (good reduction away from 7)",
      disc == -343)


def count_points(p):
    n = 1                                     # point at infinity
    for x, y in product(range(p), repeat=2):
        if (y * y + a1 * x * y + a3 * y - (x ** 3 + a2c * x * x + a4 * x + a6)) % p == 0:
            n += 1
    return n


check("good reduction at 2 (2 does not divide disc)", disc % 2 != 0)
N2 = count_points(2)
print(f"   #E(F_2) = {N2}  (affine solutions listed by brute force + infinity)")
check("#E(F_2) = 2", N2 == 2)
a_2 = 2 + 1 - N2
print(f"   a_2 = 2 + 1 - #E(F_2) = {a_2}")
check("a_2 = +1", a_2 == 1)

print("\n== (6) exact relation of a_2 to alpha (sign conventions explicit) ==")
# Frobenius pi at 2 satisfies x^2 - a_2 x + 2 = x^2 - x + 2, whose roots are
# omega, conj(omega).  Verify both, exactly, in k:
def frob(x):
    """Evaluate x^2 - a_2*x + 2 in k."""
    return kadd(kadd(kmul(x, x), kneg((F(a_2) * x[0], F(a_2) * x[1]))), TWO)
check("omega is a root of x^2 - a_2 x + 2", frob(omega) == (F(0), F(0)))
check("conj(omega) is a root of x^2 - a_2 x + 2", frob(omegabar) == (F(0), F(0)))
check("Frobenius eigenvalues {omega, conj(omega)} = {-conj(alpha), -alpha}",
      {omega, omegabar} == {kneg(alphabar), kneg(alpha)})
check("a_2 = omega + conj(omega) = -(alpha + conj(alpha))",
      (F(a_2), F(0)) == kadd(omega, omegabar) == kneg(kadd(alpha, alphabar)))
print("   RELATION (this twin's conventions): with a_p = p+1-#E(F_p),")
print("   Frob_2 eigenvalues are {omega, conj(omega)} = {-conj(alpha), -alpha};")
print("   in particular -conj(alpha) = omega is a prime above 2 and")
print("   a_2 = +1 = -(chi_U(7A) + chi_U(7B)).")

print("\n== (7) cross-checks at more primes (Deuring pattern) ==")
for p in (3, 5, 13, 17, 19):          # inert: p = 3,5,6 mod 7 non-residues
    ap = p + 1 - count_points(p)
    check(f"a_{p} = 0 (p = {p % 7} mod 7 inert in k)", ap == 0)
for p in (11, 23, 29):                # split: p = 1,2,4 mod 7
    ap = p + 1 - count_points(p)
    d = 4 * p - ap * ap
    ok = d % 7 == 0 and int((d // 7) ** 0.5 + 0.5) ** 2 == d // 7
    print(f"   a_{p} = {ap}, 4p - a_p^2 = 7 * {d // 7}")
    check(f"a_{p}: 4p - a_p^2 = 7 v^2 (pi = (a_p + v sqrt(-7))/2 in O_k, N = p)", ok)

npass = sum(1 for _, ok in RESULTS if ok)
print(f"\n=== TWIN H2.2: {npass}/{len(RESULTS)} checks pass ===")
if npass != len(RESULTS):
    raise SystemExit(1)
