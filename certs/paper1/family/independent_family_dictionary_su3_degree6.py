"""the dictionary unit adversarial twin — Claims 1 & 2 (SU(3) degree-6 dictionary, exact).

Claim 1: for all SU(3) irreps R=(p,q) with p+q <= 20, with H = diag(2,-1,-1)
and A(R) = (1/6) * sum_{weights w} w(H)^3 (so A(fund)=1):
    (a) A(R) is an integer;
    (b) A(R) == C(dim R, 3) * (p - q)  (mod 3).
Claim 2: e_3 of the multiset of H-charges equals 2*A(R) exactly over Z.

Adversarial method choices (independent of any Freudenthal implementation):
  * weight multiplicities computed TWO ways and cross-checked exactly:
      (i)  Gelfand-Tsetlin patterns for GL(3), lambda = (p+q, q, 0);
      (ii) Jacobi-Trudi determinant of complete homogeneous symmetric
           polynomials evaluated at (z^2, z^-1, z^-1) as exact Laurent
           polynomials (dict arithmetic, pure ints);
  * dim cross-checked against Weyl dimension formula (p+1)(q+1)(p+q+2)/2;
  * e_3 computed TWO ways: Newton's identities (Fractions) and the exact
    coefficient of x^3 in prod_i (1 + c_i x) (binomial expansion per charge).
All arithmetic is exact (int / Fraction).
"""
from fractions import Fraction
from math import comb

failures = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  {detail}" if detail and not ok else ""))
    if not ok:
        failures.append((name, detail))


# ---------------------------------------------------------------- method (i)
def charges_gt(p, q):
    """H-charge multiplicities via Gelfand-Tsetlin patterns, GL(3) lambda=(p+q,q,0)."""
    l1, l2, l3 = p + q, q, 0
    mult = {}
    for a in range(l2, l1 + 1):          # l1 >= a >= l2
        for b in range(l3, l2 + 1):      # l2 >= b >= l3
            for c in range(b, a + 1):    # a >= c >= b
                w1 = c
                w2 = a + b - c
                w3 = (l1 + l2 + l3) - a - b
                ch = 2 * w1 - w2 - w3    # H = diag(2,-1,-1)
                mult[ch] = mult.get(ch, 0) + 1
    return mult


# --------------------------------------------------------------- method (ii)
def lp_mul(f, g):
    out = {}
    for e1, c1 in f.items():
        for e2, c2 in g.items():
            e = e1 + e2
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if c != 0}


def lp_add(f, g, sign=1):
    out = dict(f)
    for e, c in g.items():
        out[e] = out.get(e, 0) + sign * c
    return {e: c for e, c in out.items() if c != 0}


def h_eval(k):
    """h_k(z^2, z^-1, z^-1) as Laurent dict.  h_k = sum_{i+j+l=k} x1^i x2^j x3^l:
    with x2=x3=z^-1 the (j,l) with j+l = k-i contribute (k-i+1) copies of z^{3i-k}."""
    if k < 0:
        return {}
    return {3 * i - k: (k - i + 1) for i in range(k + 1)}


def charges_schur(p, q):
    """Jacobi-Trudi: s_lambda = det(h_{lambda_i - i + j})_{i,j=1..3}, lambda=(p+q,q,0)."""
    lam = (p + q, q, 0)
    H = [[h_eval(lam[i] - (i + 1) + (j + 1)) for j in range(3)] for i in range(3)]
    det = {}
    # 3x3 permutation expansion
    from itertools import permutations
    for perm in permutations(range(3)):
        sgn = 1
        for x in range(3):
            for y in range(x + 1, 3):
                if perm[x] > perm[y]:
                    sgn = -sgn
        term = {0: sgn}
        for i in range(3):
            term = lp_mul(term, H[i][perm[i]])
        det = lp_add(det, term)
    return det


# ------------------------------------------------------------- e3, two ways
def e3_newton(mult):
    p1 = sum(Fraction(m * c) for c, m in mult.items())
    p2 = sum(Fraction(m * c * c) for c, m in mult.items())
    p3 = sum(Fraction(m * c ** 3) for c, m in mult.items())
    e1 = p1
    e2 = (e1 * p1 - p2) / 2
    e3 = (e2 * p1 - e1 * p2 + p3) / 3
    return e1, e2, e3


def e3_product(mult):
    """coeff of x^3 in prod_c (1 + c x)^{m_c}, exact ints, truncated mod x^4."""
    poly = [1, 0, 0, 0]
    for c, m in mult.items():
        fac = [comb(m, r) * c ** r for r in range(4)]
        poly = [sum(poly[i] * fac[r - i] for i in range(r + 1)) for r in range(4)]
    return poly[3]


# ------------------------------------------------------------------- driver
def main():
    NMAX = 20
    pairs = [(p, q) for p in range(NMAX + 1) for q in range(NMAX + 1 - p)]
    n_total = len(pairs)
    n_nontrivial = n_total - 1
    check("irrep count: p+q<=20 gives 231 pairs incl. trivial (230 nontrivial)",
          n_total == 231 and n_nontrivial == 230, f"got {n_total}")

    ok_agree = ok_dim = ok_p1 = ok_int = ok_cong = ok_e3eq = ok_e3ways = True
    bad = []
    for (p, q) in pairs:
        m1 = charges_gt(p, q)
        m2 = charges_schur(p, q)
        if m1 != m2:
            ok_agree = False
            bad.append(("weights disagree", p, q))
            continue
        dim = sum(m1.values())
        if dim != (p + 1) * (q + 1) * (p + q + 2) // 2:
            ok_dim = False
            bad.append(("dim", p, q, dim))
        p1 = sum(m * c for c, m in m1.items())
        if p1 != 0:
            ok_p1 = False
            bad.append(("p1", p, q, p1))
        p3 = sum(m * c ** 3 for c, m in m1.items())
        if p3 % 6 != 0:
            ok_int = False
            bad.append(("A not integer", p, q, p3))
            continue
        A = p3 // 6
        if (A - comb(dim, 3) * (p - q)) % 3 != 0:
            ok_cong = False
            bad.append(("congruence", p, q, A, comb(dim, 3), (p - q)))
        e1, e2, e3n = e3_newton(m1)
        e3p = e3_product(m1)
        if not (e3n.denominator == 1 and int(e3n) == e3p):
            ok_e3ways = False
            bad.append(("e3 methods disagree", p, q, e3n, e3p))
        if e3p != 2 * A:
            ok_e3eq = False
            bad.append(("e3 != 2A", p, q, e3p, A))

    check("GT patterns == Jacobi-Trudi Schur weights (all 231, exact multisets)", ok_agree)
    check("dim(weight system) == Weyl formula (p+1)(q+1)(p+q+2)/2 (all 231)", ok_dim)
    check("p1 = sum of H-charges = 0 (all 231)", ok_p1)
    check("Claim 1a: A(R) = p3/6 is an integer (all 231)", ok_int)
    check("Claim 1b: A(R) == C(dim,3)*(p-q) mod 3 (all 231)", ok_cong)
    check("e3 via Newton == e3 via product expansion (all 231)", ok_e3ways)
    check("Claim 2: e3(H-charges) == 2*A(R) exactly over Z (all 231)", ok_e3eq)

    # spot values as a sanity table (exact, printed for the record)
    spots = {(1, 0): 1, (0, 1): -1, (1, 1): 0, (2, 0): 7, (3, 0): 27}
    ok_spots = True
    for (p, q), aval in spots.items():
        m = charges_gt(p, q)
        A = sum(mm * c ** 3 for c, mm in m.items()) // 6
        if A != aval:
            ok_spots = False
    check("spot anomalies A(3)=1, A(3bar)=-1, A(8)=0, A(6)=7, A(10)=27", ok_spots)

    # convention probe (adversarial): the OTHER common normalization
    # H' = diag(1,-1,0) does NOT give A(fund)=1 with /6 -- confirm the claim's
    # convention is the self-consistent one.
    cube_fund_claimH = 2 ** 3 + (-1) ** 3 + (-1) ** 3
    cube_fund_altH = 1 ** 3 + (-1) ** 3 + 0 ** 3
    check("convention: H=diag(2,-1,-1) gives A(fund)=6/6=1; H'=diag(1,-1,0) gives 0/6=0 (claim's convention is the coherent one)",
          cube_fund_claimH == 6 and cube_fund_altH == 0)

    if bad:
        print("counter-evidence:", bad[:10])
    print("ALL_CHECKS_PASSED" if not failures else f"CHECKS_FAILED: {len(failures)}")


if __name__ == "__main__":
    main()
