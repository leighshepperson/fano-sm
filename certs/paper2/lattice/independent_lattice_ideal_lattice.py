#!/usr/bin/env python3
"""ADVERSARIAL TWIN for claim 1.4 — part (2): IDEAL-LATTICE THEOREM.

Fresh code written against the STATEMENT only.  The primary scripts
cert_lattice_forced_gram.py / cert_lattice_salem_deformation.py were NOT read.  The 36
charged Coxeter returns with their source Cartans are reconstructed from
the paper's cert_7_1 construction.  Self-contained exact arithmetic
(ints / Fractions); sympy is used ONLY for discriminant/factorisation
and mod-p polynomial gcds in the independent Dedekind maximality test.

STATEMENT UNDER TEST (pre-registered, from the twin brief):

  Let f = t^4 - t^3 - 3t^2 - t + 1 (Salem), L = Q[t]/(f), lambda = image
  of t, and let bar be the F0-involution of L (F0 = Q(sqrt21) = Q(z),
  z = lambda + lambda^{-1}; bar : lambda -> lambda^{-1} = z - lambda).
  Let gamma = (13 - 5z)/21 (equivalently sqrt21 * gamma = -1/eps,
  eps = (5+sqrt21)/2).  Then for every charged Coxeter return (C, M):

      (Z^4, C, M)  ~=  (O_L, (x,y) -> Tr_{L/Q}(gamma x ybar), mult by lambda)

  as lattices-with-form-and-isometry.  Twin obligations:
   (2a) O_L = Z[lambda]: verify f irreducible and Z[lambda] maximal at
        every prime p with p^2 | disc(f), by Dedekind's criterion
        implemented here from scratch.
   (2b) bar is a ring involution of L fixing F0 (checked: f(lambda^{-1})=0,
        bar o bar = id, bar(z) = z, bar != id) and z^2 = z + 5 in L.
   (2c) The Gram matrix G of (x,y) -> Tr_{L/Q}(gamma x ybar) on the
        O_L-basis {1, lambda, lambda^2, lambda^3} is integral, symmetric,
        with det G = -3 = det C; cross-checked numerically via the four
        complex embeddings of L (roots of f, bar = r -> 1/r).
   (2d) EXPLICIT ISOMORPHISM, all 36 incidences: find v in Z^4 such that
        T = [v | Mv | M^2 v | M^3 v] satisfies, entry-for-entry,
            T^T C T = G      (the form matches: phi(lambda^i) = M^i v
                              is an isometry onto (Z^4, C)),
            T Lam = M T      (the action matches: Lam = companion matrix
                              of f = multiplication by lambda on the basis),
            det T = +-1      (phi maps the O_L-basis to a Z-basis of Z^4).
        At least 6 incidences printed explicitly; all 36 verified.

Run:
  python3 independent_lattice_ideal_lattice.py    (cwd = this directory)
"""
from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction

import sympy as sp

N = 4

# ---------------------------------------------------------------- matrices
def mm(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(N))
                       for j in range(N)) for i in range(N))


def mv(A, v):
    return tuple(sum(A[i][k] * v[k] for k in range(N)) for i in range(N))


def tp(A):
    return tuple(tuple(A[j][i] for j in range(N)) for i in range(N))


def madd(A, B):
    return tuple(tuple(A[i][j] + B[i][j] for j in range(N)) for i in range(N))


def sm(c, A):
    return tuple(tuple(c * A[i][j] for j in range(N)) for i in range(N))


IDN = tuple(tuple(1 if i == j else 0 for j in range(N)) for i in range(N))


def det4(A):
    tot = 0
    for perm in itertools.permutations(range(N)):
        inv = sum(1 for i in range(N) for j in range(i + 1, N)
                  if perm[i] > perm[j])
        term = A[0][perm[0]] * A[1][perm[1]] * A[2][perm[2]] * A[3][perm[3]]
        tot += -term if inv % 2 else term
    return tot


def qf(A, u, w):
    return sum(u[i] * A[i][j] * w[j] for i in range(N) for j in range(N))


def cols(*vs):
    return tuple(tuple(v[i] for v in vs) for i in range(N))


# ------------------------------------------------- cert_7_1 construction
def build_cartans():
    J = tuple(tuple((-1 if (i == 1 and j == 1) else (1 if i == j else 0))
                    for j in range(N)) for i in range(N))
    carts = []
    for i in range(3):
        C = [[2, -1, -1, 0], [-1, 2, -1, 0], [-1, -1, 2, 0], [0, 0, 0, 2]]
        C[i][3] = -1
        C[3][i] = -1
        Ct = tuple(tuple(r) for r in C)
        carts.append(mm(mm(J, Ct), J))
    return carts


def reflections(C):
    out = []
    for i in range(N):
        S = [[1 if a == b else 0 for b in range(N)] for a in range(N)]
        for j in range(N):
            S[i][j] -= C[i][j]
        out.append(tuple(tuple(r) for r in S))
    return out


# ------------------------------------------------- L = Q[t]/(f) exactly
# elements: 4-tuples (c0, c1, c2, c3) = c0 + c1*l + c2*l^2 + c3*l^3
# f: l^4 = l^3 + 3 l^2 + l - 1
FRED = (-1, 1, 3, 1)          # coefficients of l^4 in basis 1, l, l^2, l^3


def lmul(x, y):
    prod = [0] * 7
    for i in range(4):
        if x[i] == 0:
            continue
        for j in range(4):
            prod[i + j] += x[i] * y[j]
    for k in (6, 5, 4):
        c = prod[k]
        if c:
            prod[k] = 0
            for j in range(4):
                prod[k - 4 + j] += c * FRED[j]
    return tuple(prod[:4])


def lpow(x, n):
    out = (1, 0, 0, 0)
    for _ in range(n):
        out = lmul(out, x)
    return out


LAM = (0, 1, 0, 0)
LAM_INV = (1, 3, 1, -1)       # -l^3 + l^2 + 3l + 1


def sigma(x):
    """the F0-involution: l -> l^{-1}, extended Q-linearly on powers."""
    out = (0, 0, 0, 0)
    for i in range(4):
        if x[i]:
            p = lpow(LAM_INV, i)
            out = tuple(o + x[i] * q for o, q in zip(out, p))
    return out


def ltrace(x):
    """Tr_{L/Q} via the multiplication matrix on {1, l, l^2, l^3}."""
    tr = 0
    b = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    for i in range(4):
        tr += lmul(x, b[i])[i]
    return tr


# ------------------------------------------------- Dedekind criterion
def dedekind_p_maximal(fpoly, p, t):
    """True iff Z[t]/(fpoly) is maximal at p (Dedekind's criterion)."""
    K = sp.GF(p)
    fbar = sp.Poly(fpoly, t, domain=K)
    facs = sp.factor_list(fbar)[1]
    gstar = sp.Poly(1, t, domain=sp.ZZ)
    hbar = sp.Poly(1, t, domain=K)
    for g, e in facs:
        glift = sp.Poly([int(c) % p for c in g.all_coeffs()], t, domain=sp.ZZ)
        gstar = gstar * glift
        hbar = hbar * sp.Poly(g, t, domain=K) ** (e - 1)
    hstar = sp.Poly([int(c) % p for c in hbar.all_coeffs()], t, domain=sp.ZZ)
    F = (gstar * hstar - sp.Poly(fpoly, t, domain=sp.ZZ))
    Fq, Fr = sp.div(F, sp.Poly(p, t, domain=sp.ZZ), domain=sp.QQ)
    assert Fr.is_zero, "g*h* - f not divisible by p"
    Fbar = sp.Poly(Fq, t, domain=K)
    gbar = sp.Poly(gstar, t, domain=K)
    g1 = sp.gcd(Fbar, gbar)
    g2 = sp.gcd(g1, sp.Poly(hbar, t, domain=K))
    return g2.degree() == 0


SALEM = [1, -1, -3, -1, 1]


def charpoly(A):
    Mcur = IDN
    cs = []
    for k in range(1, N + 1):
        AM = mm(A, Mcur)
        ck = Fraction(-sum(AM[i][i] for i in range(N)), k)
        cs.append(ck)
        Mcur = madd(AM, sm(ck, IDN))
    return [1] + cs


def main():
    checks = {}
    t = sp.symbols("t")
    f_expr = t ** 4 - t ** 3 - 3 * t ** 2 - t + 1

    # ---------------- (2a) field + maximal order
    checks["f_irreducible_over_Q"] = sp.Poly(f_expr, t).is_irreducible
    disc = sp.discriminant(sp.Poly(f_expr, t))
    dfac = sp.factorint(int(disc))
    checks["disc_f_computed"] = int(disc) != 0
    bad = [int(p) for p, e in dfac.items() if e >= 2]
    ded = {p: dedekind_p_maximal(f_expr, p, t) for p in bad}
    checks["Z[lambda]_maximal_dedekind_all_square_primes"] = all(ded.values())
    print(f"    disc(f) = {int(disc)} = {dfac}; Dedekind at {ded}")

    # ---------------- (2b) L arithmetic, involution, z
    checks["lambda_inverse_correct"] = lmul(LAM, LAM_INV) == (1, 0, 0, 0)
    z = tuple(a + b for a, b in zip(LAM, LAM_INV))       # l + l^{-1}
    z2 = lmul(z, z)
    checks["z^2_=_z+5_in_L"] = z2 == tuple(
        zc + (5 if i == 0 else 0) for i, zc in enumerate(z))
    # sigma is a ring involution fixing F0, and lambda-bar solves f
    sl = sigma(LAM)
    checks["sigma(lambda)=lambda^{-1}=z-lambda"] = (
        sl == LAM_INV and sl == tuple(a - b for a, b in zip(z, LAM)))
    l4 = lpow(sl, 4)
    fofsl = tuple(l4[i] - lpow(sl, 3)[i] - 3 * lpow(sl, 2)[i] - sl[i]
                  + (1 if i == 0 else 0) for i in range(4))
    checks["f(sigma(lambda))_=_0"] = fofsl == (0, 0, 0, 0)
    checks["sigma_involution"] = sigma(sigma(LAM)) == LAM and sl != LAM
    checks["sigma_fixes_z"] = sigma(z) == z
    xy = lmul((1, 2, 3, 4), (4, -3, 2, -1))
    checks["sigma_ring_hom_sample"] = sigma(xy) == lmul(
        sigma((1, 2, 3, 4)), sigma((4, -3, 2, -1)))

    # ---------------- gamma and the target Gram G
    gamma = tuple(Fraction(13 * (1 if i == 0 else 0) - 5 * zc, 21)
                  for i, zc in enumerate(z))              # (13 - 5z)/21
    lam_pows = [lpow(LAM, k) for k in range(4)]
    G = tuple(tuple(ltrace(lmul(gamma, lmul(lam_pows[i], sigma(lam_pows[j]))))
                    for j in range(4)) for i in range(4))
    checks["G_integral"] = all(
        Fraction(G[i][j]).denominator == 1 for i in range(4)
        for j in range(4))
    G = tuple(tuple(int(G[i][j]) for j in range(4)) for i in range(4))
    checks["G_symmetric"] = G == tp(G)
    checks["det_G_=_-3"] = det4(G) == -3
    print(f"    Gram of Tr(gamma x ybar) on {{1,l,l^2,l^3}}: {G}")

    # numeric cross-check via the four embeddings (bar = r -> 1/r)
    roots = sp.Poly(f_expr, t).nroots(n=40)
    ok_num = True
    for i in range(4):
        for j in range(4):
            s = 0
            for r in roots:
                def ev(x, rr):
                    return (x[0] + x[1] * rr + x[2] * rr ** 2
                            + x[3] * rr ** 3)
                gs = ev([sp.Rational(c) for c in gamma], r)
                s += gs * r ** i * (1 / r) ** j
            if sp.Abs(sp.nsimplify(0) + s - G[i][j]).evalf(40) > sp.Float("1e-25", 40):
                ok_num = False
    checks["G_numeric_embedding_crosscheck"] = ok_num

    # companion matrix of f = multiplication by lambda on {1,l,l^2,l^3}
    Lam = cols((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), FRED)
    checks["companion_charpoly_is_f"] = charpoly(Lam) == SALEM

    # ---------------- (2d) rebuild the 36 incidences and map them
    carts = build_cartans()
    ordered = []
    for ci, C in enumerate(carts):
        refs = reflections(C)
        for order in itertools.permutations(range(N)):
            M = IDN
            for i in order:
                M = mm(M, refs[i])
            ordered.append((ci, M))
    incid = sorted(set(ordered))
    checks["36_incidences"] = (
        len(incid) == 36 and len(set(M for _, M in incid)) == 36
        and len(Counter(M for _, M in ordered)) == 36)
    checks["returns_preserve_cartan_salem"] = all(
        mm(mm(tp(M), carts[ci]), M) == carts[ci] and charpoly(M) == SALEM
        for ci, M in incid)

    targets = [G[0][k] for k in range(4)]
    print(f"    search targets v^T C M^k v, k=0..3: {targets}")
    iso = {}
    printed = 0
    for ci, M in incid:
        C = carts[ci]
        Mp = [IDN, M, mm(M, M), mm(mm(M, M), M)]
        got = None
        for r in (2, 3, 4):
            for v in itertools.product(range(-r, r + 1), repeat=N):
                if v == (0, 0, 0, 0):
                    continue
                if qf(C, v, v) != targets[0]:
                    continue
                if any(qf(C, v, mv(Mp[k], v)) != targets[k]
                       for k in (1, 2, 3)):
                    continue
                T = cols(*[mv(Mp[k], v) for k in range(4)])
                if det4(T) not in (1, -1):
                    continue
                # entry-for-entry: form matches
                if mm(mm(tp(T), C), T) != G:
                    continue
                # entry-for-entry: action matches (phi(lambda x) = M phi(x))
                if mm(T, Lam) != mm(M, T):
                    continue
                got = (v, T, det4(T))
                break
            if got:
                break
        iso[(ci, M)] = got
        if got and printed < 6 and (printed % 2 == 0 or True):
            pass
    checks["explicit_isomorphism_all_36"] = all(
        g is not None for g in iso.values())

    # print six explicit incidences (two per source Cartan)
    print("    --- six explicit isomorphisms (O_L-basis -> Z^4-basis) ---")
    shown = Counter()
    for (ci, M), g in iso.items():
        if g is None or shown[ci] >= 2:
            continue
        v, T, dT = g
        shown[ci] += 1
        print(f"    cartan #{ci}, M rows {tuple(M)}")
        print(f"      v = {v}, det T = {dT}")
        print(f"      T columns (v, Mv, M^2v, M^3v) = {tuple(tp(T))}")
        print(f"      verified: T^T C T = G  and  T Lam = M T (entry-for-entry)")
    checks["six_explicit_examples_printed"] = sum(shown.values()) == 6

    print("=== independent_lattice_ideal_lattice (adversarial, fresh) ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
