#!/usr/bin/env python
"""
claim 2.3 (investigation 2, round 2): canonicity of the E^3 splitting of Jac(X(7)).

Pre-registered question (status_board.md): does the isogeny decomposition
Jac(X(7)) ~ E^3 admit a CANONICAL choice of the three factors (from
cusps / level structure / Atkin-Lehner), or is the choice noncanonical?
The pre-registration called the latter alternative a ``torsor'', but
the subgroup census below refines it to a noncanonical two-orbit
G-set.  In either case, the no-choice outcome gives deflation (joins
the inert-convention list); a canonical choice would give genuine
generation-candidate structure.

Inputs read from the literature (FLS = Fite--Lorenzo Garcia--Sutherland,
arXiv:1712.07105, Res. Math. Sci. 5 (2018)):

  * Prop 3.1 proof: ONE explicit map phi_7 : C_7^0 -> E_7^0 plus the
    argument "S_4 has no faithful representation whose irreducible
    constituents have degrees <= 2" forces Jac(C_7^0) ~ B x E_7^0 and,
    iterated, ~ (E_7^0)^3.  The S_4 used is a subgroup of
    Aut((C_7^0)_M), M = Q(sqrt-7) (NOT of the Q-automorphisms); the
    descent to Q is abstract, via CM: E ox chi ~ E for the quadratic
    character chi of M.  No three distinguished quotients appear.
  * Lemma 3.18 + (3.10)/(3.11): the identification
    Omega^1(C^0_M) ~= Omega^1((E^0_M)^3) sends the coordinate basis
    W_1, W_2, W_3 to omega_1, omega_2, omega_3 -- i.e. the "three
    copies" of E are a CHOICE of basis of Omega^1(C^0), nothing more.
  * (3.13): in that basis G = PSL(2,7) acts on
    Hom(E^0_M, Jac(C^0_M)) ox Q via A_s (permutation), A_t, A_u in
    GL_3(M) with trace = chi_3, the Klein triplet character (their
    Lemma 3.5 / Table 3b): the IRREDUCIBLE 3-dim rep, not a
    permutation rep.
  * Definition 3.4: G_{C_7^0} = Aut((C_7^0)_M) x| Gal(M/Q) has GAP id
    <336, 208>, i.e. is PGL(2,7): Galois conjugation acts on G as an
    OUTER automorphism.

This script verifies from scratch everything decidable by computation.

  PART A  (pure group theory, PSL(2,7) on P^1(F_7)):
    A1. |G| = 168; class sizes (1,21,24,24,42,56); G is simple.
    A2. Klein four-subgroups: exactly 14, in TWO G-classes of 7;
        N_G(V4) of order 24 (= S_4), C_G(V4) = V4, N/V4 ~= S_3 acting
        faithfully+transitively on the three involutions.
    A3. S_3-subgroups: exactly 28, ONE G-class; N_G(S3) = S3,
        C_G(S3) = 1; the inner action permutes the three involutions
        of S3 as the full S_3.
    A4. G simple => no nontrivial hom G -> S_3 => no G-stable
        3-labelling of anything (factors, cusps, ...).
    A5. PGL(2,7)-conjugation (= the Galois/outer action for the FLS
        model, their Def. 3.4) FUSES the two V4-classes and preserves
        the single S3-class.

  PART B  (exact linear algebra over M = Q(sqrt-7), FLS matrices):
    the lambda3 unit. A_s, A_t, A_u generate a 168-element group with trace
        character (3,-1,0,1,alpha,abar); A_u^7 = 1 honestly in GL_3.
    the dictionary unit. The RATIONAL-entry subgroup is exactly <A_s, A_t> ~= S_3
        (order 6): the Q-automorphism group of the FLS model is S_3,
        not S_4 (their "S_4" lives over M).
    the Clifford unit. dim H^1(X)^H for H = C2, C3, C4, V4, S3, C7, S4:
        (2, 2, 2, 0, 0, 0, 0) => elliptic quotients arise exactly
        from C2 (deg 2), C3 (deg 3), C4 (deg 4).
    the McKay unit. The RATIONAL involutions do NOT split the Jacobian: for the
        three (pairwise non-commuting) involutions t_1, t_2, t_3 of
        the rational S_3, the fixed lines U^{t_i} are COPLANAR
        (det = 0).  Representation theory explains it:
        U|_{S3} = sign + std (multiplicities (0,1,1) verified by
        characters), and each U^{t_i} lies inside the single 2-dim
        std constituent.  So the three rational degree-2 elliptic
        quotients X/t_i span only an abelian SURFACE inside Jac up to
        isogeny — there is NO geometric quotient splitting of
        Jac(C_7^0) defined over Q.  (This is exactly why FLS's
        Prop 3.1 descent to Q must be abstract.)
    the selector unit. Splittings from involution triples exist iff the involutions
        COMMUTE (V4-type): the three nontrivial V4-character
        eigenspaces are 1-dim, independent, trivial part 0.  No V4
        has all three involutions rational (consistent with A5:
        Galois, acting as an outer element, swaps the two
        V4-classes) — V4-splittings live over M only.  Stabilizer of
        a V4-splitting inside G is exactly N_G(V4) = S_4 (24 of 168),
        acting on the three labels through the FULL S_3 with
        label-fixing kernel V4; u_7 maps no factor-line to a
        factor-line.
    the Schur unit. U is G-irreducible over M (<chi,chi> = 1): no G-stable line
        exists at all, so ANY three-factor splitting whatsoever has a
        nontrivial G-orbit — a G-compatible canonical splitting is
        impossible on irreducibility grounds alone.

  PART C  (finite-field checks; split primes):
    C1. #C_7^0(F_p) = p + 1 - 3 a_p(E_7^0) for p = 11, 23, 29, 37
        (the cube-of-E isogeny over Q on point counts; p = 11, 23
        give count 0).
    C2. The FLS map phi_7 sends C_7^0(F_p) to E_7^0(F_p); generic
        fiber 2 => deg(phi_7) = 2 (p = 29, 37).
    C3. Its deck involution, found inside the full 168 (reduced
        mod p), is RATIONAL and lies in the S_3 = <s_7, t_7>: FLS's
        one written-down map is the quotient by ONE of the three
        rational involutions — a choice even there.

Verdict printed at the end and mirrored in NOTES.md.

Run:  ../../.venv/bin/python cert_rayclass_e3_canonicity.py
"""

import itertools
import sys

import sympy as sp

CHECKS = []


def check(name, ok):
    CHECKS.append((name, bool(ok)))
    print(("PASS" if ok else "FAIL"), "-", name)


# ----------------------------------------------------------------------
# PART A: PSL(2,7) as permutations of P^1(F_7) = {0..6, inf=7}
# ----------------------------------------------------------------------
print("=" * 72)
print("PART A: group theory of G = PSL(2,7)")
print("=" * 72)

P = list(range(8))
INF = 7


def moebius(a, b, c, d):
    perm = []
    for x in P:
        if x == INF:
            num, den = a, c
        else:
            num, den = (a * x + b) % 7, (c * x + d) % 7
        perm.append(INF if den % 7 == 0 else (num * pow(den, 5, 7)) % 7)
    return tuple(perm)


squares = {(x * x) % 7 for x in range(1, 7)}

psl, pgl = set(), set()
for a, b, c, d in itertools.product(range(7), repeat=4):
    det = (a * d - b * c) % 7
    if det == 0:
        continue
    g = moebius(a, b, c, d)
    pgl.add(g)
    if det in squares:
        psl.add(g)
psl, pgl = sorted(psl), sorted(pgl)
check("A0: |PSL(2,7)| = 168, |PGL(2,7)| = 336", len(psl) == 168 and len(pgl) == 336)

IDENT = tuple(P)


def pmul(g, h):
    return tuple(g[h[x]] for x in P)


def pinv(g):
    out = [0] * 8
    for x in P:
        out[g[x]] = x
    return tuple(out)


def porder(g):
    n, h = 1, g
    while h != IDENT:
        h = pmul(h, g)
        n += 1
    return n


psl_set = set(psl)
classes, seen = [], set()
for g in psl:
    if g in seen:
        continue
    cl = {pmul(h, pmul(g, pinv(h))) for h in psl}
    seen |= cl
    classes.append(cl)
check("A1a: class sizes = [1,21,24,24,42,56]",
      sorted(len(c) for c in classes) == [1, 21, 24, 24, 42, 56])

one_class = [c for c in classes if IDENT in c][0]
others = [c for c in classes if IDENT not in c]
normal_found = []
for r in range(1, len(others) + 1):
    for combo in itertools.combinations(others, r):
        n = 1 + sum(len(c) for c in combo)
        if n < 168 and 168 % n == 0:
            u = set(one_class)
            for c in combo:
                u |= c
            if all(pmul(x, y) in u for x in u for y in u):
                normal_found.append(n)
check("A1b: G is simple", not normal_found)

invols = [g for g in psl if porder(g) == 2]
check("A2a: 21 involutions (single class)", len(invols) == 21)

# --- Klein four-subgroups
v4s = set()
for i, w1 in enumerate(invols):
    for w2 in invols[i + 1:]:
        if pmul(w1, w2) == pmul(w2, w1):
            w3 = pmul(w1, w2)
            if w3 != IDENT and porder(w3) == 2:
                v4s.add(frozenset({IDENT, w1, w2, w3}))
v4s = sorted(v4s, key=sorted)
check("A2b: exactly 14 Klein four-subgroups", len(v4s) == 14)

v4orbits, seenv = [], set()
for V in v4s:
    if V in seenv:
        continue
    orb = {frozenset(pmul(h, pmul(g, pinv(h))) for g in V) for h in psl}
    seenv |= orb
    v4orbits.append(orb)
check("A2c: two G-classes of V4, sizes [7,7]",
      sorted(len(o) for o in v4orbits) == [7, 7])

ok_norm = ok_cent = ok_s3act = True
for V in v4s:
    N = [h for h in psl if frozenset(pmul(h, pmul(g, pinv(h))) for g in V) == V]
    C = [h for h in psl if all(pmul(h, g) == pmul(g, h) for g in V)]
    ok_norm &= len(N) == 24
    ok_cent &= set(C) == set(V)
    vs = sorted(V - {IDENT})
    perms = {tuple(vs.index(pmul(h, pmul(v, pinv(h)))) for v in vs) for h in N}
    ok_s3act &= len(perms) == 6
check("A2d: N_G(V4) = 24 (S4) for all 14", ok_norm)
check("A2e: C_G(V4) = V4", ok_cent)
check("A2f: N/V4 acts on the 3 involutions as the FULL S3", ok_s3act)
check("A2g: the V4-splitting action has two orbits and is not free",
      len(v4orbits) == 2 and all(len(o) == 7 for o in v4orbits) and ok_norm)

# --- S3-subgroups: sets {1, t1,t2,t3, c, c^2} generated by C3 + inverting invol
c3s = set()
for g in psl:
    if porder(g) == 3:
        c3s.add(frozenset({IDENT, g, pmul(g, g)}))
check("A3a: 28 subgroups C3 (Sylow count)", len(c3s) == 28)

s3s = set()
for C3 in c3s:
    c = next(g for g in C3 if g != IDENT)
    for w in invols:
        if pmul(w, pmul(c, w)) == pinv(c):
            s3s.add(frozenset(C3 | {w, pmul(c, w), pmul(pmul(c, c), w)}))
check("A3b: exactly 28 subgroups S3", len(s3s) == 28)

s3orbits, seens = [], set()
for S in s3s:
    if S in seens:
        continue
    orb = {frozenset(pmul(h, pmul(g, pinv(h))) for g in S) for h in psl}
    seens |= orb
    s3orbits.append(orb)
check("A3c: ONE G-class of S3 (orbit size 28)",
      len(s3orbits) == 1 and len(s3orbits[0]) == 28)

ok_selfnorm = ok_trivcent = ok_faithful = True
for S in list(s3s)[:6]:  # structure identical for all (single class); spot-check 6
    N = [h for h in psl if frozenset(pmul(h, pmul(g, pinv(h))) for g in S) == S]
    C = [h for h in psl if all(pmul(h, g) == pmul(g, h) for g in S)]
    ok_selfnorm &= set(N) == set(S)
    ok_trivcent &= C == [IDENT]
    tv = sorted(g for g in S if porder(g) == 2)
    perms = {tuple(tv.index(pmul(h, pmul(v, pinv(h)))) for v in tv) for h in N}
    ok_faithful &= len(perms) == 6
check("A3d: N_G(S3) = S3 (self-normalizing), C_G(S3) = 1", ok_selfnorm and ok_trivcent)
check("A3e: S3 permutes its own 3 involutions as the FULL S3 (faithful labels)",
      ok_faithful)

check("A4: G simple => no nontrivial hom G -> S3 => no G-stable 3-labelling",
      not normal_found)

g_out = next(g for g in pgl if g not in psl_set)
fusedV = {frozenset(pmul(g_out, pmul(v, pinv(g_out))) for v in V) for V in v4orbits[0]}
fusedS = {frozenset(pmul(g_out, pmul(v, pinv(g_out))) for v in S) for S in s3s}
check("A5a: an outer (PGL) element maps V4-class 1 onto V4-class 2",
      fusedV == v4orbits[1])
check("A5b: the outer action preserves the single S3-class", fusedS == s3s)

# ----------------------------------------------------------------------
# PART B: FLS triplet matrices over M = Q(sqrt-7)
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("PART B: exact M-linear algebra (FLS (3.13) triplet matrices)")
print("=" * 72)

r7 = sp.sqrt(-7)
aa = (-1 + r7) / 2
abar = (-1 - r7) / 2

As = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
At = sp.Rational(1, 7) * sp.Matrix([[-3, -6, 2], [-6, 2, -3], [2, -3, -6]])
Au = sp.expand(sp.Rational(1, 7) * sp.Matrix([
    [2 + 4 * aa, 4 + aa, 1 + 2 * aa],
    [4 + aa, 1 + 2 * aa, -5 - 3 * aa],
    [1 + 2 * aa, -5 - 3 * aa, -3 + aa],
]))
I3 = sp.eye(3)

check("B1a: As^3 = At^2 = I and Au^7 = I (honest orders in GL_3(M))",
      sp.expand(As ** 3) == I3 and sp.expand(At ** 2) == I3
      and sp.expand(Au ** 7) == I3)


def mkey(M):
    return tuple(sp.nsimplify(sp.expand(x)) for x in M)


def gen_group(gens):
    elems = {mkey(I3): I3}
    frontier = [I3]
    while frontier:
        new = []
        for E in frontier:
            for g in gens:
                F = sp.expand(g * E)
                k_ = mkey(F)
                if k_ not in elems:
                    elems[k_] = F
                    new.append(F)
        frontier = new
    return list(elems.values())


group = gen_group([As, At, Au])
check("B1b: <As, At, Au> has exactly 168 elements", len(group) == 168)

trace_mult = {}
for M in group:
    t = sp.nsimplify(sp.expand(M.trace()))
    trace_mult[t] = trace_mult.get(t, 0) + 1
check("B1c: trace character (3,-1,0,1,alpha,abar), sizes (1,21,56,42,24,24)",
      trace_mult == {sp.Integer(3): 1, sp.Integer(-1): 21, sp.Integer(0): 56,
                     sp.Integer(1): 42, sp.nsimplify(aa): 24,
                     sp.nsimplify(abar): 24})


def is_rational(M):
    return all(sp.im(sp.nsimplify(x)) == 0 for x in M)


rational_sub = [M for M in group if is_rational(M)]
s3mat = gen_group([As, At])
check("B2a: <As, At> ~= S3 (order 6; (st)^2 = 1) — NOT S4",
      len(s3mat) == 6 and sp.expand((As * At) ** 2) == I3)
check("B2b: the rational-entry subgroup of the 168 is EXACTLY <As, At> = S3 "
      "(Q-automorphism group of the FLS model is S3; their S4 lives over M)",
      len(rational_sub) == 6 and {mkey(M) for M in rational_sub}
      == {mkey(M) for M in s3mat})


def chiH1(M):
    t = sp.expand(M.trace())
    return sp.expand(t + t.conjugate())


def fixed_dim_H1(subgroup):
    return sp.nsimplify(sp.expand(sum(chiH1(M) for M in subgroup) / len(subgroup)))


# subgroups in the matrix group
Cs = [I3, As, sp.expand(As ** 2)]
Ct = [I3, At]
Cu = [sp.expand(Au ** i) for i in range(7)]

mat_invols = [M for M in group if mkey(M) != mkey(I3) and sp.expand(M * M) == I3]
check("B3a: 21 involutions in the matrix group, each with tr(H^1) = -2 "
      "(Lefschetz: 4 fixed points; RH => genus of X/v = 1)",
      len(mat_invols) == 21
      and all(sp.nsimplify(chiH1(M)) == -2 for M in mat_invols))

# a V4 inside the matrix group
V4 = None
for w1, w2 in itertools.combinations(mat_invols, 2):
    if sp.expand(w1 * w2) == sp.expand(w2 * w1):
        w3 = sp.expand(w1 * w2)
        if mkey(w3) != mkey(I3):
            V4 = [I3, w1, w2, w3]
            break
check("B3b: found a V4 in the matrix group", V4 is not None)

# a C4: element of order 4
c4gen = next(M for M in group
             if sp.expand(M ** 2) != I3 and sp.expand(M ** 4) == I3)
C4 = [sp.expand(c4gen ** i) for i in range(4)]

# an S4 = normalizer of V4: generate from V4 plus normalizing elements
v4keys = {mkey(M) for M in V4}
normalizers = [M for M in group
               if all(mkey(sp.expand(M * W * M.inv())) in v4keys for W in V4)]
check("B3c: N(V4) in the matrix group has order 24 (= S4)", len(normalizers) == 24)

dims = {
    "C2": fixed_dim_H1(Ct), "C3": fixed_dim_H1(Cs), "C4": fixed_dim_H1(C4),
    "V4": fixed_dim_H1(V4), "S3": fixed_dim_H1(s3mat), "C7": fixed_dim_H1(Cu),
    "S4": fixed_dim_H1(normalizers),
}
print("   dim H^1(X)^H (= 2 * genus X/H):", {k: str(v) for k, v in dims.items()})
check("B3d: dim H^1 invariants: C2:2, C3:2, C4:2, V4:0, S3:0, C7:0, S4:0 "
      "(elliptic quotients exactly from C2, C3, C4; degrees 2, 3, 4)",
      dims == {"C2": 2, "C3": 2, "C4": 2, "V4": 0, "S3": 0, "C7": 0, "S4": 0})

# ---- the McKay unit: the rational involutions do NOT split the Jacobian ---------
t1 = At
t2 = sp.expand(As * At * As.inv())
t3 = sp.expand(As ** 2 * At * As.inv() ** 2)
check("B4a: t1, t2, t3 (the 3 involutions of the rational S3) are rational, "
      "pairwise non-commuting (NOT a V4)",
      all(is_rational(T) and sp.expand(T * T) == I3 for T in (t1, t2, t3))
      and all(sp.expand(A * B) != sp.expand(B * A)
              for A, B in itertools.combinations((t1, t2, t3), 2)))


def plus_space(T):
    return (T - I3).nullspace()  # fixed space of the involution on U


L = [plus_space(T) for T in (t1, t2, t3)]
check("B4b: each U^{t_i} is 1-dimensional", all(len(l) == 1 for l in L))
lines = [sp.expand(l[0]) for l in L]
Mstack = sp.Matrix.hstack(*lines)
check("B4c: the three rational fixed lines are COPLANAR (det = 0): the "
      "rational involution quotients do NOT give a splitting of Jac over Q",
      sp.simplify(Mstack.det()) == 0)
check("B4c': rank of the span is 2 (the three elliptic curves X/t_i span "
      "an abelian surface up to isogeny, not Jac)",
      Mstack.rank() == 2)

# rep-theoretic reason: U|_{S3} = sign + std
def s3_mult(char_vals):
    """multiplicity of an S3-irreducible in U|_{S3}; s3mat elements sorted
    by order: 1 identity, 3 involutions, 2 three-cycles."""
    tot = 0
    for M in s3mat:
        o = 1
        Q = M
        while sp.expand(Q) != I3:
            Q = sp.expand(Q * M)
            o += 1
        tot += sp.expand(M.trace()) * char_vals[o]
    return sp.nsimplify(sp.expand(tot / 6))

# character value dictionaries keyed by element order (1, 2, 3)
mult_triv = s3_mult({1: 1, 2: 1, 3: 1})
mult_sign = s3_mult({1: 1, 2: -1, 3: 1})
mult_std = s3_mult({1: 2, 2: 0, 3: -1})
check("B4d: U|_{S3} = 0*triv + 1*sign + 1*std (so all three U^{t_i} lie "
      "in the single 2-dim std constituent — coplanarity is forced)",
      (mult_triv, mult_sign, mult_std) == (0, 1, 1))

# ---- the selector unit: the V4-type splitting (over M only) -------------------------
rationalV4s = []
for w1, w2 in itertools.combinations(mat_invols, 2):
    if sp.expand(w1 * w2) == sp.expand(w2 * w1):
        w3 = sp.expand(w1 * w2)
        if mkey(w3) != mkey(I3) and all(is_rational(W) for W in (w1, w2, w3)):
            rationalV4s.append((w1, w2))
check("B5a: NO V4 with all three involutions rational exists "
      "(V4-splittings are not definable over Q for this model — "
      "consistent with A5a: Galois swaps the two V4-classes)",
      not rationalV4s)

w1, w2 = V4[1], V4[2]


def eig_line(vA, vB, eA, eB):
    return sp.Matrix.vstack(vA - eA * I3, vB - eB * I3).nullspace()


eigs = [eig_line(w1, w2, 1, -1), eig_line(w1, w2, -1, 1), eig_line(w1, w2, -1, -1)]
triv = eig_line(w1, w2, 1, 1)
check("B5b: V4-eigenspaces on U have dims (1,1,1), trivial part 0",
      [len(e) for e in eigs] == [1, 1, 1] and len(triv) == 0)

vlines = [sp.expand(e[0]) for e in eigs]
check("B5b': the three V4-eigenlines are INDEPENDENT (det != 0): commuting "
      "involutions DO give an isogeny splitting U = L1 + L2 + L3",
      sp.simplify(sp.Matrix.hstack(*vlines).det()) != 0)


def vline_image(Mmat, vec):
    w = sp.expand(Mmat * vec)
    for j, l in enumerate(vlines):
        if sp.simplify(w[0] * l[1] - w[1] * l[0]) == 0 \
           and sp.simplify(w[0] * l[2] - w[2] * l[0]) == 0 \
           and sp.simplify(w[1] * l[2] - w[2] * l[1]) == 0:
            return j
    return None


vstab = [M for M in group if None not in [vline_image(M, l) for l in vlines]]
vstab_perms = {tuple(vline_image(M, l) for l in vlines) for M in vstab}
vfixers = [M for M in vstab
           if tuple(vline_image(M, l) for l in vlines) == (0, 1, 2)]
v4keys_b5 = {mkey(M) for M in V4}
normals_b5 = {mkey(M) for M in group
              if all(mkey(sp.expand(M * W * M.inv())) in v4keys_b5 for W in V4)}
check("B5c: stabilizer of a V4-splitting has order 24 and EQUALS N_G(V4) = S4, "
      "acting on labels via the full S3 with label-fixing kernel of order 4",
      len(vstab) == 24 and len(vstab_perms) == 6 and len(vfixers) == 4
      and {mkey(M) for M in vstab} == normals_b5)

perm_u_v4 = [vline_image(Au, l) for l in vlines]
check("B5d: u_7 maps NO V4-factor-line to a factor-line",
      perm_u_v4 == [None, None, None])

# ---- the Schur unit: irreducibility kills any G-compatible splitting -------------
inner = sp.nsimplify(sp.expand(
    sum(M.trace() * M.trace().conjugate() for M in group) / 168))
check("B6: <chi_U, chi_U> = 1 (U irreducible over M) — no G-stable line, "
      "hence no G-invariant three-factor splitting can exist", inner == 1)

# ----------------------------------------------------------------------
# PART C: the FLS map phi_7 over F_p; cube-of-E point counts
# ----------------------------------------------------------------------
print()
print("=" * 72)
print("PART C: phi_7 over F_p — degree, deck involution; #C = p+1-3a_p")
print("=" * 72)


def curve_points_C(p):
    pts = []
    reps = [(1, y, z) for y in range(p) for z in range(p)] + \
           [(0, 1, z) for z in range(p)] + [(0, 0, 1)]
    for x, y, z in reps:
        f = (x**4 + y**4 + z**4
             + 6 * (x * y**3 + y * z**3 + z * x**3)
             - 3 * (x*x*y*y + y*y*z*z + z*z*x*x)
             + 3 * x * y * z * (x + y + z)) % p
        if f == 0:
            pts.append((x, y, z))
    return pts


def E_points_count(p):
    """#E_7^0(F_p), E_7^0 : y^2 = x^3 - 1715x + 33614 (proj., with O)."""
    n = 1
    for x in range(p):
        rhs = (x**3 - 1715 * x + 33614) % p
        if rhs == 0:
            n += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            n += 2
    return n


def on_E(p, X, Y, Z):
    return (Y * Y * Z - (X**3 - 1715 * X * Z * Z + 33614 * Z**3)) % p == 0


def phi7(p, x, y, z):
    s = (x + y + z) % p
    X = (-7 * s * (3 * x - y - 9 * z)) % p
    Y = (4 * 49 * (-x * x - 3 * x * y - x * z + 2 * z * z)) % p
    Z = (s * s) % p
    if X == 0 and Y == 0 and Z == 0:
        return None
    return (X, Y, Z)


def norm_proj(p, pt):
    for c in pt:
        if c % p:
            inv = pow(c, p - 2, p)
            return tuple((u * inv) % p for u in pt)
    return None


def sqrt_mod(n, p):
    n %= p
    for r in range(p):
        if (r * r) % p == n:
            return r
    return None


def group168_mod_p(p):
    """All 168 projective matrices mod p, from s7, t7, u7; also return
    the subset coming from <s7, t7> (the rational S3)."""
    s_ = ((0, 1, 0), (0, 0, 1), (1, 0, 0))  # acts on coords [x:y:z] -> [y:z:x]
    t_ = ((-3, -6, 2), (-6, 2, -3), (2, -3, -6))
    r = sqrt_mod(-7, p)
    a_ = ((-1 + r) * pow(2, p - 2, p)) % p
    u_ = ((-2 % p, a_, -1 % p),
          (a_, -1 % p, (1 - a_) % p),
          (-1 % p, (1 - a_) % p, (-(1 + a_)) % p))

    def red(M):
        return tuple(tuple(c % p for c in row) for row in M)

    def mul(A, B):
        return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) % p
                           for j in range(3)) for i in range(3))

    def projnorm(M):
        flat = [c for row in M for c in row]
        lead = next(c for c in flat if c)
        inv = pow(lead, p - 2, p)
        return tuple(tuple((c * inv) % p for c in row) for row in M)

    def close(gens):
        idm = projnorm(((1, 0, 0), (0, 1, 0), (0, 0, 1)))
        seen = {idm}
        frontier = [idm]
        while frontier:
            new = []
            for E in frontier:
                for g in gens:
                    F = projnorm(mul(g, E))
                    if F not in seen:
                        seen.add(F)
                        new.append(F)
            frontier = new
        return seen

    gens_st = [projnorm(red(s_)), projnorm(red(t_))]
    gens_all = gens_st + [projnorm(red(u_))]
    return close(gens_all), close(gens_st)


for p in (11, 23, 29, 37):
    Cpts = curve_points_C(p)
    NE = E_points_count(p)
    ap = p + 1 - NE
    check(f"C1 (p={p}): #C(F_{p}) = {len(Cpts)} = {p}+1-3*a_p with "
          f"a_p(E) = {ap} (cube-of-E over Q on point counts)",
          len(Cpts) == p + 1 - 3 * ap)

for p in (29, 37):
    Cpts = curve_points_C(p)
    imgs = {}
    ok_on_E, base_pts = True, 0
    for pt in Cpts:
        im = phi7(p, *pt)
        if im is None:
            base_pts += 1
            continue
        if not on_E(p, *im):
            ok_on_E = False
        imgs.setdefault(norm_proj(p, im), []).append(pt)
    check(f"C2a (p={p}): phi_7(C(F_{p})) subset E(F_{p}) "
          f"({len(Cpts)} pts, {base_pts} base pts)", ok_on_E)
    fibers = sorted(len(v) for v in imgs.values())
    check(f"C2b (p={p}): generic fiber size 2 => deg(phi_7) = 2",
          max(set(fibers), key=fibers.count) == 2 and all(f <= 2 for f in fibers))

    all168, st6 = group168_mod_p(p)
    check(f"C3a (p={p}): mod-p groups have orders 168 and 6",
          len(all168) == 168 and len(st6) == 6)

    deck = []
    for M in sorted(all168):
        agree = True
        for (x, y, z) in Cpts:
            gx = ((M[0][0] * x + M[0][1] * y + M[0][2] * z) % p,
                  (M[1][0] * x + M[1][1] * y + M[1][2] * z) % p,
                  (M[2][0] * x + M[2][1] * y + M[2][2] * z) % p)
            a1, a2 = phi7(p, *gx), phi7(p, x, y, z)
            if a1 is None or a2 is None:
                continue
            if norm_proj(p, a1) != norm_proj(p, a2):
                agree = False
                break
        if agree:
            deck.append(M)
    check(f"C3b (p={p}): deck group of phi_7 = {{1, v}} with v an involution "
          f"of the RATIONAL S3 = <s7, t7>",
          len(deck) == 2 and all(M in st6 for M in deck))

print()
print("=" * 72)
n_pass = sum(1 for _, ok in CHECKS if ok)
print(f"TOTAL: {n_pass}/{len(CHECKS)} checks pass")
print("=" * 72)
print("""
VERDICT (H2.3, per the pre-registered rule): NONCANONICAL TWO-ORBIT
G-SET — deflation.

Exact structural statement:

1. The only geometric (quotient-constructed) three-factor splittings
   of Jac(X(7)) ~ E^3 are the V4-type ones: pick a Klein
   four-subgroup V4 < G = PSL(2,7); the three nontrivial
   V4-character eigenspaces of H^1 are the factors (each = H^1 of
   the deg-2 quotient X/v_i by one of the three COMMUTING
   involutions).  There are 14 such V4, in TWO G-classes of 7, and
   G acts transitively on each class.  A chosen V4 has stabilizer
   N_G(V4) = S4, so the action on the 14 V4-splittings is neither
   free nor transitive: it is a noncanonical two-orbit G-set, not a
   torsor.  Non-commuting involution triples
   do NOT split: for the rational S3 of the FLS model the three
   fixed lines are coplanar (U|_S3 = sign + std), so the three
   rational elliptic quotients span only an abelian surface.
2. Over Q the splitting is INVISIBLE geometrically: Aut_Q(C_7^0) =
   S3 = <s7, t7> (order 6; the "S4" of FLS exists only over
   M = Q(sqrt-7)); Galois acts on Aut(C_M) as an OUTER automorphism
   (G_{C^0} = PGL(2,7), FLS Def 3.4) and therefore SWAPS the two
   V4-classes — no V4-splitting is Galois-stable, and indeed no V4
   has rational involutions.  FLS's Q-isogeny Jac ~ (E_7^0)^3
   (Prop 3.1) is correspondingly abstract: one deg-2 quotient map
   phi_7 (deck involution = one of the three rational involutions;
   verified mod 29, 37) + S4-representation theory over M + CM
   descent (E ox chi ~ E).  Their "three copies of E" are a basis
   choice of Omega^1 (Lemma 3.18, (3.10)-(3.11)) — a convention.
3. No canonical choice exists, and none can: U = H^1 is
   G-irreducible over M (<chi,chi> = 1), so no line — a fortiori no
   splitting — is G-stable; G is simple, so it has no nontrivial
   map to S3 and no transitive G-set involved (24 cusps, 14 V4's)
   admits a G-equivariant 3-labelling.  Aut(X(7)) = G exactly
   (Hurwitz bound attained), so there is no extra Atkin-Lehner-type
   symmetry outside G to canonicalize with.
4. Generation labels are maximally G-incompatible: the stabilizer of
   a chosen V4-splitting-as-a-set is N_G(V4) = S4 (24 of 168
   elements), permuting the three labels through the FULL S3 with
   label-fixing kernel V4; the order-7 element u7 maps no factor to
   any factor.
=> "generations from the three E-factors" joins the inert-convention
   list: the isogeny Jac ~ E^3 exists over Q, but the three factors
   are unordered, isomorphic, and chosen from a noncanonical G-set
   of splittings (two G-orbits, with no G-fixed member) that is not
   even Galois-stable; every surviving symmetry mixes the labels
   completely.
""")
sys.exit(0 if n_pass == len(CHECKS) else 1)
