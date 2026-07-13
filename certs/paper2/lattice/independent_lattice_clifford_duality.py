#!/usr/bin/env python3
"""the Clifford unit twin - claim 5: duality action on the H^1 free layer, both transports.

CLAIM: under the publication conventions (cert_3_5: ORIENTED-CHAIN transport
(p,L) |-> -(L^perp, p^perp) and PLAIN-PERMUTATION transport
(p,L) |-> +(L^perp, p^perp)), the canonical duality action on the free layer
Z^4 of H^1 of the fixed-sector transporter category has determinant +1 as an
isometry of C in BOTH conventions.

FRESH implementation from first principles: own Fano/Heawood build (row-major
matrices, own subgroup representatives = lexicographic minima of each
conjugacy class), own transporter category and bar complex, own integer
kernel (HNF trick) and Smith form.  Only the two transport conventions are
taken from the paper cert (they are the specification to test).

The 'isometry of C' clause is decided basis-independently: the free-layer
duality involution F is integrally conjugated into O(C) by explicitly
constructing an F-invariant even integral form S with det -3, signature
(3,1) and a unimodular congruence P^T S P = C via A2+U frames on both sides;
then J = P^(-1) F P is an isometry of C integrally conjugate to F, and
det J = det F.  Both conventions differ by a global sign, and det(-F)=det(F)
in rank 4; both determinants are computed explicitly.
"""
from __future__ import annotations

import itertools
import os
import sys
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_lattice_clifford_twin import check, int_kernel, snf_with_transforms  # noqa: E402

CHECKS = {}
x = sp.symbols("x")

# ===========================================================================
print("--- fresh Fano / Heawood / G build ---")
# ===========================================================================

VECS = [v for v in itertools.product((0, 1), repeat=3) if any(v)]
POINTS = list(VECS)


def vadd(a, b):
    return tuple(p ^ q for p, q in zip(a, b))


LINES = sorted({frozenset((a, b, vadd(a, b)))
                for a, b in itertools.combinations(POINTS, 2)},
               key=lambda L: sorted(L))
check(CHECKS, "seven_points_seven_lines", len(POINTS) == 7 and len(LINES) == 7)

# G as row-major 3x3 matrices over F2 (tuple of rows)
def rows_apply(g, v):
    return tuple(sum(g[i][j] * v[j] for j in range(3)) % 2 for i in range(3))


ALL = []
for r0 in VECS:
    for r1 in VECS:
        if r1 == r0:
            continue
        sp2 = {(0, 0, 0), r0, r1, vadd(r0, r1)}
        for r2 in VECS:
            if r2 in sp2:
                continue
            ALL.append((r0, r1, r2))
G = ALL
check(CHECKS, "G_order_168", len(G) == 168)
ID = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def mmul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3)) % 2
                       for j in range(3)) for i in range(3))


def transpose(g):
    return tuple(tuple(g[j][i] for j in range(3)) for i in range(3))


def order_of(g):
    y, n = g, 1
    while y != ID:
        y = mmul(y, g)
        n += 1
    return n


INV = {}
for g in G:
    y = g
    while mmul(y, g) != ID:
        y = mmul(y, g)
    INV[g] = y if order_of(g) > 1 else g
INV[ID] = ID
check(CHECKS, "inverses_ok", all(mmul(g, INV[g]) == ID for g in G))

EDGES = [(p, L) for p in POINTS for L in LINES if p in L]
EIDX = {e: i for i, e in enumerate(EDGES)}
check(CHECKS, "heawood_21_edges", len(EDGES) == 21)


def line_image(g, L):
    return frozenset(rows_apply(g, q) for q in L)


def edge_perm(g):
    return [EIDX[(rows_apply(g, p), line_image(g, L))] for (p, L) in EDGES]


PERM = {g: edge_perm(g) for g in G}

# integer boundary (line-end +1, point-end -1) and Steinberg lattice
VERTS = [("P", p) for p in POINTS] + [("L", L) for L in LINES]
VIDX = {v: i for i, v in enumerate(VERTS)}
D = [[0] * 21 for _ in range(14)]
for j, (p, L) in enumerate(EDGES):
    D[VIDX[("L", L)]][j] += 1
    D[VIDX[("P", p)]][j] -= 1
St_vecs = int_kernel(D)
check(CHECKS, "steinberg_rank_8", len(St_vecs) == 8)
B_St = sp.Matrix(St_vecs).T          # 21 x 8


def perm_apply_vec(perm, u):
    out = [0] * 21
    for i in range(21):
        out[perm[i]] = u[i]
    return out


# ===========================================================================
print("--- eight fixed-sector objects (own lexicographic representatives) ---")
# ===========================================================================

def closure(gens):
    seen = {ID}
    frontier = [ID]
    while frontier:
        nxt = []
        for h in frontier:
            for g0 in gens:
                y = mmul(h, g0)
                if y not in seen:
                    seen.add(y)
                    nxt.append(y)
        frontier = nxt
    return frozenset(seen)


def conj_sub(g, H):
    gi = INV[g]
    return frozenset(mmul(mmul(g, h), gi) for h in H)


def lex_min_rep(H):
    """Lexicographically minimal conjugate of H (canonical class rep)."""
    best = None
    for g in G:
        Hc = tuple(sorted(conj_sub(g, H)))
        if best is None or Hc < best:
            best = Hc
    return frozenset(best)


inv2 = [g for g in G if order_of(g) == 2]
o3 = [g for g in G if order_of(g) == 3]
o4 = [g for g in G if order_of(g) == 4]
o7 = [g for g in G if order_of(g) == 7]

sub = {}
sub["C2"] = lex_min_rep(closure([inv2[0]]))
sub["C3"] = lex_min_rep(closure([o3[0]]))
sub["C4"] = lex_min_rep(closure([o4[0]]))
sub["C7"] = lex_min_rep(closure([o7[0]]))

v4_classes = []
seen_v4 = set()
for a, b in itertools.combinations(inv2, 2):
    if mmul(a, b) == mmul(b, a):
        H = closure([a, b])
        if len(H) == 4 and H not in seen_v4:
            rep = lex_min_rep(H)
            if rep not in [r for r in v4_classes]:
                v4_classes.append(rep)
            seen_v4.add(H)
v4_classes = sorted(set(v4_classes), key=lambda H: tuple(sorted(H)))
check(CHECKS, "exactly_two_V4_classes", len(v4_classes) == 2)
sub["V4a"], sub["V4b"] = v4_classes[0], v4_classes[1]

s3 = None
for a in o3:
    for tt in inv2:
        H = closure([a, tt])
        if len(H) == 6:
            s3 = H
            break
    if s3:
        break
sub["S3"] = lex_min_rep(s3)

d8 = None
for a in o4:
    for tt in inv2:
        H = closure([a, tt])
        if len(H) == 8:
            d8 = H
            break
    if d8:
        break
sub["D8"] = lex_min_rep(d8)

NAMES = ["C2", "C3", "C4", "V4a", "V4b", "S3", "C7", "D8"]
check(CHECKS, "eight_objects_distinct_orders",
      sorted(len(sub[nm]) for nm in NAMES) == [2, 3, 4, 4, 4, 6, 7, 8])

# fixed sublattices St^A (saturated)
def fixed_basis(A):
    rows = []
    for g in sorted(A):
        if g == ID:
            continue
        pg = PERM[g]
        for k in range(B_St.cols):
            u = [int(B_St[i, k]) for i in range(21)]
            gu = perm_apply_vec(pg, u)
            rows.append([gu[i] - u[i] for i in range(21)])
    # condition on y with x = B_St y:   rows . (B_St y) = 0
    Amat = []
    Bl = [[int(B_St[i, k]) for k in range(8)] for i in range(21)]
    for g in sorted(A):
        if g == ID:
            continue
        pg = PERM[g]
        # (P_g - I) B_St  as 21 x 8
        PB = [[0] * 8 for _ in range(21)]
        for i in range(21):
            for k in range(8):
                PB[pg[i]][k] += Bl[i][k]
        for i in range(21):
            Amat.append([PB[i][k] - Bl[i][k] for k in range(8)])
    ys = int_kernel(Amat)
    cols = []
    for y in ys:
        cols.append([sum(Bl[i][k] * y[k] for k in range(8)) for i in range(21)])
    return sp.Matrix(cols).T if cols else sp.zeros(21, 0)


basis = {nm: fixed_basis(sub[nm]) for nm in NAMES}
dim = {nm: basis[nm].shape[1] for nm in NAMES}
check(CHECKS, "total_C0_dimension_16", sum(dim.values()) == 16)
print(f"      dims: { {nm: dim[nm] for nm in NAMES} }")

# ===========================================================================
print("--- transporter category and bar complex ---")
# ===========================================================================

def transporter_reps(A, B):
    seen, out = set(), []
    for g in G:
        if all(mmul(mmul(g, a), INV[g]) in B for a in A):
            key = frozenset(mmul(b, g) for b in B)
            if key not in seen:
                seen.add(key)
                out.append(g)
    return out


morph = {(a, b): transporter_reps(sub[a], sub[b]) for a in NAMES for b in NAMES}
mor1 = [(a, b, g) for a in NAMES for b in NAMES for g in morph[(a, b)]]


def solve_in_basis(Bmat, vec):
    sol, params = Bmat.gauss_jordan_solve(sp.Matrix(vec))
    assert len(params) == 0 or all(s.free_symbols == set() for s in sol)
    if params:
        sol = sol.subs({pp: 0 for pp in params})
    return sol


def restriction(g, a, b):
    """F([g]: a->b): St^b -> St^a, v -> g^{-1} v, in the chosen bases."""
    Ba, Bb = basis[a], basis[b]
    pj = PERM[INV[g]]
    cols = []
    for k in range(dim[b]):
        u = [int(Bb[i, k]) for i in range(21)]
        gu = perm_apply_vec(pj, u)
        cols.append(solve_in_basis(Ba, gu))
    out = sp.Matrix.hstack(*cols) if cols else sp.zeros(dim[a], 0)
    assert all(sp.Rational(v).q == 1 for v in out)
    return out


Fmat = {(a, b, g): restriction(g, a, b) for (a, b, g) in mor1}

C0 = [(a, i) for a in NAMES for i in range(dim[a])]
C0i = {tp: n for n, tp in enumerate(C0)}
C1 = [(m, i) for m in mor1 for i in range(dim[m[0]])]
C1i = {tp: n for n, tp in enumerate(C1)}
mor2 = [(m1, m2) for m1 in mor1 for m2 in mor1 if m1[1] == m2[0]]
C2 = [(pair, i) for pair in mor2 for i in range(dim[pair[0][0]])]
C2i = {tp: n for n, tp in enumerate(C2)}
check(CHECKS, "C1_dimension_164", len(C1) == 164)
check(CHECKS, "C2_dimension_1200", len(C2) == 1200)


def compose_rep(a, g1, b, g2, c):
    gc = mmul(g2, g1)
    key = frozenset(mmul(y, gc) for y in sub[c])
    for g in morph[(a, c)]:
        if frozenset(mmul(y, g) for y in sub[c]) == key:
            return g
    raise RuntimeError("composite rep not found")


d0 = [[0] * len(C0) for _ in range(len(C1))]
for (a, b, g) in mor1:
    Fm = Fmat[(a, b, g)]
    for i in range(dim[a]):
        r = C1i[((a, b, g), i)]
        for j in range(dim[b]):
            d0[r][C0i[(b, j)]] += int(Fm[i, j])
        d0[r][C0i[(a, i)]] -= 1

d1 = [[0] * len(C1) for _ in range(len(C2))]
for (m1, m2) in mor2:
    (a, b, g1) = m1
    (_b, c, g2) = m2
    Fm1 = Fmat[m1]
    gc = compose_rep(a, g1, b, g2, c)
    for i in range(dim[a]):
        r = C2i[((m1, m2), i)]
        for j in range(dim[b]):
            d1[r][C1i[((b, c, g2), j)]] += int(Fm1[i, j])
        d1[r][C1i[((a, c, gc), i)]] -= 1
        d1[r][C1i[((a, b, g1), i)]] += 1

# d1 d0 = 0
prod_ok = True
d0T = list(zip(*d0))
for r in range(len(C2)):
    row = d1[r]
    nz = [(k, row[k]) for k in range(len(C1)) if row[k]]
    for jc in range(len(C0)):
        ssum = sum(vv * d0[k][jc] for (k, vv) in nz)
        if ssum != 0:
            prod_ok = False
            break
    if not prod_ok:
        break
check(CHECKS, "d1_d0_zero", prod_ok)

print("      computing integer kernel of d1 (164 cols) ...")
Kv = int_kernel(d1)
check(CHECKS, "ker_d1_rank_20", len(Kv) == 20)
K = sp.Matrix(Kv).T                      # 164 x 20

# relation matrix: im(d0) in the K basis
Mcols = []
for j in range(len(C0)):
    Mcols.append(solve_in_basis(K, [d0[r][j] for r in range(len(C1))]))
M_rel = sp.Matrix.hstack(*Mcols)         # 20 x 16
check(CHECKS, "relations_integral",
      all(sp.Rational(v).q == 1 for v in M_rel))

U, S_, V_ = snf_with_transforms(M_rel)
check(CHECKS, "snf_transform_valid", (U * M_rel * V_ - S_).is_zero_matrix)
dfac = [int(S_[i, i]) for i in range(16)]
check(CHECKS, "H1_is_Z4_plus_Z3_smith_1x15_3", dfac == [1] * 15 + [3])
Uinv = U.inv()

# ===========================================================================
print("--- the polarity and both transport conventions ---")
# ===========================================================================

def dot2(a, b):
    return (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) % 2


def sigma_point(p):
    return frozenset(q for q in POINTS if dot2(q, p) == 0)


def sigma_line(L):
    cands = [p for p in POINTS if all(dot2(q, p) == 0 for q in L)]
    assert len(cands) == 1
    return cands[0]


sperm = [EIDX[(sigma_line(L), sigma_point(p))] for (p, L) in EDGES]
check(CHECKS, "polarity_edge_involution",
      sorted(sperm) == list(range(21))
      and all(sperm[sperm[i]] == i for i in range(21)))

# outer automorphism alpha(g) = inverse transpose; consistency with polarity
def alpha(g):
    return transpose(INV[g])


consistent = all(
    PERM[alpha(g)] == [sperm[PERM[g][sperm[i]]] for i in range(21)]
    for g in G)
check(CHECKS, "alpha_is_conjugation_by_polarity_on_edges", consistent)
check(CHECKS, "alpha_is_automorphism_sample",
      all(alpha(mmul(g, h)) == mmul(alpha(g), alpha(h))
          for g in G[:15] for h in G[:15]))

# object map and correctors h
typemap, hmap = {}, {}
for nm in NAMES:
    Hs = frozenset(alpha(g) for g in sub[nm])
    found = None
    for nm2 in NAMES:
        if len(sub[nm2]) != len(Hs):
            continue
        for h in G:
            if conj_sub(h, Hs) == sub[nm2]:
                found = (nm2, h)
                break
        if found:
            break
    assert found is not None
    typemap[nm], hmap[nm] = found
swaps = {nm: typemap[nm] for nm in NAMES if typemap[nm] != nm}
check(CHECKS, "duality_swaps_exactly_the_two_V4_types",
      swaps == {"V4a": "V4b", "V4b": "V4a"})


def transport(sign, tag):
    Phi = {}
    for nm in NAMES:
        nm2 = typemap[nm]
        hp = PERM[hmap[nm]]
        pp = [hp[sperm[i]] for i in range(21)]
        cols = []
        for k in range(dim[nm]):
            u = [int(basis[nm][i, k]) for i in range(21)]
            v = [0] * 21
            for i in range(21):
                v[pp[i]] = sign * u[i]
            cols.append(solve_in_basis(basis[nm2], v))
        Phi[nm] = sp.Matrix.hstack(*cols)
        if not all(sp.Rational(vv).q == 1 for vv in Phi[nm]):
            raise RuntimeError("phi not integral")

    T0 = sp.zeros(len(C0), len(C0))
    for a in NAMES:
        a2 = typemap[a]
        Pm = Phi[a]
        for i in range(dim[a]):
            for j in range(dim[a2]):
                T0[C0i[(a2, j)], C0i[(a, i)]] += Pm[j, i]

    T1 = sp.zeros(len(C1), len(C1))
    for (a, b, g) in mor1:
        a2, b2 = typemap[a], typemap[b]
        g2 = mmul(hmap[b], mmul(alpha(g), INV[hmap[a]]))
        key = frozenset(mmul(y, g2) for y in sub[b2])
        rep = None
        for gg in morph[(a2, b2)]:
            if frozenset(mmul(y, gg) for y in sub[b2]) == key:
                rep = gg
                break
        assert rep is not None
        Pm = Phi[a]
        for i in range(dim[a]):
            for j in range(dim[a2]):
                T1[C1i[((a2, b2, rep), j)], C1i[((a, b, g), i)]] += Pm[j, i]

    d0M = sp.Matrix(d0)
    check(CHECKS, f"functoriality_T1d0_eq_d0T0[{tag}]",
          (T1 * d0M - d0M * T0).is_zero_matrix)

    TK = T1 * K
    Xcols = [solve_in_basis(K, TK[:, j]) for j in range(20)]
    X = sp.Matrix.hstack(*Xcols)
    check(CHECKS, f"X_integral[{tag}]",
          all(sp.Rational(v).q == 1 for v in X))
    Q = U * X * Uinv
    check(CHECKS, f"Q_integral[{tag}]",
          all(sp.Rational(v).q == 1 for v in Q))
    check(CHECKS, f"torsion_to_torsion[{tag}]",
          all(int(Q[i, 15]) == 0 for i in range(16, 20)))
    tors = int(Q[15, 15]) % 3
    F = Q[16:20, 16:20]
    Q2 = Q * Q
    check(CHECKS, f"involution_free[{tag}]", (F * F - sp.eye(4)).is_zero_matrix)
    check(CHECKS, f"involution_torsion[{tag}]", int(Q2[15, 15]) % 3 == 1)
    eig = sorted(int(k) for k, v in F.eigenvals().items() for _ in range(v))
    return Q, tors, F, eig


Q_ch, t_ch, F_ch, eig_ch = transport(-1, "oriented-chain")
Q_pm, t_pm, F_pm, eig_pm = transport(+1, "plain-permutation")

check(CHECKS, "torsion_minus1_under_oriented_chain", t_ch == 2)
check(CHECKS, "torsion_plus1_under_plain_permutation", t_pm == 1)
check(CHECKS, "transports_differ_by_global_sign", (F_pm + F_ch).is_zero_matrix)
check(CHECKS, "balanced_spectrum_both", eig_ch == eig_pm == [-1, -1, 1, 1])
check(CHECKS, "DET_PLUS1_oriented_chain", int(F_ch.det()) == 1)
check(CHECKS, "DET_PLUS1_plain_permutation", int(F_pm.det()) == 1)
print(f"      F (oriented-chain) = {F_ch.tolist()}, det = {int(F_ch.det())}")
print(f"      torsion action: chain {t_ch} (= -1 mod 3), perm {t_pm} (= +1)")

# ===========================================================================
print("--- realize the duality involution as an isometry of C ---")
# ===========================================================================

C_TOEP = sp.Matrix([[2, -2, 1, -1], [-2, 2, -2, 1],
                    [1, -2, 2, -2], [-1, 1, -2, 2]])

# F-invariant integral symmetric forms: kernel of S -> F^T S F - S
pairs = [(i, j) for i in range(4) for j in range(i, 4)]


def unflatten(vals):
    S = sp.zeros(4, 4)
    for (i, j), v in zip(pairs, vals):
        S[i, j] = v
        S[j, i] = v
    return S


rows = []
for k, (i, j) in enumerate(pairs):
    Eij = sp.zeros(4, 4)
    Eij[i, j] = 1
    Eij[j, i] = 1
    R = F_ch.T * Eij * F_ch - Eij
    rows.append([int(R[a_, b_]) for (a_, b_) in pairs])
Ainv_mat = [[rows[k][m] for k in range(10)] for m in range(10)]
inv_basis = int_kernel(Ainv_mat)
check(CHECKS, "invariant_form_space_rank_6", len(inv_basis) == 6)


def signature(S):
    cp = sp.Poly(S.charpoly(x).as_expr(), x)
    return (cp.count_roots(0, sp.oo), cp.count_roots(-sp.oo, 0))


target = None
rng_coeffs = range(-2, 3)
for combo in itertools.product(rng_coeffs, repeat=6):
    if not any(combo):
        continue
    vals = [sum(combo[m] * inv_basis[m][k] for m in range(6))
            for k in range(10)]
    S = unflatten(vals)
    if any(int(S[i, i]) % 2 for i in range(4)):
        continue
    if int(S.det()) != -3:
        continue
    if signature(S) != (3, 1):
        continue
    target = S
    break
check(CHECKS, "exists_F_invariant_even_form_det_minus3_sig_3_1",
      target is not None)
print(f"      S = {target.tolist() if target is not None else None}")


def frame_A2U(S):
    """Unimodular P with P^T S P = A2 (+) U, constructed from short vectors."""
    def q_of(v):
        return sum(v[i] * int(S[i, j]) * v[j] for i in range(4) for j in range(4))

    def b_of(u, v):
        return sum(u[i] * int(S[i, j]) * v[j] for i in range(4) for j in range(4))

    box = [v for v in itertools.product(range(-4, 5), repeat=4) if any(v)]
    norm2 = [v for v in box if q_of(v) == 2]
    for x1 in norm2:
        for x2 in norm2:
            if b_of(x1, x2) != -1:
                continue
            # orthogonal complement (saturated)
            Amat = [[sum(int(S[i, j]) * x1[i] for i in range(4)) for j in range(4)],
                    [sum(int(S[i, j]) * x2[i] for i in range(4)) for j in range(4)]]
            comp = int_kernel(Amat)
            if len(comp) != 2:
                continue
            k1, k2 = comp
            H = [[b_of(k1, k1), b_of(k1, k2)], [b_of(k2, k1), b_of(k2, k2)]]
            detH = H[0][0] * H[1][1] - H[0][1] * H[1][0]
            if detH != -1:
                continue
            # find primitive isotropic e = m k1 + n k2
            e = None
            for m, n in itertools.product(range(-8, 9), repeat=2):
                if (m, n) == (0, 0) or sp.igcd(m, n) != 1:
                    continue
                vv = [m * k1[i] + n * k2[i] for i in range(4)]
                if q_of(vv) == 0:
                    e = vv
                    break
            if e is None:
                continue
            # find f with b(e,f)=1 among integer combos of k1,k2
            fvec = None
            for m, n in itertools.product(range(-8, 9), repeat=2):
                vv = [m * k1[i] + n * k2[i] for i in range(4)]
                if b_of(e, vv) == 1:
                    fvec = vv
                    break
            if fvec is None:
                continue
            # correct f to be isotropic: f -> f - (q(f)/2) e
            qf = q_of(fvec)
            assert qf % 2 == 0
            fvec = [fvec[i] - (qf // 2) * e[i] for i in range(4)]
            P = sp.Matrix([list(x1), list(x2), e, fvec]).T
            A2U = sp.Matrix([[2, -1, 0, 0], [-1, 2, 0, 0],
                             [0, 0, 0, 1], [0, 0, 1, 0]])
            if (P.T * S * P - A2U).is_zero_matrix and abs(int(P.det())) == 1:
                return P
    return None


P_S = frame_A2U(target) if target is not None else None
P_C = frame_A2U(C_TOEP)
check(CHECKS, "frame_for_S_found", P_S is not None)
check(CHECKS, "frame_for_C_found", P_C is not None)
if P_S is not None and P_C is not None:
    P = P_S * P_C.inv()
    check(CHECKS, "unimodular_congruence_PT_S_P_eq_C",
          all(sp.Rational(v).q == 1 for v in P) and abs(int(P.det())) == 1
          and (P.T * target * P - C_TOEP).is_zero_matrix)
    J = P.inv() * F_ch * P
    check(CHECKS, "J_integral_involution_in_O_C",
          all(sp.Rational(v).q == 1 for v in J)
          and (J.T * C_TOEP * J - C_TOEP).is_zero_matrix
          and (J * J - sp.eye(4)).is_zero_matrix)
    check(CHECKS, "DET_of_duality_as_isometry_of_C_PLUS1_oriented_chain",
          int(J.det()) == 1)
    Jm = -J
    check(CHECKS, "DET_of_duality_as_isometry_of_C_PLUS1_plain_permutation",
          (Jm.T * C_TOEP * Jm - C_TOEP).is_zero_matrix and int(Jm.det()) == 1)
    print(f"      J (oriented-chain, in O(C)) = {J.tolist()}")

print()
ok = all(CHECKS.values())
print(f"ALL_CHECKS_PASSED = {ok}")
sys.exit(0 if ok else 1)
