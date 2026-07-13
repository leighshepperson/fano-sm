#!/usr/bin/env python3
"""Shared library for unit the McKay unit (mckay-bratteli-hub-augmentation).

Fresh code (no imports from investigations/ or paper certs; the only
imported ARTIFACTS are the T / P matrices and the fold rule of claim 5.3,
copied verbatim below with provenance comments, as the registered
final_test directs).

Exact arithmetic only:
  * group theory: 2x2 matrices over F_7 (SL(2,7)) as integer 4-tuples;
  * character tables: Dixon-Schneider over F_337;
  * exact character values: Q(zeta_12) arithmetic over Fraction.

INTEGRALITY-BOUND EXACTNESS ARGUMENT (required by the registered
final_test; this text is the cert-level argument):
p = 337 is prime, 337 = 2*168 + 1, exp(SL(2,7)) = 168 and
exp(SL2(F3)) = 12 | 168, so F_337 contains a primitive m-th root of unity
for every occurring element order m, and the full character table reduces
entrywise into F_337 under any fixed ring homomorphism
phi: Z[zeta_168] -> F_337. Dixon-Schneider computes exactly such a
reduction: each common eigenvector of the class-multiplication matrices
over F_337, normalized to 1 at the identity class, is the image under one
fixed phi of the central character omega_chi(K_k) = |C_k| chi(g_k)/chi(1)
of one complex irreducible chi (phi is fixed WITHIN a row; across rows the
lifted characters are Galois conjugates of each other, i.e. the table as a
set is exact). Every TARGET quantity of the McKay unit -- an inner product of
characters over SL2(F3) or SL(2,7), a McKay/Bratteli multiplicity, an
eigenvalue multiplicity of rho(g), a degree -- is a rational integer m
with an a-priori bound 0 <= m <= 64 < 337 (all dims <= 8, inner products
<= 8*8 = 64, tensor multiplicities <= 2*3*3 = 18, eigenvalue
multiplicities <= 8). The mod-337 computation yields m mod 337 exactly,
so the bound determines m exactly. Independently, every quantity that
only involves SL2(F3)-classes (element orders divide 12) is recomputed in
EXACT Q(zeta_12) arithmetic via the Dixon eigenvalue-multiplicity lift;
the two routes must agree everywhere they overlap.
"""
from __future__ import annotations

from fractions import Fraction
import itertools

P = 337

# ============================================================ F7 group layer
IDG = (1, 0, 0, 1)
NEGI = (6, 0, 0, 6)


def gmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % 7, (a * f + b * h) % 7,
            (c * e + d * g) % 7, (c * f + d * h) % 7)


def ginv(x):
    a, b, c, d = x
    return (d % 7, (-b) % 7, (-c) % 7, a % 7)


def gconj(g, x):
    """g x g^{-1}"""
    return gmul(gmul(g, x), ginv(g))


def gpow(x, n):
    r = IDG
    b = x
    while n:
        if n & 1:
            r = gmul(r, b)
        b = gmul(b, b)
        n >>= 1
    return r


def elt_order(x):
    y, n = x, 1
    while y != IDG:
        y = gmul(y, x)
        n += 1
    return n


def build_sl27():
    els = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if (a * d - b * c) % 7 == 1:
                        els.append((a, b, c, d))
    return els


def subgroup_closure(gens):
    gens = list(gens)
    seen = set(gens) | {IDG}
    frontier = list(seen)
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = gmul(x, g)
                if y not in seen:
                    seen.add(y)
                    new.append(y)
        frontier = new
    return seen


class GroupData:
    """Conjugacy-class data for a finite matrix group given as element list."""

    def __init__(self, elements):
        self.elements = list(elements)
        n = len(self.elements)
        elset = set(self.elements)
        assert IDG in elset
        unassigned = set(self.elements)
        raw = []
        while unassigned:
            x = min(unassigned)
            orb = {gconj(g, x) for g in self.elements}
            assert orb <= elset
            raw.append(sorted(orb))
            unassigned -= orb
        # canonical order: identity class first, then (rep order, size, min rep)
        def key(cl):
            return (0 if cl[0] == IDG and len(cl) == 1 else 1,
                    elt_order(cl[0]), len(cl), cl[0])
        raw.sort(key=key)
        # within a class use min element as representative
        self.classes = raw
        self.reps = [cl[0] for cl in raw]
        self.sizes = [len(cl) for cl in raw]
        self.class_of = {}
        for i, cl in enumerate(raw):
            for x in cl:
                self.class_of[x] = i
        self.n = n
        self.r = len(raw)
        self.inv_class = [self.class_of[ginv(rep)] for rep in self.reps]
        self.rep_orders = [elt_order(rep) for rep in self.reps]


# ================================================== subgroup discovery layer
def find_q8s(G):
    t0 = [x for x in G if (x[0] + x[3]) % 7 == 0]   # trace 0 <=> order 4
    q8s = set()
    for a in t0:
        ai = ginv(a)
        for b in t0:
            if b == a or b == ai:
                continue
            if gmul(b, a) == gmul(ai, b):            # b a b^-1 = a^-1
                s = subgroup_closure([a, b])
                if len(s) == 8:
                    q8s.add(frozenset(s))
    return sorted(q8s, key=lambda s: sorted(s))


def normalizer(G, S, gens):
    Sset = set(S)
    return [g for g in G if all(gconj(g, h) in Sset for h in gens)]


def sl23_from_q8(G, q8):
    """The unique SL2(F3) containing the given Q8 (its even normalizer half)."""
    gens_q8 = sorted(q8)[:8]
    NQ = normalizer(G, q8, gens_q8)
    w3 = sorted(x for x in NQ if elt_order(x) == 3)
    assert w3, "no order-3 element normalizing Q8"
    H1 = subgroup_closure(list(q8) + [w3[0]])
    H2 = subgroup_closure(list(q8) + [w3[-1]])
    assert H1 == H2 and len(H1) == 24, "SL2(3) over Q8 not unique/order-24"
    return frozenset(H1), NQ


def subgroup_conj_classes(G, subs):
    subs = set(subs)
    out = []
    while subs:
        Hf = min(subs, key=lambda s: sorted(s))
        orb = {frozenset(gconj(g, h) for h in Hf) for g in G}
        assert orb <= subs | orb
        cls = sorted(orb & subs, key=lambda s: sorted(s))
        out.append(cls)
        subs -= orb
    return out


# ====================================================== mod-p linear algebra
def rref_mod(M, p=P):
    M = [row[:] for row in M]
    rows = len(M)
    cols = len(M[0]) if rows else 0
    piv = []
    rr = 0
    for c in range(cols):
        pr = None
        for r0 in range(rr, rows):
            if M[r0][c] % p:
                pr = r0
                break
        if pr is None:
            continue
        M[rr], M[pr] = M[pr], M[rr]
        inv = pow(M[rr][c], p - 2, p)
        M[rr] = [(v * inv) % p for v in M[rr]]
        for r0 in range(rows):
            if r0 != rr and M[r0][c] % p:
                f = M[r0][c]
                M[r0] = [(M[r0][j] - f * M[rr][j]) % p for j in range(cols)]
        piv.append(c)
        rr += 1
        if rr == rows:
            break
    return M, piv


def kernel_mod(M, p=P):
    """Basis (list of vectors) of the right kernel of M (rows x cols)."""
    rows = len(M)
    cols = len(M[0]) if rows else 0
    R, piv = rref_mod(M, p)
    free = [c for c in range(cols) if c not in piv]
    basis = []
    for f in free:
        v = [0] * cols
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = (-R[i][f]) % p
        basis.append(v)
    return basis


# ========================================================== Dixon-Schneider
def primitive_root_337():
    for e in range(2, P):
        if pow(e, 336 // 2, P) != 1 and pow(e, 336 // 3, P) != 1 \
                and pow(e, 336 // 7, P) != 1:
            return e
    raise RuntimeError


E337 = primitive_root_337()


def zeta_modp(m):
    assert 336 % m == 0
    z = pow(E337, 336 // m, P)
    return z


def dixon_schneider(gd: GroupData):
    """Character table mod 337. Returns list of dicts
    {deg: int, vals: [F_337 value per class]} plus consistency flags."""
    r = gd.r
    n = gd.n
    # structure constants: A[i][j][k] = #{x in C_i : x^{-1} z_k in C_j}
    A = [[[0] * r for _ in range(r)] for _ in range(r)]
    for k in range(r):
        z = gd.reps[k]
        for i in range(r):
            for x in gd.classes[i]:
                j = gd.class_of[gmul(ginv(x), z)]
                A[i][j][k] += 1
    # matrices M_i with (M_i)[j][k] = A[i][j][k]; common eigenvectors omega
    # satisfy  sum_k A[i][j][k] omega_k = omega_i omega_j, i.e.
    # M_i omega = omega_i omega with (M_i)[j][k] acting on column omega.
    mats = []
    for i in range(r):
        mats.append([[A[i][j][k] for k in range(r)] for j in range(r)])

    spaces = [[tuple(1 if a == b else 0 for b in range(r)) for a in range(r)]]
    # each space: list of basis column-vectors (tuples length r)
    for i in range(1, r):
        if all(len(S) == 1 for S in spaces):
            break
        Mi = mats[i]
        new_spaces = []
        for S in spaces:
            if len(S) == 1:
                new_spaces.append(S)
                continue
            d = len(S)
            # images
            U = []
            for b in S:
                u = tuple(sum(Mi[jj][kk] * b[kk] for kk in range(r)) % P
                          for jj in range(r))
                U.append(u)
            # solve B x = u for each u: build augmented [B | U] (r x (d + d))
            aug = [[S[m][row] for m in range(d)] + [U[m][row] for m in range(d)]
                   for row in range(r)]
            R, piv = rref_mod(aug, P)
            assert piv == list(range(d)), "restriction solve failed"
            for row in R[d:]:
                assert all(v % P == 0 for v in row), "subspace not invariant"
            Rm = [[R[l][d + m] for m in range(d)] for l in range(d)]
            # eigenvalues by scanning F_337
            found = 0
            for lam in range(P):
                Ml = [[(Rm[a][b] - (lam if a == b else 0)) % P
                       for b in range(d)] for a in range(d)]
                ker = kernel_mod(Ml, P)
                if not ker:
                    continue
                found += len(ker)
                newb = []
                for kv in ker:
                    vec = tuple(sum(kv[l] * S[l][row] for l in range(d)) % P
                                for row in range(r))
                    newb.append(vec)
                new_spaces.append(newb)
                if found == d:
                    break
            assert found == d, "eigen decomposition incomplete (non-split?)"
        spaces = new_spaces
    assert all(len(S) == 1 for S in spaces), "refinement did not separate"
    assert len(spaces) == r

    chars = []
    for S in spaces:
        v = list(S[0])
        assert v[0] % P != 0
        inv0 = pow(v[0], P - 2, P)
        omega = [(x * inv0) % P for x in v]
        s = 0
        for k in range(r):
            s = (s + omega[k] * omega[gd.inv_class[k]]
                 * pow(gd.sizes[k], P - 2, P)) % P
        d2 = (n * pow(s, P - 2, P)) % P
        deg = None
        for cand in range(1, 19):
            if (cand * cand) % P == d2:
                deg = cand
                break
        assert deg is not None, "degree not found <= 18"
        vals = [(deg * omega[k] * pow(gd.sizes[k], P - 2, P)) % P
                for k in range(r)]
        chars.append({"deg": deg, "vals": vals})
    chars.sort(key=lambda c: (c["deg"], c["vals"]))
    # consistency: sum of squares, first-column, row orthogonality
    ok_sq = sum(c["deg"] ** 2 for c in chars) == n
    ok_first = all(c["vals"][0] == c["deg"] % P for c in chars)
    ok_orth = True
    for a in range(r):
        for b in range(r):
            s = 0
            for k in range(r):
                s = (s + gd.sizes[k] * chars[a]["vals"][k]
                     * chars[b]["vals"][gd.inv_class[k]]) % P
            want = n % P if a == b else 0
            if s != want:
                ok_orth = False
    return chars, {"sum_squares": ok_sq, "first_col": ok_first,
                   "row_orth": ok_orth}


# ======================================================== Q(zeta_12) layer
# basis (1, z, z^2, z^3), z = zeta_12, minimal polynomial z^4 = z^2 - 1
F0 = Fraction(0)
F1 = Fraction(1)
CYC0 = (F0, F0, F0, F0)
CYC1 = (F1, F0, F0, F0)


def cyc_add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def cyc_sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def cyc_scale(u, s):
    s = Fraction(s)
    return tuple(a * s for a in u)


def cyc_mul(u, v):
    c = [F0] * 7
    for i in range(4):
        if u[i] == 0:
            continue
        for j in range(4):
            if v[j] == 0:
                continue
            c[i + j] += u[i] * v[j]
    for d in (6, 5, 4):
        if c[d] != 0:
            c[d - 2] += c[d]
            c[d - 4] -= c[d]
            c[d] = F0
    return tuple(c[:4])


def cyc_conj(u):
    a, b, c, d = u
    return (a + c, b, -c, -(b + d))


_Z12 = []
for _k in range(12):
    _v = CYC1
    for _ in range(_k):
        _v = cyc_mul(_v, (F0, F1, F0, F0))
    _Z12.append(_v)


def zeta12(k):
    return _Z12[k % 12]


def cyc_is_int(u):
    return u[1] == 0 and u[2] == 0 and u[3] == 0 and u[0].denominator == 1


def cyc_to_int(u):
    assert cyc_is_int(u), f"not a rational integer: {u}"
    return int(u[0])


def cyc_modp(u):
    s = 0
    zp = zeta_modp(12)
    for i in range(4):
        num = u[i].numerator % P
        den = u[i].denominator % P
        assert den != 0
        s = (s + num * pow(den, P - 2, P) * pow(zp, i, P)) % P
    return s


# ================================================= Dixon lift (exact values)
def lift_value(vals_modp, gd: GroupData, g, deg):
    """Exact character value at g in Q(zeta_12), from mod-337 table row.
    Requires order(g) | 12. Eigenvalue multiplicities are integers in
    [0, deg] with deg <= 8 < 337, hence exact (integrality-bound argument
    in the module docstring)."""
    m = elt_order(g)
    assert 12 % m == 0, f"order {m} does not divide 12"
    zm = zeta_modp(m)
    zminv = pow(zm, P - 2, P)
    minv = pow(m, P - 2, P)
    powvals = []
    y = IDG
    for _t in range(m):
        powvals.append(vals_modp[gd.class_of[y]])
        y = gmul(y, g)
    out = CYC0
    total = 0
    for s in range(m):
        acc = 0
        for tt in range(m):
            acc = (acc + powvals[tt] * pow(zminv, (s * tt) % m, P)) % P
        ms = (acc * minv) % P
        assert ms <= deg, f"eigenvalue multiplicity lift {ms} > deg {deg}"
        total += ms
        if ms:
            out = cyc_add(out, cyc_scale(zeta12(s * (12 // m)), ms))
    assert total == deg, "eigenvalue multiplicities do not sum to degree"
    return out


def lift_row_on(gd_amb: GroupData, vals_modp, deg, elements):
    """Exact values (Q(zeta_12)) of a character of the ambient group at the
    given elements (each of order dividing 12)."""
    return [lift_value(vals_modp, gd_amb, g, deg) for g in elements]


# ============================================== inner products / characters
def inner_exact(u, v, sizes):
    """(1/|H|) sum_k |C_k| u_k conj(v_k), exact; returns int (asserted)."""
    n = sum(sizes)
    acc = CYC0
    for k, sz in enumerate(sizes):
        acc = cyc_add(acc, cyc_scale(cyc_mul(u[k], cyc_conj(v[k])), sz))
    acc = cyc_scale(acc, Fraction(1, n))
    return cyc_to_int(acc)


def inner_modp(u, v, gd: GroupData):
    n = gd.n
    s = 0
    for k in range(gd.r):
        s = (s + gd.sizes[k] * u[k] * v[gd.inv_class[k]]) % P
    return (s * pow(n % P, P - 2, P)) % P


def pointwise_exact(u, v):
    return [cyc_mul(a, b) for a, b in zip(u, v)]


def pointwise_modp(u, v):
    return [(a * b) % P for a, b in zip(u, v)]


# ============================================================ graph layer
def sym_gcm(n, edges):
    A = [[2 if i == j else 0 for j in range(n)] for i in range(n)]
    for u, v in edges:
        A[u][v] = A[v][u] = -1
    return A


# --- imported VERBATIM from investigations/inv5_folding/cert_weld_folding_hub.py
# (the registered claim 5.3 artifacts; provenance: lines 51-55 (P), 159 (T),
#  119-134 (fold rule) of that file) ---
P_H53 = [[2, -1, 0, 0],
         [-1, 2, -1, 0],
         [0, -3, 2, -1],
         [0, 0, -1, 2]]
T_H53 = sym_gcm(8, [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6), (0, 7)])
# nodes: 0=hub, (1,2)=leg1 (mid,tip), (3,4)=leg2, (5,6)=leg3, 7=extra/pendant
E6AFF = sym_gcm(7, [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)])


def fold(A, cells):
    """claim 5.3's pre-registered fold rule, verbatim: orbits must be independent
    (no intra-orbit edges) and a^fold_{IJ} = sum_{j in J} a_ij for any
    representative i in I, well-definedness over representatives CHECKED."""
    for c in cells:
        for i in c:
            for j in c:
                if i != j and A[i][j] != 0:
                    return None, f"orbit {c} not independent"
    m = len(cells)
    out = [[0] * m for _ in range(m)]
    for I, cI in enumerate(cells):
        for J, cJ in enumerate(cells):
            vals = {sum(A[i][j] for j in cJ) for i in cI}
            if len(vals) != 1:
                return None, f"row sums not constant on {cI},{cJ}"
            out[I][J] = vals.pop()
    return out, None


def graph_isos(A, B, fixed=None):
    """Permutations sigma with B[sigma(i)][sigma(j)] == A[i][j];
    fixed: optional dict {i: sigma(i)}."""
    n = len(A)
    if len(B) != n:
        return []
    out = []
    for p in itertools.permutations(range(n)):
        if fixed and any(p[i] != v for i, v in fixed.items()):
            continue
        if all(B[p[i]][p[j]] == A[i][j] for i in range(n) for j in range(n)):
            out.append(p)
    return out


# ===================================================== the McKay unit assembly pipeline
def h_context(G, gdG, Hset):
    """All the McKay unit-relevant data for one SL2(F3) subgroup H:
    class data, DS table mod p, exact lifted table, canonical labels."""
    H = sorted(Hset)
    gdH = GroupData(H)
    assert gdH.r == 7
    charsH, diagH = dixon_schneider(gdH)
    degs = sorted(c["deg"] for c in charsH)
    assert degs == [1, 1, 1, 2, 2, 2, 3]
    # exact lift of all 7 characters on the 7 class representatives
    exact = []
    for c in charsH:
        row = lift_row_on(gdH, c["vals"], c["deg"], gdH.reps)
        exact.append(row)
    # consistency: exact reduces to mod-p table
    red_ok = all(cyc_modp(exact[i][k]) == charsH[i]["vals"][k]
                 for i in range(7) for k in range(7))
    # exact orthogonality
    orth_ok = all(inner_exact(exact[a], exact[b], gdH.sizes)
                  == (1 if a == b else 0)
                  for a in range(7) for b in range(7))
    # Frobenius-Schur indicators (exact): (1/|H|) sum_g chi(g^2)
    fs = []
    for i, c in enumerate(charsH):
        acc = CYC0
        for k in range(gdH.r):
            sq = gmul(gdH.reps[k], gdH.reps[k])
            acc = cyc_add(acc, cyc_scale(
                lift_value(c["vals"], gdH, sq, c["deg"]), gdH.sizes[k]))
        acc = cyc_scale(acc, Fraction(1, gdH.n))
        fs.append(cyc_to_int(acc))
    # ---- canonical labels ----
    triv = next(i for i in range(7)
                if all(exact[i][k] == CYC1 for k in range(7)))
    rho3 = next(i for i in range(7) if charsH[i]["deg"] == 3)
    lins = [i for i in range(7) if charsH[i]["deg"] == 1 and i != triv]
    # the canonically-first order-3 class (declared convention bit):
    c3 = next(k for k in range(7) if gdH.rep_orders[k] == 3)
    z3 = zeta12(4)   # zeta_3
    chi = next(i for i in lins if exact[i][c3] == z3)
    chibar = next(i for i in lins if i != chi)
    twos = [i for i in range(7) if charsH[i]["deg"] == 2]
    v2 = [i for i in twos if fs[i] == -1]
    assert len(v2) == 1, f"FS=-1 two-dim not unique: {[(i, fs[i]) for i in twos]}"
    v2 = v2[0]
    # V2' = V2 (x) chi, V2'' = V2 (x) chibar (matched as exact characters)
    prod_chi = pointwise_exact(exact[v2], exact[chi])
    prod_chb = pointwise_exact(exact[v2], exact[chibar])
    v2p = next(i for i in twos if exact[i] == prod_chi)
    v2pp = next(i for i in twos if exact[i] == prod_chb)
    assert len({v2, v2p, v2pp}) == 3
    order = [triv, chi, chibar, v2, v2p, v2pp, rho3]   # canonical node order
    return {
        "H": H, "gd": gdH, "chars": charsH, "diag": diagH, "exact": exact,
        "fs": fs, "red_ok": red_ok, "orth_ok": orth_ok,
        "labels": {"triv": triv, "chi": chi, "chibar": chibar, "V2": v2,
                   "V2p": v2p, "V2pp": v2pp, "rho3": rho3},
        "order": order,
    }


def mckay_adjacency(hctx, w_label):
    """a_ij = <rho_i (x) W, rho_j>, exact AND mod-p (must agree), in the
    canonical node order [triv, chi, chibar, V2, V2', V2'', rho3]."""
    gdH = hctx["gd"]
    exact = hctx["exact"]
    chars = hctx["chars"]
    order = hctx["order"]
    wi = hctx["labels"][w_label]
    A_ex = [[0] * 7 for _ in range(7)]
    for a, i in enumerate(order):
        prod = pointwise_exact(exact[i], exact[wi])
        prod_p = pointwise_modp(chars[i]["vals"], chars[wi]["vals"])
        for b, j in enumerate(order):
            m_ex = inner_exact(prod, exact[j], gdH.sizes)
            m_p = inner_modp(prod_p, chars[j]["vals"], gdH)
            assert m_ex % P == m_p, "exact vs mod-p disagreement"
            A_ex[a][b] = m_ex
    return A_ex


def duality_contexts():
    """Build everything shared: G = SL(2,7), its class data and DS table,
    the two duality classes of SL2(F3) subgroups with normalizers."""
    G = build_sl27()
    gdG = GroupData(G)
    q8s = find_q8s(G)
    hs = []
    nq_of = {}
    for q in q8s:
        Hf, NQ = sl23_from_q8(G, q)
        hs.append(Hf)
        nq_of[Hf] = NQ
    hs = sorted(set(hs), key=lambda s: sorted(s))
    ccs = subgroup_conj_classes(G, hs)
    return G, gdG, q8s, hs, ccs, nq_of
