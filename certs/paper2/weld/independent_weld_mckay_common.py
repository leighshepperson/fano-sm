# independent_weld_mckay_common.py -- shared setup for the McKay unit adversarial twin checks
# Builds SL(2,3), SL(2,7), PSL(2,7); hunts all order-24 subgroups of PSL(2,7);
# forms A4 preimages; exact character tables for everything.
from itertools import product
from lib_weld_mckay_twin import *

Q3, Q7 = 3, 7

def make_sl2(q):
    def mul(x, y):
        return ((x[0]*y[0]+x[1]*y[2]) % q, (x[0]*y[1]+x[1]*y[3]) % q,
                (x[2]*y[0]+x[3]*y[2]) % q, (x[2]*y[1]+x[3]*y[3]) % q)
    def inv(x):
        return (x[3] % q, (-x[1]) % q, (-x[2]) % q, x[0] % q)
    I = (1, 0, 0, 1)
    gens = [(1, 1, 0, 1), (0, 1, q-1, 0)]
    els = sorted(bfs_closure(gens, mul, I))
    return els, mul, inv, I, gens

ELS3, MUL3, INV3, I3, GENS3 = make_sl2(3)
ELS7, MUL7, INV7, I7, GENS7 = make_sl2(7)
assert len(ELS3) == 24 and len(ELS7) == 336
MINUS_I7 = (6, 0, 0, 6)

# ---- PSL(2,7) as canonical +/- coset representatives ----------------------
def neg7(x):
    return tuple((-v) % Q7 for v in x)

def cano(x):
    return min(x, neg7(x))

PSL_ELS = sorted({cano(x) for x in ELS7})
assert len(PSL_ELS) == 168

def pmul(a, b):
    return cano(MUL7(a, b))

def pinv(a):
    return cano(INV7(a))

IP = cano(I7)

# ---- order-24 subgroups of PSL(2,7) ---------------------------------------
def order_profile(els, mul, I):
    prof = {}
    for x in els:
        o = elt_order(x, mul, I)
        prof[o] = prof.get(o, 0) + 1
    return dict(sorted(prof.items()))

def find_order24_subgroups():
    invs = [x for x in PSL_ELS if x != IP and pmul(x, x) == IP]
    o3s = [x for x in PSL_ELS if x != IP and elt_order(x, pmul, IP) == 3]
    subs = set()
    for a in invs:
        for b in o3s:
            c = bfs_closure([a, b], pmul, IP, bound=24)
            if c is not None and len(c) == 24:
                subs.add(frozenset(c))
    return subs

def subgroup_conj_classes(subs):
    subs = set(subs)
    classes = []
    while subs:
        S = subs.pop()
        orbit = {S}
        for g in PSL_ELS:
            Sg = frozenset(pmul(pmul(g, s), pinv(g)) for s in S)
            orbit.add(Sg)
        subs -= orbit
        classes.append(sorted(orbit, key=lambda fs: sorted(fs)))
    return classes

def derived_subgroup(S):
    S = sorted(S)
    comms = {pmul(pmul(x, y), pmul(pinv(x), pinv(y))) for x in S for y in S}
    return frozenset(bfs_closure(sorted(comms), pmul, IP))

def preimage_in_sl27(psl_subset):
    return sorted(x for x in ELS7 if cano(x) in psl_subset)

# ---- symmetric group S4 as permutation tuples -----------------------------
def s4_group():
    def pm(a, b):
        return tuple(a[b[i]] for i in range(4))
    gens = [(1, 0, 2, 3), (1, 2, 3, 0)]
    idp = (0, 1, 2, 3)
    els = sorted(bfs_closure(gens, pm, idp))
    return els, pm, idp

S4_ELS, S4_MUL, S4_ID = s4_group()
assert len(S4_ELS) == 24

def a4_group():
    def pm(a, b):
        return tuple(a[b[i]] for i in range(4))
    gens = [(1, 2, 0, 3), (0, 2, 3, 1)]
    idp = (0, 1, 2, 3)
    els = sorted(bfs_closure(gens, pm, idp))
    return els, pm, idp

A4_ELS, A4_MUL, A4_ID = a4_group()
assert len(A4_ELS) == 12

# ---- character tables ------------------------------------------------------
T3 = dixon_table(ELS3, MUL3, INV3, I3, GENS3)          # SL(2,3) standalone
TG = dixon_table(ELS7, MUL7, INV7, I7, GENS7)          # SL(2,7)
assert verify_table(T3) and verify_table(TG)

def table_for_subgroup(Hels):
    a, b = find_generating_pair(Hels, MUL7, I7)
    T = dixon_table(sorted(Hels), MUL7, INV7, I7, [a, b])
    assert verify_table(T)
    return T

# ---- structural analysis of a binary-tetrahedral-type table ---------------
def rows_equal(T, x, y):
    return all(sp_eq(x[j], y[j]) for j in range(len(T.sizes)))

def match_row(T, vals):
    hits = [k for k in range(len(T.rows)) if rows_equal(T, vals, T.rows[k])]
    assert len(hits) == 1, f"row match not unique: {hits}"
    return hits[0]

def bt_structure(T):
    """Identify triv, the two nontrivial linears, the three 2-dims,
    V2 (rational 2-dim), rho3, for a 24-element table with degrees
    1,1,1,2,2,2,3."""
    S = {}
    S['lin'] = [i for i, d in enumerate(T.degrees) if d == 1]
    S['two'] = [i for i, d in enumerate(T.degrees) if d == 2]
    S['three'] = [i for i, d in enumerate(T.degrees) if d == 3]
    triv = [i for i in S['lin']
            if all(sp_int(v) == 1 for v in T.rows[i])]
    S['triv'] = triv[0] if len(triv) == 1 else None
    S['ntlin'] = [i for i in S['lin'] if i != S['triv']]
    rat2 = [i for i in S['two']
            if all(sp_is_rational(v) for v in T.rows[i])]
    S['V2'] = rat2[0] if len(rat2) == 1 else None
    S['other2'] = [i for i in S['two'] if i != S['V2']]
    S['rho3'] = S['three'][0] if len(S['three']) == 1 else None
    return S

def tensor_perm(T, lin_idx):
    """Permutation of Irr(T) given by chi -> chi (x) lambda for a linear
    character lambda; None if some product is not an irrep row."""
    r = len(T.rows)
    perm = []
    for i in range(r):
        prod = [sp_mul(T.rows[i][j], T.rows[lin_idx][j])
                for j in range(len(T.sizes))]
        hits = [k for k in range(r) if rows_equal(T, prod, T.rows[k])]
        if len(hits) != 1:
            return None
        perm.append(hits[0])
    return tuple(perm)

def galois_perm(T, t):
    """Row permutation induced by the field automorphism zeta -> zeta^t
    of Q(zeta_168); None if the table is not stable."""
    r = len(T.rows)
    perm = []
    for i in range(r):
        img = [sp_galois(v, t) for v in T.rows[i]]
        hits = [k for k in range(r) if rows_equal(T, img, T.rows[k])]
        if len(hits) != 1:
            return None
        perm.append(hits[0])
    return tuple(perm)

def conj_action_perm(T, Hels_sorted, n, ninv):
    """Row permutation chi -> chi^n, chi^n(h) = chi(n h n^{-1})."""
    r = len(T.rows)
    twisted_vals = []
    for j in range(len(T.sizes)):
        h = T.reps[j]
        hn = MUL7(MUL7(n, h), ninv)
        twisted_vals.append(T.cls_of[hn])
    perm = []
    for i in range(r):
        img = [T.rows[i][twisted_vals[j]] for j in range(len(T.sizes))]
        hits = [k for k in range(r) if rows_equal(T, img, T.rows[k])]
        if len(hits) != 1:
            return None
        perm.append(hits[0])
    return tuple(perm)

def restriction_row(TG_, TH, i):
    """Values of Res^G_H(chi_i) on H's classes via class fusion."""
    return [TG_.rows[i][TG_.cls_of[TH.reps[j]]] for j in range(len(TH.sizes))]

def hub_and_arms(A):
    """For a candidate affine-E6 adjacency: hub = unique degree-3 node;
    arms = (mid, end) pairs. Returns (hub, [set of frozenset arms]) or None."""
    n = len(A)
    deg = [sum(A[i]) for i in range(n)]
    hubs = [i for i in range(n) if deg[i] == 3]
    if len(hubs) != 1:
        return None
    h = hubs[0]
    arms = []
    for m in range(n):
        if A[h][m] and m != h:
            ends = [e for e in range(n) if A[m][e] and e != h]
            if len(ends) != 1:
                return None
            arms.append((m, ends[0]))
    if len(arms) != 3:
        return None
    return h, arms

def perm_order(p):
    r = len(p)
    q = p
    o = 1
    ident = tuple(range(r))
    while q != ident:
        q = tuple(p[q[i]] for i in range(r))
        o += 1
    return o

def perm_compose(p, q):
    return tuple(p[q[i]] for i in range(len(p)))

def perm_group_closure(gens, r):
    ident = tuple(range(r))
    seen = {ident}
    frontier = [ident]
    while frontier:
        nf = []
        for x in frontier:
            for g in gens:
                y = perm_compose(g, x)
                if y not in seen:
                    seen.add(y)
                    nf.append(y)
        frontier = nf
    return seen

def is_graph_aut(A, p):
    n = len(A)
    return all(A[p[i]][p[j]] == A[i][j] for i in range(n) for j in range(n))

# ---- the subgroup hunt (executed on import) --------------------------------
SUBS24 = find_order24_subgroups()
SUB_CLASSES = subgroup_conj_classes(SUBS24)
