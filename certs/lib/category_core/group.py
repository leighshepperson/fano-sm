#!/usr/bin/env python3
"""Shared group/geometry builders for the certificate suite.

Everything is built from the primitive definitions:
  * Fano plane = nonzero vectors of F_2^3, lines = 3-sets summing to 0;
  * G = GL(3, F_2) acting on points and lines;
  * Heawood graph H = point-line incidence bipartite graph (21 oriented
    point->line edges), integer boundary matrix, edge permutations;
  * the eight fixed-sector subgroup representatives (Def 3.1 objects);
  * Burnside-Dixon character tables (for G and for arbitrary small groups);
  * generic subgroup closure / explicit-isomorphism (BFS word map) helpers.

This module is a BUILDER shared by the primary certs and by the adversarial
twins; it contains no claim logic of its own.  Extracted from the verified
the legacy verification suite (v1_geometry.py, v2_boundary_probe.py).
"""
from __future__ import annotations

import itertools
from collections import deque

import sympy as sp

# ---------------------------------------------------------------------------
# Fano plane and G = GL(3, F_2)
# ---------------------------------------------------------------------------

POINTS = [tuple(v) for v in itertools.product((0, 1), repeat=3) if any(v)]  # 7


def vadd(a, b):
    return tuple((x ^ y) for x, y in zip(a, b))


LINES = []
for _a, _b, _c in itertools.combinations(POINTS, 3):
    if vadd(vadd(_a, _b), _c) == (0, 0, 0):
        LINES.append(frozenset((_a, _b, _c)))
LINES = sorted(LINES, key=lambda s: sorted(s))


def all_gl3f2():
    """All invertible 3x3 matrices over F_2, as tuples of columns."""
    mats = []
    for c1 in POINTS:
        for c2 in POINTS:
            if c2 == c1:
                continue
            span2 = {(0, 0, 0), c1, c2, vadd(c1, c2)}
            for c3 in POINTS:
                if c3 in span2:
                    continue
                mats.append((c1, c2, c3))
    return mats


def apply(g, v):
    c1, c2, c3 = g
    out = (0, 0, 0)
    if v[0]:
        out = vadd(out, c1)
    if v[1]:
        out = vadd(out, c2)
    if v[2]:
        out = vadd(out, c3)
    return out


def matmul(g, h):
    """Compose g after h (g*h)."""
    return tuple(apply(g, col) for col in h)


G = all_gl3f2()
ID = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def order_of(g):
    x, n = g, 1
    while x != ID:
        x = matmul(x, g)
        n += 1
    return n


def _inverse(g):
    o = order_of(g)
    gi = ID
    for _ in range(o - 1):
        gi = matmul(gi, g)
    return gi


INV = {g: _inverse(g) for g in G}


def line_image(g, line):
    return frozenset(apply(g, p) for p in line)


# ---------------------------------------------------------------------------
# Heawood graph, oriented edges, edge permutations, integer boundary
# ---------------------------------------------------------------------------

EDGES = [(p, L) for p in POINTS for L in LINES if p in L]     # 21 oriented p->L
EDGE_INDEX = {e: i for i, e in enumerate(EDGES)}
VERTS = [("P", p) for p in POINTS] + [("L", L) for L in LINES]  # 14
VERT_INDEX = {v: i for i, v in enumerate(VERTS)}


def edge_perm(g):
    out = [0] * len(EDGES)
    for i, (p, L) in enumerate(EDGES):
        out[i] = EDGE_INDEX[(apply(g, p), line_image(g, L))]
    return out


PERM = {g: edge_perm(g) for g in G}


def perm_mat(g):
    P = sp.zeros(len(EDGES), len(EDGES))
    for i, pi in enumerate(PERM[g]):
        P[pi, i] = 1
    return P


def integer_boundary():
    """14 x 21 integer boundary matrix of the Heawood graph (edges p -> L)."""
    D = sp.zeros(len(VERTS), len(EDGES))
    for j, (p, L) in enumerate(EDGES):
        D[VERT_INDEX[("L", L)], j] += 1
        D[VERT_INDEX[("P", p)], j] -= 1
    return D


# ---------------------------------------------------------------------------
# Conjugacy classes and the Burnside-Dixon character table of G
# ---------------------------------------------------------------------------

def conjugacy_classes():
    """Conjugacy classes of G; returns (classes, inv) as in the source suite."""
    seen = set()
    classes = []
    for g in G:
        if g in seen:
            continue
        cls = set()
        for h in G:
            cls.add(matmul(matmul(h, g), INV[h]))
        seen |= cls
        classes.append(frozenset(cls))
    return classes, dict(INV)


def class_multiplication_and_table(classes, inv):
    """Complex character table of G via the Burnside-Dixon class algebra.

    Returns (reps, sizes, inv_class, table); row order is the eigenvector
    order of the generic class-algebra combination (not sorted by degree).
    """
    k = len(classes)
    reps = [next(iter(c)) for c in classes]
    sizes = [len(c) for c in classes]
    n = len(G)
    elt_class = {}
    for idx, c in enumerate(classes):
        for g in c:
            elt_class[g] = idx
    inv_class = [elt_class[inv[reps[i]]] for i in range(k)]

    struct = []
    for i in range(k):
        Mi = [[0] * k for _ in range(k)]
        Ci = classes[i]
        for l in range(k):
            gl = reps[l]
            cnt = [0] * k
            for x in Ci:
                cnt[elt_class[matmul(inv[x], gl)]] += 1
            for j in range(k):
                Mi[j][l] = cnt[j]
        struct.append(sp.Matrix(Mi))

    combo = sp.zeros(k, k)
    for i in range(k):
        combo += sp.Integer(1 + i * i) * struct[i]
    charvectors = []
    for _, _mult, vecs in combo.eigenvects():
        charvectors.extend(vecs)
    assert len(charvectors) == k, f"got {len(charvectors)} eigenvectors, want {k}"

    table = []
    for v in charvectors:
        omega = []
        for i in range(k):
            Mv = struct[i] * v
            ratio = next(sp.simplify(Mv[r] / v[r]) for r in range(k) if v[r] != 0)
            omega.append(ratio)
        s = sum(sp.Abs(omega[i]) ** 2 / sizes[i] for i in range(k))
        chi1 = sp.nsimplify(sp.simplify(sp.sqrt(sp.nsimplify(n / s))))
        row = [sp.simplify(omega[i] * chi1 / sizes[i]) for i in range(k)]
        table.append(row)
    return reps, sizes, inv_class, table


def inner_product(chi, psi, sizes, n):
    return sp.simplify(
        sum(sizes[i] * chi[i] * sp.conjugate(psi[i]) for i in range(len(sizes))) / n)


# ---------------------------------------------------------------------------
# Generic small-group helpers (closure, orders, Dixon table, BFS isomorphism)
# ---------------------------------------------------------------------------

def generic_order(m, mul, ident):
    x, n = m, 1
    while x != ident:
        x = mul(x, m)
        n += 1
    return n


def generic_inverse(m, mul, ident):
    o = generic_order(m, mul, ident)
    x = ident
    for _ in range(o - 1):
        x = mul(x, m)
    return x


def closure(gens, mul, ident):
    seen = {ident}
    q = deque([ident])
    gens = list(gens)
    while q:
        x = q.popleft()
        for g in gens:
            y = mul(x, g)
            if y not in seen:
                seen.add(y)
                q.append(y)
    return seen


def subgroup_closure(gens):
    """Closure inside G."""
    return frozenset(closure(gens, matmul, ID))


def bfs_iso(genA, genB, mulA, mulB, idA, idB, size):
    """Word-correspondence map genA[i] -> genB[i]; returns the dict iff it is
    conflict-free, total and bijective (hence a group isomorphism)."""
    fw = {idA: idB}
    q = deque([idA])
    while q:
        x = q.popleft()
        fx = fw[x]
        for gA, gB in zip(genA, genB):
            y = mulA(x, gA)
            fy = mulB(fx, gB)
            if y in fw:
                if fw[y] != fy:
                    return None
            else:
                fw[y] = fy
                q.append(y)
    if len(fw) != size or len(set(fw.values())) != size:
        return None
    return fw


def dixon_character_table(elements, mul, ident):
    """Burnside-Dixon character table of an arbitrary small group.

    Returns (reps, sizes, classes, elt_class, table).
    """
    inv = {g: generic_inverse(g, mul, ident) for g in elements}
    seen, classes = set(), []
    for g in elements:
        if g in seen:
            continue
        cls = frozenset(mul(mul(h, g), inv[h]) for h in elements)
        seen |= cls
        classes.append(cls)
    k = len(classes)
    reps = [next(iter(c)) for c in classes]
    sizes = [len(c) for c in classes]
    n = len(elements)
    ecl = {}
    for idx, c in enumerate(classes):
        for g in c:
            ecl[g] = idx
    struct = []
    for i in range(k):
        Mi = sp.zeros(k, k)
        Ci = classes[i]
        for l in range(k):
            gl = reps[l]
            cnt = [0] * k
            for x in Ci:
                cnt[ecl[mul(inv[x], gl)]] += 1
            for j in range(k):
                Mi[j, l] = cnt[j]
        struct.append(Mi)
    combo = sp.zeros(k, k)
    for i in range(k):
        combo += sp.Integer(1 + i * i) * struct[i]
    vals = []
    for _, _mult, vecs in combo.eigenvects():
        vals.extend(vecs)
    assert len(vals) == k
    table = []
    for v in vals:
        omega = []
        for i in range(k):
            Mv = struct[i] * v
            ratio = next(sp.simplify(Mv[r] / v[r]) for r in range(k) if v[r] != 0)
            omega.append(ratio)
        s = sum(sp.Abs(omega[i]) ** 2 / sizes[i] for i in range(k))
        chi1 = sp.nsimplify(sp.sqrt(sp.nsimplify(n / s)))
        row = [sp.simplify(omega[i] * chi1 / sizes[i]) for i in range(k)]
        table.append(row)
    return reps, sizes, classes, ecl, table


# ---------------------------------------------------------------------------
# The eight fixed-sector subgroup representatives (objects of Def 3.1)
# ---------------------------------------------------------------------------

NAMES = ["C2 involution", "C3 cyclic", "C4 cyclic", "V4 rooted", "V4 transverse",
         "S3 flag", "C7 Singer", "D8 rooted"]


def find_objects():
    """Deterministic representatives of the eight fixed-sector types.

    Returns (objs, v4reps) exactly as the source suite: objs maps the six
    singleton-type names to subgroups; v4reps is the pair of V4 class
    representatives in enumeration order.
    """
    involutions = [g for g in G if order_of(g) == 2]
    order3 = [g for g in G if order_of(g) == 3]
    order4 = [g for g in G if order_of(g) == 4]
    order7 = [g for g in G if order_of(g) == 7]

    objs = {}
    objs["C2 involution"] = subgroup_closure([involutions[0]])
    objs["C3 cyclic"] = subgroup_closure([order3[0]])
    objs["C4 cyclic"] = subgroup_closure([order4[0]])
    objs["C7 Singer"] = subgroup_closure([order7[0]])

    v4s = {}
    for a, b in itertools.combinations(involutions, 2):
        if matmul(a, b) == matmul(b, a):
            H = subgroup_closure([a, b])
            if len(H) == 4:
                v4s[H] = True

    def conj_class_of_subgroup(H):
        cls = set()
        for g in G:
            gi = INV[g]
            cls.add(frozenset(matmul(matmul(g, h), gi) for h in H))
        return frozenset(cls)

    classes = []
    for H in v4s:
        cc = conj_class_of_subgroup(H)
        if cc not in classes:
            classes.append(cc)
    v4reps = [next(iter(cc)) for cc in classes]

    S3 = None
    for a in order3:
        for t in involutions:
            H = subgroup_closure([a, t])
            if len(H) == 6:
                S3 = H
                break
        if S3:
            break
    objs["S3 flag"] = S3

    D8 = None
    for a in order4:
        for t in involutions:
            H = subgroup_closure([a, t])
            if len(H) == 8:
                D8 = H
                break
        if D8:
            break
    objs["D8 rooted"] = D8
    return objs, v4reps


def fixed_sector_subgroups():
    """Canonical name -> subgroup dict for the eight Def 3.1 objects."""
    objs, v4reps = find_objects()
    return {"C2 involution": objs["C2 involution"], "C3 cyclic": objs["C3 cyclic"],
            "C4 cyclic": objs["C4 cyclic"], "V4 rooted": v4reps[0],
            "V4 transverse": v4reps[1], "S3 flag": objs["S3 flag"],
            "C7 Singer": objs["C7 Singer"], "D8 rooted": objs["D8 rooted"]}


# ---------------------------------------------------------------------------
# SL(2,q) helpers used by several certs (weak sector, canonical cover)
# ---------------------------------------------------------------------------

def sl2_elements(q):
    """All of SL(2, F_q) as 4-tuples (a,b,c,d) row-major, det = 1 mod q."""
    return [m for m in itertools.product(range(q), repeat=4)
            if (m[0] * m[3] - m[1] * m[2]) % q == 1]


def sl2_mul(q):
    def mul(m, n):
        a, b, c, d = m
        e, f, g, h = n
        return ((a * e + b * g) % q, (a * f + b * h) % q,
                (c * e + d * g) % q, (c * f + d * h) % q)
    return mul


SL2_ID = (1, 0, 0, 1)
