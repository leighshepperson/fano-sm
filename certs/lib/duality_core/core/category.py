#!/usr/bin/env python3
"""The fixed-sector transporter category (Def 3.1) — shared cached builder.

Objects   : the 8 fixed-sector subgroups A <= G = GL(3,F_2), one per type.
Morphisms : Hom(A,B) = left B-cosets of the transporter {g : gAg^-1 <= B};
            composition (Cg2)(Bg1) = C(g2 g1).
Coeff.    : contravariant F(A) = St^A, the A-fixed saturated sublattice of the
            integer Steinberg lattice St = ker(boundary; Z) (rank 8);
            F([g]: A->B) : St^B -> St^A, v |-> g^{-1} v (integral: g permutes
            oriented edges).
Cochains  : unnormalised bar complex, C^n = (+)_{c_0->...->c_n} F(c_0).

build() returns the integer differentials d0 (164x16), d1 (1200x164), the
saturated kernel K of d1 (164x20), the 20x16 relation matrix M presenting
H^1 = ker(d1)/im(d0) in the K basis, and all index data.  The result is
cached on disk in ../../data keyed by a content hash of the core sources, so
the expensive build happens once; d2_columns() likewise caches the sparse
degree-2 differential (8020 x 1200) used by the H^2/H^3 certs.

This is a shared BUILDER (used by primary certs and adversarial twins alike);
it asserts only well-formedness (d1 d0 = 0, integrality), no paper claims.
"""
from __future__ import annotations

import hashlib
import os
import pickle

import sympy as sp

from group import (G, ID, INV, PERM, NAMES, matmul, fixed_sector_subgroups,
                   integer_boundary, EDGES)
from intlinalg import saturated_kernel, to_int_rows, int_matmul

_CORE_DIR = os.path.dirname(os.path.abspath(__file__))
# Vendored: cache pickles live inside the vendored heawood/ subtree
# (heawood/data), never outside the fano-papers tree.
_DATA_DIR = os.path.normpath(os.path.join(_CORE_DIR, "..", "data"))
_MEMO = {}


def _content_hash():
    h = hashlib.sha256()
    for fn in ("group.py", "category.py", "intlinalg.py"):
        with open(os.path.join(_CORE_DIR, fn), "rb") as fh:
            h.update(fh.read())
    return h.hexdigest()[:16]


def _cache_path(tag):
    return os.path.join(_DATA_DIR, f"{tag}_{_content_hash()}.pkl")


def _load(tag):
    if tag in _MEMO:
        return _MEMO[tag]
    path = _cache_path(tag)
    if os.path.exists(path):
        with open(path, "rb") as fh:
            obj = pickle.load(fh)
        _MEMO[tag] = obj
        return obj
    return None


def _store(tag, obj):
    os.makedirs(_DATA_DIR, exist_ok=True)
    path = _cache_path(tag)
    with open(path, "wb") as fh:
        pickle.dump(obj, fh)
    _MEMO[tag] = obj


def _build_complex():
    sub = fixed_sector_subgroups()
    St = saturated_kernel(integer_boundary())        # 21 x 8, saturated

    def fixed_basis(A):
        from group import perm_mat
        blocks = [(perm_mat(g) - sp.eye(len(EDGES))) * St for g in (A - {ID})]
        Y = saturated_kernel(sp.Matrix.vstack(*blocks))
        return St * Y                                 # 21 x d, saturated

    basis = {nm: fixed_basis(sub[nm]) for nm in NAMES}
    dim = {nm: basis[nm].shape[1] for nm in NAMES}

    def transporter(A, B):
        return [g for g in G
                if frozenset(matmul(matmul(g, a), INV[g]) for a in A) <= B]

    def reps(A, B):
        seen, out = set(), []
        for g in transporter(A, B):
            key = frozenset(matmul(b, g) for b in B)
            if key not in seen:
                seen.add(key)
                out.append(g)
        return out

    morph = {(a, b): reps(sub[a], sub[b]) for a in NAMES for b in NAMES}

    def restriction(g, a, b):
        Ba, Bb = basis[a], basis[b]
        pj = PERM[INV[g]]
        cols = []
        for k in range(dim[b]):
            u = Bb[:, k]
            gu = sp.zeros(len(EDGES), 1)
            for i in range(len(EDGES)):
                gu[pj[i], 0] = u[i, 0]
            sol, _ = Ba.gauss_jordan_solve(gu)
            cols.append(sol)
        return sp.Matrix.hstack(*cols) if cols else sp.zeros(dim[a], 0)

    Fmat = {(a, b, g): restriction(g, a, b)
            for a in NAMES for b in NAMES for g in morph[(a, b)]}

    C0 = [(a, i) for a in NAMES for i in range(dim[a])]
    C0i = {t: n for n, t in enumerate(C0)}
    mor1 = [(a, b, g) for a in NAMES for b in NAMES for g in morph[(a, b)]]
    C1 = [(m, i) for m in mor1 for i in range(dim[m[0]])]
    C1i = {t: n for n, t in enumerate(C1)}
    mor2 = [((a, b, g1), (b, c, g2))
            for (a, b, g1) in mor1 for (b2, c, g2) in mor1 if b2 == b]
    C2 = [(pair, i) for pair in mor2 for i in range(dim[pair[0][0]])]
    C2i = {t: n for n, t in enumerate(C2)}

    def compose_rep(a, g1, b, g2, c):
        gcomp = matmul(g2, g1)
        key = frozenset(matmul(x, gcomp) for x in sub[c])
        for g in morph[(a, c)]:
            if frozenset(matmul(x, g) for x in sub[c]) == key:
                return g
        raise RuntimeError("composite not found")

    d0 = sp.zeros(len(C1), len(C0))
    for (a, b, g) in mor1:
        Fm = Fmat[(a, b, g)]
        for i in range(dim[a]):
            r = C1i[((a, b, g), i)]
            for j in range(dim[b]):
                d0[r, C0i[(b, j)]] += Fm[i, j]
            d0[r, C0i[(a, i)]] += -1

    d1 = sp.zeros(len(C2), len(C1))
    for ((a, b, g1), (b, c, g2)) in mor2:
        Fm1 = Fmat[(a, b, g1)]
        gcomp = compose_rep(a, g1, b, g2, c)
        for i in range(dim[a]):
            r = C2i[(((a, b, g1), (b, c, g2)), i)]
            for j in range(dim[b]):
                d1[r, C1i[((b, c, g2), j)]] += Fm1[i, j]
            d1[r, C1i[((a, c, gcomp), i)]] += -1
            d1[r, C1i[((a, b, g1), i)]] += 1

    # well-formedness (fast plain-int product)
    prod = int_matmul(to_int_rows(d1), to_int_rows(d0))
    assert all(all(x == 0 for x in row) for row in prod), "d1 d0 != 0"

    # H^1 presentation: K = saturated ker(d1); M = im(d0) in the K basis
    K = saturated_kernel(d1)                          # 164 x 20
    Mcols = []
    for j in range(d0.shape[1]):
        sol, _params = K.gauss_jordan_solve(d0[:, j])
        Mcols.append(sol)
    M = sp.Matrix.hstack(*Mcols)                      # 20 x 16, integral
    assert all(sp.Rational(M[i, j]).q == 1
               for i in range(M.rows) for j in range(M.cols)), "M not integral"

    return {
        "d0": d0, "d1": d1, "K": K, "M": M,
        "dim": dim, "names": NAMES,
        "C0": C0, "C0i": C0i, "C1": C1, "C1i": C1i, "C2": C2, "C2i": C2i,
        "mor1": mor1, "mor2": mor2, "Fmat": Fmat,
        "morph": morph, "sub": sub, "basis": basis, "St": St,
    }


def build():
    """Cached transporter-category complex (see module docstring)."""
    data = _load("complex")
    if data is None:
        data = _build_complex()
        _store("complex", data)
    return data


def compose_rep(data, a, g1, b, g2, c):
    """Representative of the composite (c,g2) o (b,g1) : a -> c."""
    sub, morph = data["sub"], data["morph"]
    gcomp = matmul(g2, g1)
    key = frozenset(matmul(x, gcomp) for x in sub[c])
    for g in morph[(a, c)]:
        if frozenset(matmul(x, g) for x in sub[c]) == key:
            return g
    raise RuntimeError("composite not found")


def d2_columns():
    """Sparse degree-2 differential d2 : C^2 -> C^3 as integer column dicts.

    Returns (cols, n_C3, n_C2, mor3_len); cached on disk.
    """
    cached = _load("d2cols")
    if cached is not None:
        return cached
    data = build()
    dim, morph, Fmat = data["dim"], data["morph"], data["Fmat"]
    mor1, C2i = data["mor1"], data["C2i"]

    mor3 = [((a, b, g1), (b, c, g2), (c, d, g3))
            for (a, b, g1) in mor1 for (b2, c, g2) in mor1 if b2 == b
            for (c2, d, g3) in mor1 if c2 == c]
    C3 = [(tri, i) for tri in mor3 for i in range(dim[tri[0][0]])]
    C3i = {t: k for k, t in enumerate(C3)}

    cols = [dict() for _ in range(len(data["C2"]))]
    for tri in mor3:
        (a, b, g1), (_b2, c, g2), (_c2, d, g3) = tri
        Fm1 = Fmat[(a, b, g1)]
        comp21 = compose_rep(data, a, g1, b, g2, c)
        comp32 = compose_rep(data, b, g2, c, g3, d)
        for i in range(dim[a]):
            rrow = C3i[(tri, i)]
            for j in range(dim[b]):
                cidx = C2i[(((b, c, g2), (c, d, g3)), j)]
                cols[cidx][rrow] = cols[cidx].get(rrow, 0) + int(Fm1[i, j])
            cidx = C2i[(((a, c, comp21), (c, d, g3)), i)]
            cols[cidx][rrow] = cols[cidx].get(rrow, 0) - 1
            cidx = C2i[(((a, b, g1), (b, d, comp32)), i)]
            cols[cidx][rrow] = cols[cidx].get(rrow, 0) + 1
            cidx = C2i[(((a, b, g1), (b, c, g2)), i)]
            cols[cidx][rrow] = cols[cidx].get(rrow, 0) - 1
    cols = [{r: v for r, v in c.items() if v != 0} for c in cols]
    result = (cols, len(C3), len(data["C2"]), len(mor3))
    _store("d2cols", result)
    return result


def d3_columns():
    """Sparse degree-3 differential d3 : C^3 -> C^4 as integer column dicts.

    Returns (cols, n_C4, n_C3, mor4_len); cached on disk.
    """
    cached = _load("d3cols")
    if cached is not None:
        return cached
    data = build()
    dim, Fmat = data["dim"], data["Fmat"]
    mor1, mor2 = data["mor1"], data["mor2"]

    mor3 = [(m1, m2, m3) for (m1, m2) in mor2 for m3 in mor1 if m2[1] == m3[0]]
    C3 = [(tri, i) for tri in mor3 for i in range(dim[tri[0][0]])]
    C3i = {t: k for k, t in enumerate(C3)}
    mor4 = [(m1, m2, m3, m4) for (m1, m2, m3) in mor3
            for m4 in mor1 if m3[1] == m4[0]]
    C4i = {}
    k = 0
    for q in mor4:
        for i in range(dim[q[0][0]]):
            C4i[(q, i)] = k
            k += 1
    n_C4 = k

    cols = [dict() for _ in range(len(C3))]
    for q in mor4:
        m1, m2, m3, m4 = q
        (a, b, g1), (_b2, c, g2), (_c2, d, g3), (_d2, e, g4) = m1, m2, m3, m4
        Fm1 = Fmat[(a, b, g1)]
        c21 = compose_rep(data, a, g1, b, g2, c)
        c32 = compose_rep(data, b, g2, c, g3, d)
        c43 = compose_rep(data, c, g3, d, g4, e)
        for i in range(dim[a]):
            r = C4i[(q, i)]
            for j in range(dim[b]):
                ci = C3i[((m2, m3, m4), j)]
                cols[ci][r] = cols[ci].get(r, 0) + int(Fm1[i, j])
            ci = C3i[(((a, c, c21), m3, m4), i)]
            cols[ci][r] = cols[ci].get(r, 0) - 1
            ci = C3i[((m1, (b, d, c32), m4), i)]
            cols[ci][r] = cols[ci].get(r, 0) + 1
            ci = C3i[((m1, m2, (c, e, c43)), i)]
            cols[ci][r] = cols[ci].get(r, 0) - 1
            ci = C3i[((m1, m2, m3), i)]
            cols[ci][r] = cols[ci].get(r, 0) + 1
    cols = [{r: v for r, v in c.items() if v != 0} for c in cols]
    result = (cols, n_C4, len(C3), len(mor4))
    _store("d3cols", result)
    return result
