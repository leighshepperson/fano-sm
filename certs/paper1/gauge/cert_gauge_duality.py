#!/usr/bin/env python3
"""Certificate for Prop 3.5 (duality).

STATEMENT (THEOREMS.md, Prop 3.5, as amended in the R1 fix round): the
polarity sigma(p) = p^perp induces (outer, inner-independent) an involution
of Pi whose signs depend on the declared coefficient transport.  Two
transports act on the oriented edge basis of C_1:

  * ORIENTED-CHAIN transport (the paper's declared convention): the oriented
    edge (p -> L) is sent to the oriented 1-chain from sigma(p) to sigma(L),
    i.e. (p, L) |-> -(L^perp, p^perp) -- MINUS the edge permutation.  This is
    a genuine chain map over the vertex permutation (commutes with the
    boundary).  Under it the involution of Pi acts as -1 on the colour Z/3
    and with eigenvalues (+1,+1,-1,-1) on Z^4.

  * PLAIN-PERMUTATION transport: (p, L) |-> (L^perp, p^perp), which
    anticommutes with the boundary but equally preserves St.  It differs
    from the first by the coefficient automorphism -1, so every sign flips:
    +1 on the torsion, eigenvalues (-1,-1,+1,+1) on Z^4.

Since the free spectrum is balanced, the two conventions are not
distinguished by any eigenvalue multiset; the cohomological sign on the
torsion is a statement RELATIVE to the declared transport.  The
convention-free content is: the object swap V4^r <-> V4^t (and the two S4
classes, checked in cert_4_1), the balanced 2+2 free spectrum, and -- at
group level, hand-proved in the paper (Lemma 4.5(ii)) -- that the outer
automorphism swaps the conjugate triplets and hence inverts the colour
CHARACTER.

PROOF STATUS: hand-proved-in-paper (group level: outer swaps the conjugate
triplets => inverts the colour character) + cert (the integral H^1 matrices
under both transport conventions).

Migrated from: v7_duality.py (dead well-definedness scaffolding removed; the
rigorous torsion-to-torsion check retained).  The S4-classes swap is checked
in cert_4_1 (point vs line stabilisers).
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "core"))

import sympy as sp  # noqa: E402

from category import build  # noqa: E402
from group import (G, ID, INV, PERM, NAMES, POINTS, matmul,  # noqa: E402
                   order_of, EDGES, EDGE_INDEX)
from intlinalg import snf_with_transforms  # noqa: E402


def dot(a, b):
    return (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) % 2


def sigma_point(p):
    return frozenset(q for q in POINTS if dot(q, p) == 0)


def sigma_line(L):
    for p in POINTS:
        if all(dot(q, p) == 0 for q in L):
            return p
    raise RuntimeError


def sigma_edge_perm():
    perm = [0] * len(EDGES)
    for i, (p, L) in enumerate(EDGES):
        perm[i] = EDGE_INDEX[(sigma_line(L), sigma_point(p))]
    return perm


def conj_by_sigma(g):
    def act(p):
        Lp = sigma_point(p)                      # sigma^{-1} = sigma
        gL = frozenset(g_apply(g, q) for q in Lp)
        return sigma_line(gL)
    cols = tuple(act(e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    return cols


def g_apply(g, v):
    from group import apply
    return apply(g, v)


def run():
    checks = {}

    # ---- 1. sigma is a graph involution ----
    sperm = sigma_edge_perm()
    checks["sigma_edge_permutation_valid"] = sorted(sperm) == list(range(21))
    checks["sigma_is_involution_on_edges"] = (
        [sperm[sperm[i]] for i in range(21)] == list(range(21)))

    # ---- 2. conjugation by sigma lands in G (the outer action) ----
    conj = {g: conj_by_sigma(g) for g in G}
    Gset = set(G)
    checks["conjugation_lands_in_G"] = all(conj[g] in Gset for g in G)
    checks["conjugation_is_automorphism_sample"] = all(
        conj[matmul(g, h)] == matmul(conj[g], conj[h])
        for g in G[:20] for h in G[:20])
    checks["conjugation_order_preserving_sample"] = all(
        order_of(conj[g]) == order_of(g) for g in G[:40])

    # ---- 3. object map: fixes six types, swaps the two V4 types ----
    data = build()
    sub, basis, dim, morph = data["sub"], data["basis"], data["dim"], data["morph"]
    d0, d1, K, M = data["d0"], data["d1"], data["K"], data["M"]

    def type_of(H):
        for nm in NAMES:
            A = sub[nm]
            if len(A) != len(H):
                continue
            for x in G:
                xi = INV[x]
                if frozenset(matmul(matmul(x, h), xi) for h in H) == A:
                    return nm, x
        return None, None

    typemap, hmap = {}, {}
    for nm in NAMES:
        Hs = frozenset(conj[g] for g in sub[nm])
        nm2, x = type_of(Hs)
        typemap[nm] = nm2
        hmap[nm] = x
    swaps = {nm: typemap[nm] for nm in NAMES if typemap[nm] != nm}
    checks["object_map_is_bijection"] = sorted(typemap.values()) == sorted(NAMES)
    checks["swaps_exactly_the_two_V4_types"] = (
        swaps == {"V4 rooted": "V4 transverse", "V4 transverse": "V4 rooted"})

    # ---- 4. cochain maps under the two transport conventions ----
    # sign = -1: ORIENTED-CHAIN transport (the paper's declared convention),
    #            (p, L) |-> -(L^perp, p^perp), a chain map (commutes with d).
    # sign = +1: PLAIN-PERMUTATION transport, (p, L) |-> (L^perp, p^perp),
    #            anticommutes with the boundary but preserves St.

    def phi_perm(nm):
        hp = PERM[hmap[nm]]
        return [hp[sperm[i]] for i in range(21)]

    def phi_matrix(nm, sign):
        nm2 = typemap[nm]
        Ba, Bb = basis[nm], basis[nm2]
        pp = phi_perm(nm)
        cols = []
        for k in range(dim[nm]):
            u = Ba[:, k]
            v = sp.zeros(21, 1)
            for i in range(21):
                v[pp[i], 0] = sign * u[i, 0]
            sol, _ = Bb.gauss_jordan_solve(v)
            cols.append(sol)
        return sp.Matrix.hstack(*cols)

    def morph_image(a, b, g, conjmap, hm, tm):
        a2, b2 = tm[a], tm[b]
        g2 = matmul(hm[b], matmul(conjmap[g], INV[hm[a]]))
        key = frozenset(matmul(x, g2) for x in sub[b2])
        for gg in morph[(a2, b2)]:
            if frozenset(matmul(x, gg) for x in sub[b2]) == key:
                return (a2, b2, gg)
        raise RuntimeError("morphism image not found")

    C0 = data["C0"]
    C0i = data["C0i"]
    mor1 = data["mor1"]
    C1 = data["C1"]
    C1i = data["C1i"]

    U, S, _Vt = snf_with_transforms(M)
    dfac = [int(S[i, i]) for i in range(min(S.shape))]
    checks["smith_1_15_then_3"] = dfac == [1] * 15 + [3]
    Uinv = U.inv()

    def transport_action(sign, tag):
        """Induced action on Pi under the given transport; returns the
        Smith-basis matrix Q (or None on failure) and records checks."""
        Phi = {nm: phi_matrix(nm, sign) for nm in NAMES}
        checks[f"phi_integral[{tag}]"] = all(
            sp.Rational(Phi[nm][i, j]).q == 1
            for nm in NAMES
            for i in range(Phi[nm].rows) for j in range(Phi[nm].cols))

        T0 = sp.zeros(len(C0), len(C0))
        for a in NAMES:
            a2 = typemap[a]
            Pm = Phi[a]
            for i in range(dim[a]):
                for j in range(dim[a2]):
                    T0[C0i[(a2, j)], C0i[(a, i)]] += Pm[j, i]

        T1 = sp.zeros(len(C1), len(C1))
        for (a, b, g) in mor1:
            m2 = morph_image(a, b, g, conj, hmap, typemap)
            Pm = Phi[a]
            for i in range(dim[a]):
                for j in range(dim[m2[0]]):
                    T1[C1i[(m2, j)], C1i[((a, b, g), i)]] += Pm[j, i]

        checks[f"functoriality_T1_d0_eq_d0_T0[{tag}]"] = (
            T1 * d0 - d0 * T0).is_zero_matrix

        TK = T1 * K
        Xcols = [K.gauss_jordan_solve(TK[:, j])[0] for j in range(K.cols)]
        X = sp.Matrix.hstack(*Xcols)
        checks[f"T_preserves_ker_d1[{tag}]"] = all(
            sp.Rational(X[i, j]).q == 1 for i in range(20) for j in range(20))

        inim = True
        for j in range(M.cols):
            sol, _params = M.gauss_jordan_solve(X * M[:, j])
            if any(sp.Rational(x).q != 1 for x in sol):
                inim = False
        checks[f"T_preserves_im_d0[{tag}]"] = inim

        Q = U * X * Uinv
        checks[f"Q_integral[{tag}]"] = all(
            sp.Rational(Q[i, j]).q == 1 for i in range(20) for j in range(20))

        # torsion coordinate 15 (invariant factor 3), free coords 16..19;
        # the class of e_15 has order 3, so its image has zero free part
        checks[f"torsion_maps_to_torsion[{tag}]"] = all(
            int(Q[i, 15]) == 0 for i in range(16, 20))

        F = Q[16:20, 16:20]
        checks[f"free_action_integral_4x4[{tag}]"] = all(
            sp.Rational(F[i, j]).q == 1 for i in range(4) for j in range(4))

        Q2 = Q * Q
        checks[f"involution_on_torsion[{tag}]"] = (
            (int(Q2[15, 15]) % 3) == 1
            and all(int(Q2[i, 15]) == 0 for i in range(16, 20)))
        checks[f"involution_on_free_part[{tag}]"] = (
            F * F - sp.eye(4)).is_zero_matrix

        eigs = F.eigenvals()
        eig_list = sorted(int(k) for k, v in eigs.items() for _ in range(v))
        checks[f"free_eigenvalues_pm1[{tag}]"] = set(eig_list) <= {-1, 1}
        checks[f"free_split_2_plus_2[{tag}]"] = eig_list == [-1, -1, 1, 1]
        t_action = int(Q[15, 15]) % 3
        return Q, t_action, eig_list

    Q_chain, t_chain, eig_chain = transport_action(-1, "oriented-chain")
    Q_perm, t_perm, eig_perm = transport_action(+1, "plain-permutation")

    # the paper's declared convention: torsion action -1, free (+1,+1,-1,-1)
    checks["TORSION_ACTION_MINUS1_UNDER_ORIENTED_CHAIN_TRANSPORT"] = (
        t_chain == 2)   # -1 mod 3
    checks["free_plus_eigenspace_dim2[oriented-chain]"] = (
        eig_chain.count(1) == 2)
    # the opposite convention: every sign flips, torsion action +1
    checks["TORSION_ACTION_PLUS1_UNDER_PLAIN_PERMUTATION_TRANSPORT"] = (
        t_perm == 1)
    # the two transports differ exactly by the global sign on Pi
    checks["transports_differ_by_global_sign_on_Pi"] = (
        (Q_perm + Q_chain).is_zero_matrix)
    # balanced spectrum: the free eigenvalue multiset cannot distinguish them
    checks["balanced_free_spectrum_convention_blind"] = (
        eig_chain == eig_perm == [-1, -1, 1, 1])

    # ---- 6. inner conjugation acts trivially (canonicity of the h_A) ----
    g0 = next(g for g in G if order_of(g) == 7)
    conj0 = {g: matmul(g0, matmul(g, INV[g0])) for g in G}
    typemap0, hmap0 = {}, {}
    for nm in NAMES:
        Hs = frozenset(conj0[g] for g in sub[nm])
        nm2, x = type_of(Hs)
        typemap0[nm] = nm2
        hmap0[nm] = x
    checks["inner_conjugation_types_fixed"] = all(
        typemap0[nm] == nm for nm in NAMES)

    p0 = PERM[g0]

    def phi_matrix0(nm):
        Ba, Bb = basis[nm], basis[typemap0[nm]]
        hp = PERM[hmap0[nm]]
        pp = [hp[p0[i]] for i in range(21)]
        cols = []
        for k in range(dim[nm]):
            u = Ba[:, k]
            v = sp.zeros(21, 1)
            for i in range(21):
                v[pp[i], 0] = u[i, 0]
            sol, _ = Bb.gauss_jordan_solve(v)
            cols.append(sol)
        return sp.Matrix.hstack(*cols)

    Phi0 = {nm: phi_matrix0(nm) for nm in NAMES}
    T1_0 = sp.zeros(len(C1), len(C1))
    for (a, b, g) in mor1:
        m2 = morph_image(a, b, g, conj0, hmap0, typemap0)
        Pm = Phi0[a]
        for i in range(dim[a]):
            for j in range(dim[m2[0]]):
                T1_0[C1i[(m2, j)], C1i[((a, b, g), i)]] += Pm[j, i]
    TK0 = T1_0 * K
    X0 = sp.Matrix.hstack(*[K.gauss_jordan_solve(TK0[:, j])[0]
                            for j in range(K.cols)])
    Q0 = U * X0 * U.inv()
    inner_tors = int(Q0[15, 15]) % 3
    inner_free = Q0[16:20, 16:20]
    inner_tf_zero = all(int(Q0[i, 15]) == 0 for i in range(16, 20))
    checks["inner_acts_trivially_on_quotient"] = (
        inner_tors == 1 and inner_tf_zero
        and (inner_free - sp.eye(4)).is_zero_matrix)
    return checks


def main():
    checks = run()
    print("=== cert_gauge_duality: Prop 3.5 ===")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    ok = all(checks.values())
    print(f"ALL_CHECKS_PASSED = {ok}")
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
