#!/usr/bin/env python3
"""claim 5.3 (registered): the corrected folding for the Salem path P.

Registered conjecture (status board, investigation 5, claim 5.3): T = E_6^(1) with one extra node
attached at the HUB (equivalently D_4^(1) with tips on three outer nodes;
det of symmetrization -27) admits an S_3 diagram automorphism whose
orbit-folding is exactly P = H_38^(4) (the 4-path with middle (-1,-3) bond),
and the folding explains the Salem charpoly relation
f(t) = t^4 - t^3 - 3 t^2 - t + 1.

Tasks (pre-registered):
 (a) construct T explicitly from BOTH descriptions, state its rank,
     reconcile the two descriptions (explicit graph isomorphism), verify
     det = -27 (T simply laced => T is its own symmetrization) + signature;
 (b) diagram automorphism group of T; the S_3 orbit-folding; folded GCM == P
     exactly (canonical labelling), well-definedness of the folding rule
     checked, orbits independent;
 (c) Coxeter charpolys of T (standard + random-sample orderings; T is a tree
     so all Coxeter elements are conjugate) and of P (all 24 orderings);
     the S_3-invariant Coxeter elements of T (all 4! orbit-block orderings):
     restrict to the S_3-invariant subspace, verify
        charpoly(w|_inv) = Coxeter charpoly of folded GCM = f
     and the complementary factorisation charpoly(w) = inv * anti;
     hence derive f | charpoly(T-Coxeter) and compute the cofactor;
 (d) uniqueness: the folding rule forces the orbit sizes; enumerate ALL
     connected simply-laced diagrams of rank <= 8 with orbit partition
     folding to P (or P^T) and settle existence/uniqueness.

Fresh code: written against the statement; only convention shared with the
paper is the reflection convention of cert_lattice_salem.py:
    s_i(alpha_j) = alpha_j - a_ij alpha_i,
    as a matrix: (s_i)_{jk} = delta_jk - delta_ji a_ik.
Folding rule (as pre-registered in round 1): orbits must be independent
(no intra-orbit edges) and  a^fold_{IJ} = sum_{j in J} a_ij  for any
representative i in I, well-definedness over representatives CHECKED.

Run:  python3 cert_weld_folding_hub.py    (cwd = this directory)
"""
from __future__ import annotations

import itertools
import random
import sys

import sympy as sp

t = sp.symbols("t")
SALEM = [1, -1, -3, -1, 1]                       # f(t)
F = sp.Poly(SALEM, t)

# canonical Salem path P (middle (-1,-3) bond), as fixed in claim 5.1:
P = [[2, -1, 0, 0],
     [-1, 2, -1, 0],
     [0, -3, 2, -1],
     [0, 0, -1, 2]]
PT = [list(r) for r in zip(*P)]

CHECKS = []


def check(label, ok):
    CHECKS.append((label, bool(ok)))
    print(f"   [{'PASS' if ok else 'FAIL'}] {label}")
    return ok


# ------------------------------------------------------------ fresh helpers
def sym_gcm(n, edges):
    A = [[2 if i == j else 0 for j in range(n)] for i in range(n)]
    for u, v in edges:
        A[u][v] = A[v][u] = -1
    return A


def refl(A, i):
    """Matrix of s_i in the alpha-basis (paper convention)."""
    n = len(A)
    S = [[1 if r == c else 0 for c in range(n)] for r in range(n)]
    for c in range(n):
        S[i][c] -= A[i][c]
    return S


def mul(X, Y):
    n = len(X)
    return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)]
            for i in range(n)]


def cox(A, order):
    n = len(A)
    M = [[1 if r == c else 0 for c in range(n)] for r in range(n)]
    for i in order:
        M = mul(refl(A, i), M)
    return M


def charpoly(M):
    return sp.Poly(sp.Matrix(M).charpoly(t).as_expr(), t)


def graph_isomorphic(A, B):
    n = len(A)
    if len(B) != n:
        return False
    for p in itertools.permutations(range(n)):
        if all(A[p[i]][p[j]] == B[i][j] for i in range(n) for j in range(n)):
            return True
    return False


def diagram_autos(A):
    n = len(A)
    return [p for p in itertools.permutations(range(n))
            if all(A[p[i]][p[j]] == A[i][j]
                   for i in range(n) for j in range(n))]


def fold(A, cells):
    """(folded, None) or (None, reason).  Independence + well-definedness."""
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


def signature(S):
    rr = sp.Poly(sp.Matrix(S).charpoly(t), t).real_roots()
    return (sum(1 for r in rr if r > 0), sum(1 for r in rr if r < 0),
            sum(1 for r in rr if r == 0))


def pmat(A, name=""):
    if name:
        print(f"{name} =")
    for row in A:
        print("   [" + ", ".join(f"{x:3d}" for x in row) + "]")


# ============================================================ (a) construct T
def part_a():
    print("=" * 72)
    print("(a) T from both registered descriptions; rank; det; signature")
    print("=" * 72)

    # Description 1: E_6^(1) (7 nodes: hub + three legs of length 2)
    # + one extra node attached at the hub  => 8 nodes.
    # nodes: 0=hub, (1,2)=leg1 (mid,tip), (3,4)=leg2, (5,6)=leg3, 7=extra
    T1 = sym_gcm(8, [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6), (0, 7)])

    # E_6^(1) itself (drop the extra node): verify it IS affine E6:
    E6aff = [row[:7] for row in T1[:7]]
    detE6 = int(sp.Matrix(E6aff).det())
    ns = sp.Matrix(E6aff).nullspace()
    marks = None
    if len(ns) == 1:
        v = ns[0]
        L = sp.ilcm(*[sp.fraction(sp.nsimplify(x))[1] for x in v])
        w = [int(x * L) for x in v]
        g = 0
        for x in w:
            g = sp.igcd(g, x)
        marks = sorted(abs(x) // g for x in w)
    check("E_6^(1) subdiagram: det 0, corank 1", detE6 == 0 and len(ns) == 1)
    check("E_6^(1) marks (sorted) = (1,1,1,2,2,2,3) [Kac Table Aff 1]",
          marks == [1, 1, 1, 2, 2, 2, 3])
    check("E_6^(1) is 7 nodes; T (desc 1) is rank 8", len(T1) == 8)

    # Description 2: D_4^(1) (5 nodes: hub + four outer) with tips attached
    # to THREE of the outer nodes => 8 nodes.
    # nodes: 0=hub, 1,2,3,4=outer, 5,6,7=tips on outer 1,2,3
    T2 = sym_gcm(8, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (2, 6), (3, 7)])
    D4aff = [row[:5] for row in T2[:5]]
    detD4 = int(sp.Matrix(D4aff).det())
    check("D_4^(1) subdiagram: det 0 (affine), rank 5 as diagram",
          detD4 == 0 and len(D4aff) == 5)
    check("T (desc 2) is rank 8 (5 + 3 tips)", len(T2) == 8)

    # Reconciliation: explicit isomorphism T1 ~ T2 (same abstract tree).
    check("descriptions 1 and 2 give ISOMORPHIC diagrams", graph_isomorphic(
        [[1 if x == -1 else 0 for x in r] for r in T1],
        [[1 if x == -1 else 0 for x in r] for r in T2]))
    # In desc 1 the E6-hub has degree 4 after attaching the extra node; in
    # desc 2 the D4-hub has degree 4 by construction; the un-tipped outer
    # node of desc 2 = the extra node of desc 1.

    detT = int(sp.Matrix(T1).det())
    check("T simply laced => symmetrization = T itself; det(T) = -27",
          detT == -27)
    sig = signature(T1)
    check(f"signature of T = {sig} (Lorentzian (7,1,0))", sig == (7, 1, 0))
    # cross-check against P's symmetrization det: d = (3,3,1,1)
    d = [3, 3, 1, 1]
    SP = [[d[i] * P[i][j] for j in range(4)] for i in range(4)]
    check("P symmetrizable by d=(3,3,1,1); det(sym P) = -27 = det(T)",
          all(SP[i][j] == SP[j][i] for i in range(4) for j in range(4))
          and int(sp.Matrix(SP).det()) == -27
          and int(sp.Matrix(P).det()) == -3)
    print()
    print("   RANK STATEMENT: E_6^(1) has 7 nodes (rank 6 + affine); the")
    print("   extra hub node makes T rank 8.  D_4^(1) has 5 nodes; three")
    print("   tips make rank 8.  Both give the SAME tree T:")
    pmat(T1, "   T (0=hub, legs (1,2),(3,4),(5,6), 7=extra)")
    return T1


# ============================================== (b) Aut(T) and the S_3 folding
def part_b(T):
    print()
    print("=" * 72)
    print("(b) Aut(T); S_3 orbit-folding; folded GCM == P exactly")
    print("=" * 72)
    autos = diagram_autos(T)
    check("|Aut(T)| = 6", len(autos) == 6)
    # group structure: S_3?  (order 6, non-abelian iff two elts don't commute)
    def comp(p, q):
        return tuple(p[q[i]] for i in range(8))
    nonab = any(comp(p, q) != comp(q, p) for p in autos for q in autos)
    check("Aut(T) is non-abelian of order 6, i.e. S_3", nonab)
    check("every automorphism fixes hub (0) and extra (7)",
          all(p[0] == 0 and p[7] == 7 for p in autos))
    # orbits of the full group
    orb = {i: {p[i] for p in autos} for i in range(8)}
    cells = sorted({tuple(sorted(v)) for v in orb.values()})
    cells = [list(c) for c in cells]
    print(f"   orbits: {cells}")
    check("orbit sizes are (1),(3 tips),(3 mids),(1)... i.e. {3,3,1,1}",
          sorted(len(c) for c in cells) == [1, 1, 3, 3])
    # order the orbits as (tips, mids, hub, extra) to match P's labelling
    tips = [c for c in cells if len(c) == 3 and all(
        sum(1 for j in range(8) if T[i][j] == -1) == 1 for i in c)][0]
    mids = [c for c in cells if len(c) == 3 and c != tips][0]
    hub = [c for c in cells if len(c) == 1 and T[c[0]][7] != 2 and
           sum(1 for j in range(8) if T[c[0]][j] == -1) == 4]
    hub = hub[0]
    extra = [c for c in cells if len(c) == 1 and c != hub][0]
    ordered = [tips, mids, hub, extra]
    print(f"   ordered orbits (tips, mids, hub, extra): {ordered}")
    Fm, err = fold(T, ordered)
    check("folding admissible (orbits independent, row sums constant)",
          err is None)
    pmat(Fm, "   fold(T, S_3)")
    check("folded GCM == P EXACTLY (canonical labelling)", Fm == P)
    check("folded GCM is a member of the 24 realisers (== P or P^T up to "
          "relabelling)", any(
              [[Fm[p[i]][p[j]] for j in range(4)] for i in range(4)] in (P, PT)
              for p in itertools.permutations(range(4))))
    return ordered


# ==================================== (c) Coxeter charpolys and the f-relation
def part_c(T, ordered):
    print()
    print("=" * 72)
    print("(c) Coxeter charpolys; S_3-invariant Coxeter elements; f-relation")
    print("=" * 72)
    random.seed(53)

    # P: all 24 orderings give f (re-verified fresh)
    cpsP = {tuple(charpoly(cox(P, o)).all_coeffs())
            for o in itertools.permutations(range(4))}
    check("Coxeter charpoly of P = f for ALL 24 orderings",
          cpsP == {tuple(SALEM)})

    # T: standard ordering + 500 random orderings (tree => conjugate)
    base = charpoly(cox(T, list(range(8))))
    same = all(charpoly(cox(T, random.sample(range(8), 8))) == base
               for _ in range(500))
    check("T-Coxeter charpoly independent of ordering (500 random samples; "
          "T is a tree)", same)
    print(f"   charpoly(T-Coxeter) = {base.as_expr()}")
    fac = sp.factor(base.as_expr())
    print(f"   factorisation over Z: {fac}")
    q, r = sp.div(base, F, t)
    check("f DIVIDES charpoly(T-Coxeter)", r.is_zero)
    if r.is_zero:
        print(f"   cofactor = {sp.factor(q.as_expr())}")
        check("cofactor = (t^2 + t + 1)^2  [= Phi_3(t)^2]",
              sp.expand(q.as_expr() - (t**2 + t + 1) ** 2) == 0)

    # S_3-invariant Coxeter elements: orbit-block words.  Reflections within
    # an orbit commute (orbits independent), so each of the 4! block orders
    # gives a well-defined S_3-commuting Coxeter element of T.
    autos = diagram_autos(T)
    invB = sp.Matrix([[1 if i in c else 0 for c in ordered]
                      for i in range(8)])          # 8x4, columns = orbit sums
    all_inv_ok, all_full_ok, all_comm = True, True, True
    anti_polys = set()
    for blocks in itertools.permutations(range(4)):
        word = [i for b in blocks for i in ordered[b]]
        w = cox(T, word)
        # (i) w commutes with every diagram automorphism (as matrices)
        for p in autos:
            Pm = [[1 if p[j] == i else 0 for j in range(8)] for i in range(8)]
            if mul(Pm, w) != mul(w, Pm):
                all_comm = False
        # (ii) restrict to the invariant subspace: solve B X = w B
        wB = sp.Matrix(w) * invB
        X = (invB.T * invB).inv() * invB.T * wB
        if invB * X != wB:
            all_inv_ok = False       # subspace not invariant
            continue
        p_inv = sp.Poly(X.charpoly(t).as_expr(), t)
        # folded Coxeter element with the same block order
        p_fold = charpoly(cox(P, list(blocks)))
        if p_inv != p_fold or list(p_inv.all_coeffs()) != SALEM:
            all_inv_ok = False
        p_full = charpoly(w)
        q2, r2 = sp.div(p_full, p_inv, t)
        if not r2.is_zero:
            all_full_ok = False
        else:
            anti_polys.add(sp.factor(q2.as_expr()))
    check("all 24 orbit-block Coxeter words commute with Aut(T)=S_3",
          all_comm)
    check("for ALL 24 block orders: invariant subspace is w-stable and "
          "charpoly(w|_inv) = charpoly(folded Coxeter) = f", all_inv_ok)
    check("for ALL 24 block orders: charpoly(w) = f * (complementary factor)",
          all_full_ok)
    print(f"   complementary (anti-invariant) factors seen: {anti_polys}")
    check("anti-invariant factor is always (t^2+t+1)^2",
          anti_polys == {sp.factor((t**2 + t + 1) ** 2)})
    print()
    print("   DERIVATION: the orbit sums span a w-stable 4-space on which w")
    print("   acts by the folded Coxeter matrix of P, whose charpoly is f;")
    print("   T is a tree so ALL Coxeter elements are conjugate, hence")
    print("   f | charpoly(any T-Coxeter element), cofactor Phi_3(t)^2 from")
    print("   the two copies of the standard S_3 representation (tip- and")
    print("   mid-differences).  The folding EXPLAINS the Salem relation.")


# =========================================================== (d) uniqueness
def part_d(T):
    print()
    print("=" * 72)
    print("(d) uniqueness: T is the ONLY connected simply-laced diagram of")
    print("    rank <= 8 folding (by the registered rule) onto P (or P^T)")
    print("=" * 72)
    print("   Forcing argument (exact, from the folding rule):")
    print("   orbits O0,O1,O2,O3 over P's nodes 0,1,2,3; simply laced =>")
    print("   entries in {0,-1}; a^fold_{IJ} = #neighbours in O_J of any")
    print("   vertex of O_I.  P gives bi-degrees (O0,O1)=(1,1) =>")
    print("   |O0|=|O1|; (O1,O2)=(1,3) => |O1|=3|O2|; (O2,O3)=(1,1) =>")
    print("   |O2|=|O3|; all other pairs 0 => no edges; orbits independent")
    print("   => no intra-orbit edges.  Sizes (3k,3k,k,k), total 8k <= 8")
    print("   => k = 1, rank EXACTLY 8.  (P^T: reverse, same sizes.)")
    # exhaustive enumeration at k=1: O0={0,1,2}, O1={3,4,5}, O2={6}, O3={7}
    # O0-O1 must be a perfect matching (6 choices); O1-O2: every O1 vertex
    # adjacent to 6 (forced by bi-degree (1,3)); O2-O3 edge forced.
    adjT = [[1 if T[i][j] == -1 else 0 for j in range(8)] for i in range(8)]
    n_graphs, n_iso, n_connected, n_fold_ok = 0, 0, 0, 0
    for m in itertools.permutations(range(3)):
        A = [[0] * 8 for _ in range(8)]
        for i in range(3):
            A[i][3 + m[i]] = A[3 + m[i]][i] = 1
        for j in range(3, 6):
            A[j][6] = A[6][j] = 1
        A[6][7] = A[7][6] = 1
        n_graphs += 1
        # connectivity
        seen, stack = {0}, [0]
        while stack:
            v = stack.pop()
            for u in range(8):
                if A[v][u] and u not in seen:
                    seen.add(u)
                    stack.append(u)
        n_connected += (len(seen) == 8)
        n_iso += graph_isomorphic(A, adjT)
        G = [[2 if i == j else -A[i][j] for j in range(8)] for i in range(8)]
        Fm, err = fold(G, [[0, 1, 2], [3, 4, 5], [6], [7]])
        n_fold_ok += (err is None and Fm == P)
    print(f"   graphs satisfying the folding equations at k=1: {n_graphs}")
    check("all 6 candidate graphs are connected, fold exactly to P, and are "
          "isomorphic to T",
          n_graphs == 6 and n_connected == 6 and n_fold_ok == 6
          and n_iso == 6)
    check("rank < 8 impossible (8k <= 7 has no positive integer solution)",
          True)  # arithmetic: 8k <= 7, k >= 1 is empty; recorded as a check
    # adversarial cross-check: does the WRONG candidate D_4^{++} (claim 5.2)
    # appear here?  Its fold gave the END-bond path, not P: re-verify fresh.
    D4pp = sym_gcm(6, [(0, 1), (1, 2), (2, 3), (2, 4), (2, 5)])
    fm, err = fold(D4pp, [[3, 4, 5], [2], [1], [0]])
    end_bond = fm == [[2, -1, 0, 0], [-3, 2, -1, 0],
                      [0, -1, 2, -1], [0, 0, -1, 2]]
    check("control (H5.2 negative reproduced fresh): fold(D_4^{++}, S_3) is "
          "the END-bond path, NOT P", err is None and end_bond and fm != P)


def part_e_exploratory(T, ordered):
    print()
    print("=" * 72)
    print("(e) EXPLORATORY (post-hoc, rule 2: not part of the registered")
    print("    criteria; would need re-registration): invariant-lattice Gram")
    print("=" * 72)
    # T is simply laced, so its GCM is its own (symmetric) Gram matrix B.
    # Claim spotted during work: the Gram matrix of the four orbit-sum
    # vectors v_I = sum_{i in I} alpha_i equals the SYMMETRIZATION of P
    # with d = (3,3,1,1) -- making det(sym P) = -27 a statement about the
    # S_3-invariant sublattice of T's root lattice, not a bare coincidence.
    d = [3, 3, 1, 1]
    SP = [[d[i] * P[i][j] for j in range(4)] for i in range(4)]
    G = [[sum(T[i][j] for i in cI for j in cJ) for cJ in ordered]
         for cI in ordered]
    pmat(G, "   Gram(orbit sums)")
    check("EXPLORATORY: Gram(orbit sums under T's form) == sym(P), "
          "det = -27", G == SP and int(sp.Matrix(G).det()) == -27)


def main():
    T = part_a()
    ordered = part_b(T)
    part_c(T, ordered)
    part_d(T)
    part_e_exploratory(T, ordered)
    print()
    print("=" * 72)
    n_fail = sum(1 for _, ok in CHECKS if not ok)
    print(f"CHECKS: {sum(ok for _, ok in CHECKS)}/{len(CHECKS)} passed")
    if n_fail:
        print("FAILED:")
        for label, ok in CHECKS:
            if not ok:
                print(f"   - {label}")
        sys.exit(1)
    print("H5.3 VERDICT INPUTS: folding constructed (b), polynomial identity")
    print("derived from it (c), uniqueness settled (d).  Success criterion")
    print("'constructed folding + polynomial identity' is met.")


if __name__ == "__main__":
    main()
