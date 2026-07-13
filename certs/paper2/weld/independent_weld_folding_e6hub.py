#!/usr/bin/env python
"""
ADVERSARIAL TWIN for claim 5.3 (E6^(1)+hub-pendant folding).

Written fresh against the registered statement ONLY. Does NOT import
lib_weld_gcm nor read cert_weld_folding_hub.py. Exact integer/rational arithmetic
throughout; numpy int64 used only for bulk enumeration with a proved
overflow bound, and every distinct product is re-verified in exact
python-int arithmetic.

Statement under test (claim 5.3):
  (1) T = rank-8 simply-laced diagram, described two ways:
      (a) E6^(1) (affine E6, 7 nodes) + one extra node pendant at the HUB;
      (b) D4^(1) (5-node star) + pendant tips on three of the four outer
          nodes.
      The two descriptions are isomorphic graphs; ranks reconcile.
  (2) Cartan(T) has Lorentzian signature (7,1); Aut(T) contains S3; the
      S3 orbit-folding a_IJ = sum_{j in J} a_ij equals EXACTLY the Salem
      path P (middle (-1,-3) bond, unit outer bonds) up to relabelling.
  (3) Coxeter charpoly of T (all orderings) = f(t) * Phi_3(t)^2 with
      f = Salem quartic (= Coxeter charpoly of P); the S3-invariant
      sublattice's Gram on orbit-sum vectors = sym(P) = diag(3,3,1,1)*P
      (up to the same relabelling).
  (4) Negative control: T is NOT E6^{++} (extra node at AFFINE node);
      E6^{++}'s automorphisms/folding/charpoly all differ.
"""

import itertools
import sys
from fractions import Fraction

import numpy as np

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(("PASS" if ok else "FAIL") + f"  {name}" + (f"  [{detail}]" if detail else ""))
    return ok


# ----------------------------------------------------------------------
# graph / GCM helpers (fresh)
# ----------------------------------------------------------------------

def gcm_from_edges(n, edges):
    """Simply-laced GCM: 2 on diagonal, -1 for each edge (symmetric)."""
    A = [[2 if i == j else 0 for j in range(n)] for i in range(n)]
    for u, v in edges:
        A[u][v] = -1
        A[v][u] = -1
    return A


def adjacency_set(edges):
    return frozenset(frozenset(e) for e in edges)


def graph_isomorphisms(n, edges1, edges2):
    """All isomorphisms (brute force, n<=8)."""
    E1, E2 = adjacency_set(edges1), adjacency_set(edges2)
    isos = []
    for p in itertools.permutations(range(n)):
        if frozenset(frozenset((p[u], p[v])) for u, v in edges1) == E2:
            isos.append(p)
    return isos


def automorphisms(n, edges):
    return graph_isomorphisms(n, edges, edges)


# ----------------------------------------------------------------------
# exact linear algebra (fresh)
# ----------------------------------------------------------------------

def bareiss_det(M):
    """Exact determinant of an integer matrix (Bareiss)."""
    A = [row[:] for row in M]
    n = len(A)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    A[k], A[r] = A[r], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def matrix_rank_exact(M):
    """Rank of integer matrix by fraction-free elimination."""
    A = [[Fraction(x) for x in row] for row in M]
    n, m = len(A), len(A[0])
    rank = 0
    row = 0
    for col in range(m):
        piv = None
        for r in range(row, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        for r in range(n):
            if r != row and A[r][col] != 0:
                f = A[r][col] / A[row][col]
                for c in range(m):
                    A[r][c] -= f * A[row][c]
        rank += 1
        row += 1
        if row == n:
            break
    return rank


def signature_symmetric(M):
    """Exact signature (n_pos, n_neg, n_zero) of a symmetric integer matrix
    via rational congruence diagonalization (Sylvester's law)."""
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    pos = neg = zero = 0
    for k in range(n):
        # pivot selection: nonzero diagonal below k, else off-diagonal trick
        if A[k][k] == 0:
            swapped = False
            for r in range(k + 1, n):
                if A[r][r] != 0:
                    A[k], A[r] = A[r], A[k]
                    for row_ in A:
                        row_[k], row_[r] = row_[r], row_[k]
                    swapped = True
                    break
            if not swapped:
                found = None
                for r in range(k, n):
                    for c in range(r + 1, n):
                        if A[r][c] != 0:
                            found = (r, c)
                            break
                    if found:
                        break
                if found is None:
                    zero += n - k
                    break
                r, c = found
                # congruence: row_r += row_c, col_r += col_c makes A[r][r]!=0
                for j in range(n):
                    A[r][j] += A[c][j]
                for i in range(n):
                    A[i][r] += A[i][c]
                if r != k:
                    A[k], A[r] = A[r], A[k]
                    for row_ in A:
                        row_[k], row_[r] = row_[r], row_[k]
        d = A[k][k]
        if d == 0:
            zero += 1
            continue
        if d > 0:
            pos += 1
        else:
            neg += 1
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] / d
                for j in range(n):
                    A[i][j] -= f * A[k][j]
                for j in range(n):
                    A[j][i] -= f * A[j][k]  # keep symmetric (A already sym)
    return pos, neg, zero


def charpoly_int(M):
    """Exact charpoly det(tI - M) of an integer matrix via
    Faddeev-LeVerrier (stays integral for integer M). Returns coeff list
    [c_n, ..., c_0] with c_n = 1 (descending powers)."""
    n = len(M)
    A = [[int(x) for x in row] for row in M]
    coeffs = [1]
    Mk = [[1 if i == j else 0 for j in range(n)] for i in range(n)]  # M_1 = I
    AM = None
    for k in range(1, n + 1):
        # AM = A * Mk
        AM = [[sum(A[i][l] * Mk[l][j] for l in range(n)) for j in range(n)]
              for i in range(n)]
        tr = sum(AM[i][i] for i in range(n))
        assert tr % k == 0, "Faddeev-LeVerrier divisibility failed"
        ck = -tr // k
        coeffs.append(ck)
        Mk = [[AM[i][j] + (ck if i == j else 0) for j in range(n)]
              for i in range(n)]
    # sanity: A*M_n + c_n I = 0
    Z = [[AM[i][j] + (coeffs[-1] if i == j else 0) for j in range(n)]
         for i in range(n)]
    assert all(all(x == 0 for x in row) for row in Z), "FL closure failed"
    return coeffs


def poly_mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def poly_divmod(p, d):
    """Divide descending-coeff integer polys; d monic-leading assumed nonzero."""
    p = list(p)
    q = []
    while len(p) >= len(d):
        assert p[0] % d[0] == 0
        f = p[0] // d[0]
        q.append(f)
        for i in range(len(d)):
            p[i] -= f * d[i]
        assert p[0] == 0
        p.pop(0)
    return q, p


def poly_str(c):
    """Pretty descending-power polynomial string."""
    n = len(c) - 1
    terms = []
    for i, a in enumerate(c):
        if a == 0:
            continue
        e = n - i
        t = ("" if abs(a) == 1 and e > 0 else str(abs(a)))
        if e > 1:
            t += f"t^{e}"
        elif e == 1:
            t += "t"
        elif t == "":
            t = "1"
        terms.append(("- " if a < 0 else "+ ") + t)
    s = " ".join(terms)
    return s[2:] if s.startswith("+ ") else "-" + s[2:]


# ----------------------------------------------------------------------
# Coxeter elements: enumerate ALL n! orderings
# ----------------------------------------------------------------------

def reflection_matrices(A):
    """Simple-reflection matrices for a GCM A (action on root-coordinate
    column vectors): s_i(e_j) = e_j - A[i][j] e_i, so S_i = I except row i,
    where (S_i)_{ij} = delta_ij - A[i][j]."""
    n = len(A)
    mats = []
    for i in range(n):
        S = [[1 if r == c else 0 for c in range(n)] for r in range(n)]
        for j in range(n):
            S[i][j] -= A[i][j]
        mats.append(S)
    return mats


def all_coxeter_charpolys(A, label):
    """Products of the n simple reflections over ALL n! orderings.
    Bulk pass in numpy int64 (entry bound: |S_i| <= 3, so any product of
    <= 8 such 8x8 matrices is bounded by 3*(8*3)^7 ~ 1.4e10 << 2^63,
    hence no int64 overflow). Distinct matrices are then re-verified in
    exact python ints and their exact charpolys computed."""
    n = len(A)
    refl_np = [np.array(S, dtype=np.int64) for S in reflection_matrices(A)]
    refl_int = reflection_matrices(A)
    distinct = {}
    for perm in itertools.permutations(range(n)):
        Mnp = refl_np[perm[0]]
        for k in perm[1:]:
            Mnp = Mnp @ refl_np[k]
        key = Mnp.tobytes()
        if key not in distinct:
            distinct[key] = perm
    assert all(abs(int(x)) < 2 * 10**10
               for key in distinct for x in np.frombuffer(key, dtype=np.int64))
    charpolys = set()
    for key, perm in distinct.items():
        # exact recompute in python ints
        M = refl_int[perm[0]]
        for k in perm[1:]:
            M = [[sum(M[i][l] * refl_int[k][l][j] for l in range(n))
                  for j in range(n)] for i in range(n)]
        assert np.array_equal(np.array(M, dtype=np.int64),
                              np.frombuffer(key, dtype=np.int64).reshape(n, n))
        charpolys.add(tuple(charpoly_int(M)))
    print(f"    {label}: {np.math.factorial(n) if hasattr(np, 'math') else 'n!'}"
          f" orderings -> {len(distinct)} distinct Coxeter matrices"
          f" -> {len(charpolys)} distinct charpoly(s)")
    return charpolys


# ======================================================================
# (1) Construction T two ways + isomorphism + rank reconciliation
# ======================================================================

print("=" * 72)
print("(1) T built two ways")
print("=" * 72)

# (a) E6^(1) + pendant at hub.
# Bourbaki E6: nodes 1..6, chain 1-3-4-5-6, node 2 attached to node 4 (hub).
# Affine node 0 attaches to node 2. Indices here: use 0..6 = [0,1,2,3,4,5,6].
# Then pendant node 7 attached to the HUB = node 4.
edges_a = [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4), (0, 2), (7, 4)]
n = 8

# (b) D4^(1): center c with four outer nodes; pendant tips on three outers.
# nodes: c=0, outer o1..o4 = 1,2,3,4, tips t1,t2,t3 = 5,6,7 on o1,o2,o3.
edges_b = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (2, 6), (3, 7)]

isos = graph_isomorphisms(n, edges_a, edges_b)
check("(1a)<->(1b) graphs isomorphic", len(isos) > 0,
      f"{len(isos)} isomorphisms, e.g. {isos[0] if isos else None}")

# degree profile of T: one degree-4 hub, arms (2,2,2,1)
deg = [sum(1 for e in edges_a if i in e) for i in range(n)]
check("T degree sequence = {4:1, 2:3, 1:4}",
      sorted(deg) == [1, 1, 1, 1, 2, 2, 2, 4], f"deg={deg}")
hub = deg.index(4)
check("hub of description (a) is Bourbaki node 4", hub == 4)

# rank reconciliation
A_E6aff = gcm_from_edges(7, [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4), (0, 2)])
A_D4aff = gcm_from_edges(5, [(0, 1), (0, 2), (0, 3), (0, 4)])
A_T = gcm_from_edges(8, edges_a)
r1, r2, rT = (matrix_rank_exact(A_E6aff), matrix_rank_exact(A_D4aff),
              matrix_rank_exact(A_T))
detT = bareiss_det(A_T)
check("rank reconciliation: E6^(1) Cartan rank 6 (7 nodes, corank 1)", r1 == 6)
check("rank reconciliation: D4^(1) Cartan rank 4 (5 nodes, corank 1)", r2 == 4)
check("T Cartan nonsingular rank 8", rT == 8 and detT != 0, f"det={detT}")
print(f"    ranks: 7-node affine E6 -> rank 6; +1 pendant node -> 8 nodes,"
      f" full rank 8, det = {detT}")
print(f"    ranks: 5-node affine D4 -> rank 4; +3 tips -> 8 nodes, rank 8")

# ======================================================================
# (2) signature, Aut >= S3, folding = Salem path P
# ======================================================================

print()
print("=" * 72)
print("(2) Lorentzian signature, S3 symmetry, orbit-folding")
print("=" * 72)

sig = signature_symmetric(A_T)
check("Cartan(T) signature = (7,1) Lorentzian", sig == (7, 1, 0), f"sig={sig}")
check("det sign consistent with (7,1)", detT < 0, f"det={detT}")

auts = automorphisms(n, edges_a)
check("|Aut(T)| = 6", len(auts) == 6, f"|Aut|={len(auts)}")
nonabelian = any(
    tuple(p[q[i]] for i in range(n)) != tuple(q[p[i]] for i in range(n))
    for p in auts for q in auts)
check("Aut(T) nonabelian of order 6 => Aut(T) = S3 (contains S3)",
      len(auts) == 6 and nonabelian)
check("every automorphism preserves Cartan(T)",
      all(all(A_T[p[i]][p[j]] == A_T[i][j] for i in range(n) for j in range(n))
          for p in auts))

# orbits of Aut on nodes
orbit_of = {}
for i in range(n):
    orb = frozenset(p[i] for p in auts)
    orbit_of[i] = orb
orbits = sorted(set(orbit_of.values()), key=lambda o: (len(o), min(o)))
check("S3 orbits: two singletons + two 3-orbits",
      sorted(len(o) for o in orbits) == [1, 1, 3, 3],
      f"orbits={[sorted(o) for o in orbits]}")

# identify orbits: pendant x, hub h, inner arm nodes a (adjacent to hub),
# arm tips b
sing = [o for o in orbits if len(o) == 1]
trip = [o for o in orbits if len(o) == 3]
x_orb = next(o for o in sing if deg[min(o)] == 1)
h_orb = next(o for o in sing if deg[min(o)] == 4)
a_orb = next(o for o in trip
             if all(A_T[i][hub] == -1 for i in o))       # adjacent to hub
b_orb = next(o for o in trip if o != a_orb)              # tips
orb_order = [x_orb, h_orb, a_orb, b_orb]                 # path order x-h-a-b
print(f"    orbit path order: x={sorted(x_orb)}, h={sorted(h_orb)},"
      f" a={sorted(a_orb)}, b={sorted(b_orb)}")

# folding well-definedness: a_IJ independent of representative i in I
well = True
fold = []
for I in orb_order:
    row = []
    for J in orb_order:
        vals = {sum(A_T[i][j] for j in J) for i in I}
        if len(vals) != 1:
            well = False
        row.append(vals.pop())
    fold.append(row)
check("folding a_IJ well-defined (independent of representative)", well)
print("    folded 4x4 GCM (order x,h,a,b):")
for row in fold:
    print("      " + str(row))

# the Salem path P: unit outer bonds, middle (-1,-3) bond
P = [[2, -1, 0, 0],
     [-1, 2, -1, 0],
     [0, -3, 2, -1],
     [0, 0, -1, 2]]

# exact match up to relabelling: search all 24 orbit labelings
match_perms = []
for s in itertools.permutations(range(4)):
    if all(fold[s[i]][s[j]] == P[i][j] for i in range(4) for j in range(4)):
        match_perms.append(s)
check("S3-fold of T == Salem path P exactly (up to relabelling)",
      len(match_perms) > 0, f"relabelling(s): {match_perms}")

# ======================================================================
# (3) Coxeter charpolys + invariant-sublattice Gram
# ======================================================================

print()
print("=" * 72)
print("(3) Coxeter charpoly identity and invariant Gram")
print("=" * 72)

# f := Coxeter charpoly of the Salem path P, all 4! orderings
cp_P = all_coxeter_charpolys(P, "P (Salem path)")
check("P: Coxeter charpoly ordering-independent", len(cp_P) == 1)
f = list(next(iter(cp_P)))
print(f"    f(t) = {poly_str(f)}")
check("f = t^4 - t^3 - 3t^2 - t + 1 (Salem quartic)",
      f == [1, -1, -3, -1, 1])

# T: all 8! orderings
cp_T = all_coxeter_charpolys(A_T, "T")
check("T: Coxeter charpoly ordering-independent (all 40320 orderings)",
      len(cp_T) == 1)
chi_T = list(next(iter(cp_T)))
print(f"    chi_T(t) = {poly_str(chi_T)}")

Phi3 = [1, 1, 1]
target = poly_mul(poly_mul(f, Phi3), Phi3)
check("chi_T = f(t) * Phi_3(t)^2 EXACTLY", chi_T == target,
      f"f*Phi3^2 = {poly_str(target)}")
q, rem = poly_divmod(chi_T, f)
check("cofactor chi_T / f = Phi_3^2 = t^4+2t^3+3t^2+2t+1",
      rem == [] or all(c == 0 for c in rem) and q == poly_mul(Phi3, Phi3),
      f"quotient={q}, rem={rem}")

# invariant sublattice: orbit-sum vectors, Gram under symmetric Cartan(T)
vs = []
for I in orb_order:
    v = [1 if i in I else 0 for i in range(n)]
    vs.append(v)
gram = [[sum(vs[a][i] * A_T[i][j] * vs[b][j]
             for i in range(n) for j in range(n))
         for b in range(4)] for a in range(4)]
print("    Gram of orbit-sum vectors (order x,h,a,b):")
for row in gram:
    print("      " + str(row))

D_orb = [len(I) for I in orb_order]  # (1,1,3,3) in x,h,a,b order
DP = [[D_orb[i] * fold[i][j] for j in range(4)] for i in range(4)]
check("Gram = diag(orbit sizes) * fold  (symmetrizer = orbit sizes)",
      gram == DP, f"D={D_orb}")
check("Gram symmetric (fold is symmetrizable with D = orbit sizes)",
      all(gram[i][j] == gram[j][i] for i in range(4) for j in range(4)))

# status board normal form: in reversed path order (b,a,h,x) the fold is P-with-
# middle-(-1,-3)-read-the-other-way and Gram = diag(3,3,1,1) * fold_rev
rev = [3, 2, 1, 0]
fold_rev = [[fold[rev[i]][rev[j]] for j in range(4)] for i in range(4)]
gram_rev = [[gram[rev[i]][rev[j]] for j in range(4)] for i in range(4)]
D3311 = [3, 3, 1, 1]
check("relabelled (b,a,h,x): Gram = diag(3,3,1,1) * P-relabelled = sym(P)",
      gram_rev == [[D3311[i] * fold_rev[i][j] for j in range(4)]
                   for i in range(4)],
      f"fold_rev={fold_rev}")
det_gram = bareiss_det(gram)
print(f"    det(Gram) = {det_gram}")
check("invariant Gram signature (3,1)",
      signature_symmetric(gram) == (3, 1, 0))

# ======================================================================
# (4) negative control: E6^{++} (pendant at AFFINE node, not hub)
# ======================================================================

print()
print("=" * 72)
print("(4) negative control: E6^{++}")
print("=" * 72)

# E6^{++}: E6^(1) as above (affine node 0 at tip of the 4-2-0 arm), extra
# node 7 attached to the AFFINE node 0 -> arms (3,2,2) from hub 4.
edges_pp = [(1, 3), (3, 4), (4, 5), (5, 6), (2, 4), (0, 2), (7, 0)]
A_pp = gcm_from_edges(8, edges_pp)
deg_pp = [sum(1 for e in edges_pp if i in e) for i in range(8)]
check("E6^{++} degree sequence differs from T (max degree 3, not 4)",
      max(deg_pp) == 3 and sorted(deg_pp) != sorted(deg),
      f"deg={sorted(deg_pp)} vs T {sorted(deg)}")
check("T and E6^{++} are NOT isomorphic graphs",
      len(graph_isomorphisms(8, edges_a, edges_pp)) == 0)

auts_pp = automorphisms(8, edges_pp)
check("|Aut(E6^{++})| = 2 (no S3 => no S3-folding to P exists)",
      len(auts_pp) == 2, f"|Aut|={len(auts_pp)}")

# the only nontrivial folding: C2 swap of the two length-2 arms -> 6 orbits
p2 = next(p for p in auts_pp if p != tuple(range(8)))
orbs_pp = sorted({frozenset({i, p2[i]}) for i in range(8)},
                 key=lambda o: min(o))
check("C2-fold of E6^{++} has 6 orbits (rank 6 != 4 => fold != P)",
      len(orbs_pp) == 6, f"orbits={[sorted(o) for o in orbs_pp]}")

sig_pp = signature_symmetric(A_pp)
print(f"    Cartan(E6^{{++}}) signature = {sig_pp}, det = {bareiss_det(A_pp)}")

cp_pp = all_coxeter_charpolys(A_pp, "E6^{++}")
check("E6^{++}: Coxeter charpoly ordering-independent", len(cp_pp) == 1)
chi_pp = list(next(iter(cp_pp)))
print(f"    chi_E6++(t) = {poly_str(chi_pp)}")
check("chi_E6++ != chi_T", chi_pp != chi_T)

# is f a factor of chi_E6++? exact trial division over Q
def divides(d, p):
    pf = [Fraction(c) for c in p]
    df = [Fraction(c) for c in d]
    while len(pf) >= len(df):
        fq = pf[0] / df[0]
        for i in range(len(df)):
            pf[i] -= fq * df[i]
        pf.pop(0)
    return all(c == 0 for c in pf)

check("f does NOT divide chi_E6++ (Salem quartic absent)",
      not divides(f, chi_pp))
phi3_divides = divides(Phi3, chi_pp)
print(f"    Phi_3 | chi_E6++ ? {phi3_divides}")

# report exact factorization of both charpolys over Z (sympy, report only)
import sympy
t = sympy.symbols("t")
chiT_expr = sum(int(c) * t ** (len(chi_T) - 1 - i) for i, c in enumerate(chi_T))
chipp_expr = sum(int(c) * t ** (len(chi_pp) - 1 - i) for i, c in enumerate(chi_pp))
f_expr = sum(int(c) * t ** (len(f) - 1 - i) for i, c in enumerate(f))
print(f"    factor(chi_T)    = {sympy.factor(chiT_expr)}")
print(f"    factor(chi_E6++) = {sympy.factor(chipp_expr)}")
print(f"    f irreducible over Q: {sympy.Poly(f_expr, t).is_irreducible}")
check("f irreducible over Q (genuine Salem quartic candidate)",
      sympy.Poly(f_expr, t).is_irreducible)

# Salem property of f (supporting, numeric only for root location; the
# algebraic content — reciprocity — is exact):
check("f reciprocal (palindromic)", f == f[::-1])
roots = np.roots(f)
mods = sorted(abs(r) for r in roots)
onunit = sum(1 for r in roots if abs(abs(r) - 1) < 1e-9)
check("f root profile: one root >1, one in (0,1), two on |z|=1 (numeric)",
      mods[3] > 1 + 1e-9 and mods[0] < 1 - 1e-9 and onunit == 2,
      f"|roots|={[round(m, 6) for m in mods]}")

# ======================================================================
print()
print("=" * 72)
npass = sum(1 for _, ok in CHECKS if ok)
print(f"TOTAL: {npass}/{len(CHECKS)} checks passed")
if npass == len(CHECKS):
    print("VERDICT: H5.3 CONFIRMED by adversarial twin")
else:
    print("VERDICT: NOT confirmed — see FAIL lines")
    sys.exit(1)
