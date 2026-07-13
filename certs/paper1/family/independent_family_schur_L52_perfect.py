#!/usr/bin/env python
"""
the Schur unit twin (blind) — Claim 5, input facts for n = 5: H_1(L5(2)) = 0.

L5(2) = SL(5,2) = GL(5,2).  Perfectness is verified as:

  (i)  EXACT commutator identities: for all distinct i,j,k,
       [E_ik, E_kj] = E_ij  where E_ij = I + e_ij  (60 identities, exact);
       hence every elementary transvection is a commutator.
  (ii) CONSTRUCTIVE generation: Gaussian elimination over F_2 using ONLY
       row-addition operations (row swaps realised as three additions, valid
       over F_2 where -1 = 1) reduces any invertible matrix to I; verified on
       1000 random invertible matrices by exact reconstruction, plus the
       deductive termination argument (see NOTES.md): if no pivot existed in
       column k at rows >= k, the matrix would be singular.
  =>  GL(5,2) = <transvections> <= [G,G], i.e. G is PERFECT, H_1 = 0.

  |GL(5,2)| = prod_{i=0..4} (2^5 - 2^i) = 9999360 (exact product).

H_2(L5(2)) = 1 (trivial Schur multiplier) is an UPPER-BOUND CITATION:
Steinberg (multipliers of universal Chevalley groups; exceptional list does
not contain A_4(2) = L5(2)); Karpilovsky, The Schur Multiplier, Table 8.2;
ATLAS of Finite Groups, L5(2): Mult = 1.  The UCT partner-exclusion lemma is
proved in NOTES.md.
"""
import sys, random

checks = []
def check(name, ok, extra=""):
    checks.append(ok)
    print(("[PASS] " if ok else "[FAIL] ") + name + (("  " + extra) if extra else ""))

n = 5
random.seed(20260711)

# matrices over F_2: tuple of n rows, each an n-bit int
def I():
    return tuple(1 << j for j in range(n))
def mmul(A, B):
    # C[i] = sum_j A[i][j] B[j]
    return tuple(
        (lambda r: r)(
            __import__("functools").reduce(
                lambda acc, j: acc ^ (B[j] if (A[i] >> j) & 1 else 0), range(n), 0))
        for i in range(n))
def E(i, j):  # I + e_ij
    M = list(I())
    M[i] ^= 1 << j
    return tuple(M)

def minv(A):
    # gaussian inversion over F_2
    M = [(A[i], 1 << i) for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if (M[r][0] >> col) & 1)
        M[col], M[piv] = M[piv], M[col]
        for r in range(n):
            if r != col and (M[r][0] >> col) & 1:
                M[r] = (M[r][0] ^ M[col][0], M[r][1] ^ M[col][1])
    return tuple(M[i][1] for i in range(n))

# (i) commutator identities
ok = True
for i in range(n):
    for j in range(n):
        for k in range(n):
            if len({i, j, k}) < 3: continue
            lhs = mmul(mmul(E(i, k), E(k, j)), mmul(minv(E(i, k)), minv(E(k, j))))
            if lhs != E(i, j): ok = False
check("C5.1 [E_ik, E_kj] == E_ij exactly for all 60 distinct triples (i,j,k)", ok)

# (ii) constructive generation by transvections
def random_invertible():
    while True:
        A = tuple(random.randrange(1, 1 << n) for _ in range(n))
        # rank check
        piv = {}
        full = True
        for r in A:
            x = r
            while x:
                hb = x.bit_length() - 1
                if hb in piv: x ^= piv[hb]
                else: piv[hb] = x; break
            else:
                full = False
        if full and len(piv) == n:
            return A

def reduce_to_identity(A):
    """Return list of (i,j) meaning left-multiply by E_ij (row_i += row_j),
    reducing A to I.  Swaps are emitted as three additions."""
    M = [A[i] for i in range(n)]
    ops = []
    def add(i, j):
        M[i] ^= M[j]; ops.append((i, j))
    for col in range(n):
        piv = next((r for r in range(col, n) if (M[r] >> col) & 1), None)
        assert piv is not None, "singular"
        if piv != col:
            # swap rows col,piv via three additions (over F_2)
            add(col, piv); add(piv, col); add(col, piv)
        for r in range(n):
            if r != col and (M[r] >> col) & 1:
                add(r, col)
    assert tuple(M) == I()
    return ops

ok = True
for _ in range(1000):
    A = random_invertible()
    ops = reduce_to_identity(A)
    # reconstruct: (prod E_ops in order) * A = I  =>  A = prod(E_ops)^{-1} ... verify directly
    P = I()
    for (i, j) in ops:
        P = mmul(E(i, j), P)
    if mmul(P, A) != I(): ok = False
    # and A equals product of transvections: A = P^{-1} = product of E_ij's
    # P = E_m ... E_1, so A = P^{-1} = E_1 E_2 ... E_m (each E self-inverse over F_2)
    Q = I()
    for (i, j) in ops:
        Q = mmul(Q, E(i, j))
    if Q != minv(P) or Q != A: ok = False
check("C5.2 1000 random invertible matrices reduced to I by row-addition "
      "transvections only; exact reconstruction as transvection products", ok)

order = 1
for i in range(n):
    order *= (2 ** n - 2 ** i)
check("C5.3 |GL(5,2)| = 9999360 (exact product formula)", order == 9999360,
      f"got {order}")

print()
print("Conclusion: GL(5,2) = <E_ij> and each E_ij = [E_ik, E_kj] is a commutator,")
print("so L5(2) is PERFECT: H_1(L5(2); Z) = 0.  (Termination argument for the")
print("elimination in NOTES.md: it is deductive, the 1000 samples are spot checks.)")
print("[CITE] H_2(L5(2)) = M(L5(2)) = 1: Steinberg (universal Chevalley groups,")
print("       exceptional-multiplier list excludes A_4(2)); Karpilovsky, The Schur")
print("       Multiplier (1987), Table 8.2; ATLAS of Finite Groups, L5(2): Mult = 1.")

print()
if all(checks):
    print("ALL_CHECKS_PASSED")
else:
    print("CHECKS_FAILED:", checks.count(False))
    sys.exit(1)
