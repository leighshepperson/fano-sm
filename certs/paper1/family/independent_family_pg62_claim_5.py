"""
the PG(6,2) suite adversarial twin — claim (5): P = 2^7 : GL(7,2) (split, i.e. AGL(7,2)) is
PERFECT, by a constructive normal-closure-based certificate.

Elements are 8x8 F_2 matrices [[A, v], [0, 1]] (affine representation);
all arithmetic exact mod 2 on bitmask rows.

Certificate structure (NOT a bare commutator pool):
  step 1. c := [E13, E32] = E12 is a single explicit commutator, so
          E12 in P'.  P' is normal in P, hence ncl_P(E12) <= P'.
  step 2. conjugating E12 by explicit permutation matrices (elements of P,
          not required to lie in P') yields EVERY transvection E_ij:
          all 42 E_ij in ncl_P(E12) <= P'.   (Also every E_ij is itself
          a commutator [E_ik, E_kj], verified for all 210 triples.)
  step 3. [E_ij, t_{e_j}] = t_{e_i}: every basis translation is an explicit
          commutator of elements of P; all 42 identities verified.  So
          V = 2^7 <= P' (basis translations generate V).
  step 4. generation: <E_ij> = GL(7,2) constructively — Gauss–Jordan over
          F_2 factors ANY invertible matrix into E_ij's using row ops only
          (row swap = product of 3 transvections, no signs over F_2, and
          forward elimination always finds a pivot on invertible input:
          totality argument in NOTES.md).  Verified exactly on the Singer
          matrix, the Frobenius matrix, and 300 seeded random elements of
          GL(7,2); every factorization re-multiplied and compared exactly.
          An affine element (A, v) = t_v . (A, 0), so
          <E_ij, t_{e_i}> = P.
  conclusion: P' contains a generating set of P, hence P' = P.
"""

import os
import sys
import random

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))


N = 8  # affine dimension (7 + 1)


def m_mul(A, B):
    Bt = [0] * N
    for i in range(N):
        for j in range(N):
            if (B[i] >> j) & 1:
                Bt[j] |= (1 << i)
    return tuple(
        sum(((bin(A[i] & Bt[j]).count("1") & 1) << j) for j in range(N))
        for i in range(N))


IDN = tuple(1 << i for i in range(N))


def m_inv(A):
    """exact inverse over F_2 by Gauss-Jordan on [A | I]."""
    M = [(A[i] | (1 << (N + i))) for i in range(N)]  # 2N-column rows
    r = 0
    for c in range(N):
        piv = None
        for i in range(r, N):
            if (M[i] >> c) & 1:
                piv = i
                break
        assert piv is not None, "singular"
        M[r], M[piv] = M[piv], M[r]
        for i in range(N):
            if i != r and ((M[i] >> c) & 1):
                M[i] ^= M[r]
        r += 1
    inv = tuple(M[i] >> N for i in range(N))
    assert m_mul(A, inv) == IDN
    return inv


def comm(a, b):
    return m_mul(m_mul(a, b), m_mul(m_inv(a), m_inv(b)))


def E(i, j):
    """affine transvection: linear part I + e_ij (0-indexed, i != j < 7)."""
    rows = list(IDN)
    rows = [rows[k] for k in range(N)]
    rows = list(rows)
    rows[i] |= (1 << j)
    return tuple(rows)


def t(v):
    """translation by bitmask v (7 bits): column 7 gets v."""
    rows = list(IDN)
    for i in range(7):
        if (v >> i) & 1:
            rows[i] |= (1 << 7)
    return tuple(rows)


def lin(A7):
    """embed a 7x7 row-bitmask linear map into the affine group."""
    return tuple(list(A7) + [1 << 7])


def perm_mat(p):
    """affine permutation matrix: e_j -> e_{p[j]}."""
    rows = [0] * N
    for j in range(7):
        rows[p[j]] |= (1 << j)
    rows[7] = 1 << 7
    return tuple(rows)


print("=" * 72)
print("P5 twin: claim 5 — 2^7:GL(7,2) perfect, constructive certificate")
print("=" * 72)

# --- group sanity: V is normal, semidirect structure
random.seed(7)
sd_ok = True
for _ in range(50):
    A7 = None
    while A7 is None:
        cand = tuple(random.randrange(1, 128) for _ in range(7))
        try:
            g = lin(cand)
            m_inv(g)
            A7 = cand
        except AssertionError:
            A7 = None
    g = lin(A7)
    v = random.randrange(128)
    conj = m_mul(m_mul(g, t(v)), m_inv(g))
    # g t_v g^-1 = t_{A v}
    Av = 0
    for i in range(7):
        if bin(A7[i] & v).count("1") & 1:
            Av |= (1 << i)
    sd_ok = sd_ok and (conj == t(Av))
check("V_normal_g_tv_ginv_eq_t_Av_50_random", sd_ok)

# --- step 1: the seed commutator
c = comm(E(0, 2), E(2, 1))
check("step1_seed_[E13,E32]=E12", c == E(0, 1),
      "single explicit commutator equals the transvection E12")

# --- step 2: all 210 triple identities [E_ik, E_kj] = E_ij
ok210 = True
cnt = 0
for i in range(7):
    for j in range(7):
        for k in range(7):
            if len({i, j, k}) == 3:
                cnt += 1
                if comm(E(i, k), E(k, j)) != E(i, j):
                    ok210 = False
check("step2_all_210_commutator_identities_Eij", ok210 and cnt == 210,
      f"{cnt} triples verified exactly")

# --- step 2': normal closure route: conjugates of E12 by permutation
# matrices hit every E_ij
ncl_ok = True
for i in range(7):
    for j in range(7):
        if i == j:
            continue
        # permutation sending 0 -> i, 1 -> j, rest arbitrary bijection
        rest = [k for k in range(7) if k not in (i, j)]
        p = [i, j] + rest
        P = perm_mat(p)
        if m_mul(m_mul(P, E(0, 1)), m_inv(P)) != E(i, j):
            ncl_ok = False
check("step2'_ncl(E12)_contains_all_42_transvections", ncl_ok,
      "P' normal + explicit conjugators => all E_ij in P'")

# --- step 3: translations as commutators
ok_tr = True
cnt = 0
for i in range(7):
    for j in range(7):
        if i == j:
            continue
        cnt += 1
        if comm(E(i, j), t(1 << j)) != t(1 << i):
            ok_tr = False
check("step3_all_42_[Eij,t_ej]=t_ei", ok_tr and cnt == 42,
      "every basis translation is an explicit commutator; V <= P'")

# --- step 4: constructive generation, Gauss-Jordan factorization
def swap_word(i, j):
    """row swap (i j) over F_2 as 3 transvections: E_ij E_ji E_ij."""
    return [(i, j), (j, i), (i, j)]


def factor_into_transvections(A7):
    """returns list of (i,j) with  prod E(i,j) = lin(A7); row ops only.
    Left-multiplying by E(i,j) adds row j to row i."""
    M = list(A7)
    word = []  # letters applied on the LEFT, in order
    for c in range(7):
        piv = None
        for r in range(c, 7):
            if (M[r] >> c) & 1:
                piv = r
                break
        assert piv is not None, "singular input"
        if piv != c:
            # swap rows c, piv
            for (a, b) in swap_word(c, piv):
                M[a] ^= M[b]
                word.append((a, b))
        for r in range(7):
            if r != c and ((M[r] >> c) & 1):
                M[r] ^= M[c]
                word.append((r, c))
    assert tuple(M) == tuple(1 << i for i in range(7))
    # (w_k ... w_1) A = I  =>  A = w_1^{-1} ... w_k^{-1} = w_1 ... w_k
    # (each transvection is an involution over F_2), i.e. ORIGINAL order.
    return word


def verify_factorization(A7):
    w = factor_into_transvections(A7)
    prod = IDN
    for (i, j) in w:
        prod = m_mul(prod, E(i, j))
    return prod == lin(A7), len(w)


# Singer and Frobenius matrices from the SAME construction as claims 1-2
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_family_pg62_twin import F2n

F = F2n(7, 0b10011101)
S7 = tuple(
    sum((((F.mul(2, 1 << j) >> i) & 1) << j) for j in range(7))
    for i in range(7))
Fr7 = tuple(
    sum((((F.sq(1 << j) >> i) & 1) << j) for j in range(7))
    for i in range(7))

okS, lS = verify_factorization(S7)
okF, lF = verify_factorization(Fr7)
check("step4_Singer_matrix_factors_into_transvections", okS,
      f"word length {lS}, product verified exactly")
check("step4_Frobenius_matrix_factors_into_transvections", okF,
      f"word length {lF}")

random.seed(127)
ok_rand = True
nfact = 0
for _ in range(300):
    # random invertible 7x7 over F_2
    while True:
        cand = tuple(random.randrange(1, 128) for _ in range(7))
        try:
            m_inv(lin(cand))
            break
        except AssertionError:
            continue
    ok, _ = verify_factorization(cand)
    ok_rand = ok_rand and ok
    nfact += 1
check("step4_300_random_GL7_elements_factor_exactly", ok_rand and nfact == 300)

# affine reduction: (A, v) = t_v . (A, 0), tested on 50 randoms
ok_aff = True
random.seed(63)
for _ in range(50):
    while True:
        cand = tuple(random.randrange(1, 128) for _ in range(7))
        try:
            m_inv(lin(cand))
            break
        except AssertionError:
            continue
    v = random.randrange(128)
    g = tuple(list(cand[i] | (((v >> i) & 1) << 7) for i in range(7)) + [1 << 7])
    ok_aff = ok_aff and (g == m_mul(t(v), lin(cand)))
check("step4_affine_reduction_(A,v)=t_v.(A,0)", ok_aff)

# order bookkeeping (sanity, exact integers, two formulas)
order_gl = 1
for k in range(7):
    order_gl *= (2 ** 7 - 2 ** k)
order_gl_2 = 2 ** 21
for k in range(1, 8):
    order_gl_2 *= (2 ** k - 1)
check("order_|GL(7,2)|_two_formulas_agree", order_gl == order_gl_2,
      f"|GL(7,2)| = {order_gl}, |P| = {128 * order_gl}")

check("conclusion_P_prime_contains_generating_set",
      ok210 and ncl_ok and ok_tr and okS and okF and ok_rand,
      "P' >= {all E_ij} u {all t_ei}; <E_ij> = GL(7,2) (constructive "
      "elimination), <E_ij, t_ei> = P  =>  P' = P")

print("=" * 72)
fails = [nm for nm, ok in CHECKS if not ok]
print(f"checks: {sum(1 for _, ok in CHECKS if ok)}/{len(CHECKS)} passed")
if not fails:
    print("ALL_CHECKS_PASSED")
else:
    print("FAILED:", fails)
    sys.exit(1)
