# lib_weld_mckay_twin.py -- adversarial twin the McKay unit: fresh exact machinery (no GAP, no table lookups)
# Method: Dixon modular character tables (simultaneous eigenvectors of class
# matrices over F_p, p = 1 mod exponent) lifted to EXACT cyclotomic integers
# in Z[zeta_168], then certified by exact row/column orthogonality mod Phi_168.
from math import gcd, isqrt
import itertools

N_CYC = 168  # global cyclotomic order; all exponents used divide 168

# ---------------- integer polynomial helpers (coeff lists, low->high) -----
def poly_div_exact(num, den):
    num = list(num)
    dl = len(den) - 1
    lead = den[-1]
    q = [0] * max(len(num) - dl, 0)
    for i in range(len(num) - 1, dl - 1, -1):
        c = num[i]
        if c == 0:
            continue
        assert c % lead == 0
        f = c // lead
        q[i - dl] = f
        for j, dc in enumerate(den):
            num[i - dl + j] -= f * dc
    assert all(c == 0 for c in num), "inexact poly division"
    return q

_cyc_cache = {}
def cyclotomic(n):
    """Phi_n as integer coeff list, computed from scratch by exact division."""
    if n in _cyc_cache:
        return _cyc_cache[n]
    num = [-1] + [0] * (n - 1) + [1]  # x^n - 1
    for d in range(1, n):
        if n % d == 0:
            num = poly_div_exact(num, cyclotomic(d))
    _cyc_cache[n] = num
    return num

PHI = cyclotomic(N_CYC)          # degree 48, monic
PHI_DEG = len(PHI) - 1

# ---------------- sparse cyclotomic integers in Z[zeta_168] ---------------
# value = dict {exponent mod 168 : integer coeff}
def sp_reduce(d):
    dense = [0] * N_CYC
    for k, v in d.items():
        dense[k % N_CYC] += v
    for i in range(N_CYC - 1, PHI_DEG - 1, -1):
        f = dense[i]
        if f:
            for j, c in enumerate(PHI):
                dense[i - PHI_DEG + j] -= f * c
    return dense[:PHI_DEG]

def sp_mul(a, b):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = (k1 + k2) % N_CYC
            out[k] = out.get(k, 0) + v1 * v2
    return out

def sp_conj(a):
    return {(-k) % N_CYC: v for k, v in a.items()}

def sp_galois(a, t):
    assert gcd(t, N_CYC) == 1
    return {(t * k) % N_CYC: v for k, v in a.items()}

def sp_addto(S, t, mult=1):
    for k, v in t.items():
        S[k] = S.get(k, 0) + mult * v

def sp_int(a):
    r = sp_reduce(a)
    if all(c == 0 for c in r[1:]):
        return r[0]
    return None

def sp_eq(a, b):
    d = dict(a)
    for k, v in b.items():
        d[k] = d.get(k, 0) - v
    return all(c == 0 for c in sp_reduce(d))

def sp_is_rational(a):
    return sp_int(a) is not None

# ---------------- generic finite group machinery ---------------------------
def bfs_closure(gens, mul, I, bound=None):
    seen = {I}
    frontier = [I]
    while frontier:
        nf = []
        for x in frontier:
            for g in gens:
                y = mul(x, g)
                if y not in seen:
                    seen.add(y)
                    if bound is not None and len(seen) > bound:
                        return None
                    nf.append(y)
        frontier = nf
    return seen

def elt_order(x, mul, I):
    o = 1
    y = x
    while y != I:
        y = mul(y, x)
        o += 1
    return o

def conj_classes(els, mul, inv, gens):
    cls_of = {}
    classes = []
    for e in sorted(els):
        if e in cls_of:
            continue
        idx = len(classes)
        orb = {e}
        fr = [e]
        while fr:
            nf = []
            for x in fr:
                for g in gens:
                    y = mul(mul(g, x), inv(g))
                    if y not in orb:
                        orb.add(y)
                        nf.append(y)
            fr = nf
        classes.append(sorted(orb))
        for x in orb:
            cls_of[x] = idx
    return classes, cls_of

def find_generating_pair(els, mul, I):
    els_l = sorted(els)
    n = len(els_l)
    for a in els_l:
        for b in els_l:
            if bfs_closure([a, b], mul, I, bound=n) is not None and \
               len(bfs_closure([a, b], mul, I)) == n:
                return a, b
    raise RuntimeError("no generating pair")

def find_isomorphism(elsA, mulA, IA, elsB, mulB, IB):
    """Explicit isomorphism A -> B or None. Fresh word-BFS method."""
    if len(elsA) != len(elsB):
        return None
    a, b = find_generating_pair(elsA, mulA, IA)
    oa, ob = elt_order(a, mulA, IA), elt_order(b, mulA, IA)
    candA = [h for h in sorted(elsB) if elt_order(h, mulB, IB) == oa]
    candB = [h for h in sorted(elsB) if elt_order(h, mulB, IB) == ob]
    for ha in candA:
        for hb in candB:
            phi = {IA: IB}
            ok = True
            frontier = [IA]
            while frontier and ok:
                nf = []
                for x in frontier:
                    for gA, gB in ((a, ha), (b, hb)):
                        y = mulA(x, gA)
                        yB = mulB(phi[x], gB)
                        if y in phi:
                            if phi[y] != yB:
                                ok = False
                                break
                        else:
                            phi[y] = yB
                            nf.append(y)
                    if not ok:
                        break
                frontier = nf
            if ok and len(phi) == len(elsA) and len(set(phi.values())) == len(elsB):
                return phi  # every Cayley edge checked => genuine isomorphism
    return None

# ---------------- linear algebra mod p -------------------------------------
def rref(M, p):
    M = [row[:] for row in M]
    rows, cols = len(M), len(M[0])
    piv = []
    r = 0
    for c in range(cols):
        pr = next((i for i in range(r, rows) if M[i][c] % p), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(cols)]
        piv.append(c)
        r += 1
        if r == rows:
            break
    return M[:r], piv

def kernel_modp(M, p):
    R, piv = rref(M, p)
    n = len(M[0])
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = (-R[i][f]) % p
        basis.append(v)
    return basis

def express(basis, target, p):
    r, d = len(target), len(basis)
    aug = [[basis[m][i] for m in range(d)] + [target[i]] for i in range(r)]
    R, piv = rref(aug, p)
    if d in piv:
        return None
    x = [0] * d
    for i, c in enumerate(piv):
        x[c] = R[i][d]
    return x

# ---------------- Dixon character table ------------------------------------
def is_prime(n):
    if n < 2:
        return False
    for q in range(2, isqrt(n) + 1):
        if n % q == 0:
            return False
    return True

def find_dixon_prime(e, n):
    p = e + 1
    while True:
        if is_prime(p) and p > 2 * isqrt(n) + 2 and n % p != 0:
            return p
        p += e

def primitive_root(p):
    fac = []
    m = p - 1
    q = 2
    while q * q <= m:
        if m % q == 0:
            fac.append(q)
            while m % q == 0:
                m //= q
        q += 1
    if m > 1:
        fac.append(m)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fac):
            return g
    raise RuntimeError

class CharTable:
    """Exact character table. rows[i][j] = sparse cyclotomic value of
    irrep i on class j.  Certified by exact orthogonality (see verify)."""
    pass

def dixon_table(els, mul, inv, I, gens):
    from math import lcm
    classes, cls_of = conj_classes(els, mul, inv, gens)
    r = len(classes)
    reps = [c[0] for c in classes]
    sizes = [len(c) for c in classes]
    n = len(els)
    orders = [elt_order(g, mul, I) for g in reps]
    e = lcm(*orders)
    assert N_CYC % e == 0, f"exponent {e} does not divide {N_CYC}"
    p = find_dixon_prime(e, n)
    id_cls = cls_of[I]
    inv_cls = [cls_of[inv(g)] for g in reps]
    # class constants a[i][j][k]: #{(x,y) in C_i x C_j : xy = rep_k}
    a = [[[0] * r for _ in range(r)] for _ in range(r)]
    for k in range(r):
        gk = reps[k]
        for x in els:
            a[cls_of[x]][cls_of[mul(inv(x), gk)]][k] += 1
    mats = [[[a[i][j][k] % p for k in range(r)] for j in range(r)] for i in range(r)]
    # simultaneous 1-dim eigenspaces
    spaces = [[[1 if i == j else 0 for i in range(r)] for j in range(r)]]
    for A in mats:
        new = []
        for B in spaces:
            d = len(B)
            if d == 1:
                new.append(B)
                continue
            Rcols = []
            for bm in B:
                Ab = [sum(A[i][j] * bm[j] for j in range(r)) % p for i in range(r)]
                x = express(B, Ab, p)
                assert x is not None
                Rcols.append(x)
            Rmat = [[Rcols[m][l] for m in range(d)] for l in range(d)]
            found = 0
            for lam in range(p):
                M = [[(Rmat[i][j] - (lam if i == j else 0)) % p for j in range(d)]
                     for i in range(d)]
                kb = kernel_modp(M, p)
                if kb:
                    eigenspace = [[sum(kv[m] * B[m][i] for m in range(d)) % p
                                   for i in range(r)] for kv in kb]
                    new.append(eigenspace)
                    found += len(kb)
                    if found == d:
                        break
            assert found == d, "class matrix not split over F_p"
        spaces = new
        if all(len(B) == 1 for B in spaces):
            break
    assert len(spaces) == r and all(len(B) == 1 for B in spaces)
    vecs = [B[0] for B in spaces]
    # omega eigen-tuples, degrees, chi mod p
    rows_modp = []
    degrees = []
    for v in vecs:
        j0 = next(j for j in range(r) if v[j] % p)
        vinv = pow(v[j0], p - 2, p)
        om = []
        for A in mats:
            Av = sum(A[j0][j] * v[j] for j in range(r)) % p
            om.append((Av * vinv) % p)
        s = sum(om[j] * om[inv_cls[j]] * pow(sizes[j], p - 2, p) for j in range(r)) % p
        d2 = (n * pow(s, p - 2, p)) % p
        cand = [d for d in range(1, isqrt(n) + 1) if (d * d) % p == d2]
        assert len(cand) == 1, f"degree ambiguous {cand}"
        deg = cand[0]
        chi = [(deg * om[j] * pow(sizes[j], p - 2, p)) % p for j in range(r)]
        degrees.append(deg)
        rows_modp.append(chi)
    # lift to exact cyclotomics
    g0 = primitive_root(p)
    z_e = pow(g0, (p - 1) // e, p)
    pow_cls = []
    for j in range(r):
        m = orders[j]
        pc = []
        y = I
        for l in range(m):
            pc.append(cls_of[y])
            y = mul(y, reps[j])
        pow_cls.append(pc)
    rows = []
    for chi, deg in zip(rows_modp, degrees):
        row = []
        for j in range(r):
            m = orders[j]
            zm = pow(z_e, e // m, p)
            zminv = pow(zm, p - 2, p)
            minv = pow(m, p - 2, p)
            val = {}
            csum = 0
            for k in range(m):
                ck = (minv * sum(chi[pow_cls[j][l]] * pow(zminv, l * k, p)
                                 for l in range(m))) % p
                assert ck <= deg, "lift coefficient out of range"
                csum += ck
                if ck:
                    kk = ((N_CYC // m) * k) % N_CYC
                    val[kk] = val.get(kk, 0) + ck
            assert csum == deg, "lift digits do not sum to degree"
            row.append(val)
        rows.append(row)
    order_key = sorted(range(r), key=lambda i: (degrees[i],
                       tuple(sorted(rows[i][j].items()) for j in range(r))))
    rows = [rows[i] for i in order_key]
    degrees = [degrees[i] for i in order_key]
    T = CharTable()
    T.rows, T.degrees, T.classes, T.cls_of = rows, degrees, classes, cls_of
    T.reps, T.sizes, T.orders, T.n = reps, sizes, orders, n
    T.id_cls, T.inv_cls, T.p, T.e = id_cls, inv_cls, p, e
    T.mul = mul
    return T

def char_inner(x, y, T):
    """<x,y>_G exactly; returns integer or None if non-integral."""
    S = {}
    for j in range(len(T.sizes)):
        sp_addto(S, sp_mul(x[j], sp_conj(y[j])), T.sizes[j])
    v = sp_int(S)
    if v is None or v % T.n:
        return None
    return v // T.n

def verify_table(T):
    """Exact certification: degrees, row & column orthogonality,
    conjugate closure, chi(g^-1) = conj chi(g)."""
    r = len(T.rows)
    ok = sum(d * d for d in T.degrees) == T.n
    for i in range(r):
        ok = ok and sp_int(T.rows[i][T.id_cls]) == T.degrees[i]
        for j in range(i, r):
            ip = char_inner(T.rows[i], T.rows[j], T)
            ok = ok and ip == (1 if i == j else 0)
    for ja in range(len(T.sizes)):
        for jb in range(ja, len(T.sizes)):
            S = {}
            for i in range(r):
                sp_addto(S, sp_mul(T.rows[i][ja], sp_conj(T.rows[i][jb])))
            v = sp_int(S)
            expect = T.n // T.sizes[ja] if ja == jb else 0
            ok = ok and v == expect
    for i in range(r):
        conj_row = [sp_conj(v) for v in T.rows[i]]
        ok = ok and any(all(sp_eq(conj_row[j], T.rows[k][j])
                            for j in range(len(T.sizes))) for k in range(r))
        ok = ok and all(sp_eq(T.rows[i][T.inv_cls[j]], sp_conj(T.rows[i][j]))
                        for j in range(len(T.sizes)))
    return ok

def fs_indicator(T, i):
    """Frobenius-Schur nu(chi) = (1/|G|) sum_g chi(g^2), exactly."""
    S = {}
    for j in range(len(T.sizes)):
        g2 = T.cls_of[T.mul(T.reps[j], T.reps[j])]
        sp_addto(S, T.rows[i][g2], T.sizes[j])
    tot = sp_int(S)
    if tot is None or tot % T.n:
        return None
    return tot // T.n

def row_kernel_trivial(T, i):
    d = T.degrees[i]
    ker = [j for j in range(len(T.sizes)) if sp_int(T.rows[i][j]) == d]
    return ker == [T.id_cls]

# ---------------- graphs ----------------------------------------------------
def mckay_matrix(T, w_index):
    r = len(T.rows)
    A = [[0] * r for _ in range(r)]
    for i in range(r):
        prod = [sp_mul(T.rows[i][j], T.rows[w_index][j]) for j in range(len(T.sizes))]
        for k in range(r):
            m = char_inner(prod, T.rows[k], T)
            assert m is not None and m >= 0, "McKay multiplicity not a nonneg integer"
            A[i][k] = m
    return A

def graph_isos(A1, A2):
    n = len(A1)
    if n != len(A2):
        return []
    deg1 = [sum(A1[i]) for i in range(n)]
    deg2 = [sum(A2[i]) for i in range(n)]
    if sorted(deg1) != sorted(deg2):
        return []
    res = []
    for perm in itertools.permutations(range(n)):
        if all(deg2[perm[i]] == deg1[i] for i in range(n)) and \
           all(A2[perm[i]][perm[j]] == A1[i][j] for i in range(n) for j in range(n)):
            res.append(perm)
    return res

def e6_affine_adj():
    # hub 0; arms (1,2),(3,4),(5,6): 1,3,5 adjacent to hub, 2,4,6 pendant ends
    A = [[0] * 7 for _ in range(7)]
    for x, y in ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)):
        A[x][y] = A[y][x] = 1
    return A

def t8_adj():
    # affine E6 + pendant node 7 at hub
    A = [row[:] + [0] for row in e6_affine_adj()]
    A.append([0] * 8)
    A[0][7] = A[7][0] = 1
    return A
