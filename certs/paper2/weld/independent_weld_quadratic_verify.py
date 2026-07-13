#!/usr/bin/env python
# Blind adversarial twin, program item the weld-quadratic suite BASE LAYER: weld anti-isometry theorem.
# Fresh, independent construction. Exact integer/rational arithmetic only (sympy + python ints).
#
# Lattice T: rank 8, simply-laced diagram = affine E6 (star, three arms of length 2)
# plus one pendant node attached to the hub. Gram = 2I - adjacency.
# Node numbering: 0 = hub, 1 = pendant, 2/3/4 = inner arm nodes, 5/6/7 = outer arm nodes.
# Edges: (0,1) pendant; (0,i),(i,i+3) for i in 2,3,4 (arms).
#
# Coxeter element convention: w = S_{o1} * S_{o2} * ... * S_{o8} as matrix product;
# acting on column vectors, the LAST reflection in the ordering list is applied FIRST.
# Reflection in simple root e_i (e_i^2 = 2): s_i(x) = x - <x, e_i> e_i, matrix I - e_i e_i^T G.

import random
from sympy import (Matrix, eye, zeros, Rational, Poly, symbols, floor,
                   discriminant, expand, factor_list, GF)

t = symbols('t')
N = 8

PASSED = 0
FAILED = 0
FAILURES = []
INFO_LINES = []

def check(name, cond, detail=""):
    global PASSED, FAILED
    if cond:
        PASSED += 1
    else:
        FAILED += 1
        FAILURES.append(name + (f" ({detail})" if detail else ""))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  [{detail}]" if detail else ""))
    return cond

def info(msg):
    INFO_LINES.append(msg)
    print(f"[INFO] {msg}")

# ---------------- diagram & ambient lattice ----------------
EDGES = [(0, 1), (0, 2), (0, 3), (0, 4), (2, 5), (3, 6), (4, 7)]
A = zeros(N, N)
for i, j in EDGES:
    A[i, j] += 1
    A[j, i] += 1
G = 2*eye(N) - A

f_expr = t**4 - t**3 - 3*t**2 - t + 1
phi3_expr = t**2 + t + 1

def refl(i):
    e = zeros(N, 1)
    e[i, 0] = 1
    return eye(N) - e*(e.T*G)

REFL = [refl(i) for i in range(N)]

def coxeter(order):
    W = eye(N)
    for i in order:
        W = W*REFL[i]
    return W

# ---------------- exact linear algebra helpers ----------------
def integer_kernel(Msym):
    """Z-basis of the full (hence saturated) integer kernel {x in Z^n : Mx = 0}."""
    m, nc = Msym.rows, Msym.cols
    cols = [[int(Msym[r, c]) for r in range(m)] for c in range(nc)]
    V = [[1 if r == c else 0 for r in range(nc)] for c in range(nc)]  # V[c] = column c
    col = 0
    for r in range(m):
        if col >= nc:
            break
        while True:
            nz = [c for c in range(col, nc) if cols[c][r] != 0]
            if not nz:
                break
            c0 = min(nz, key=lambda c: abs(cols[c][r]))
            cols[col], cols[c0] = cols[c0], cols[col]
            V[col], V[c0] = V[c0], V[col]
            others = [c for c in range(col + 1, nc) if cols[c][r] != 0]
            if not others:
                col += 1
                break
            for c in others:
                q = cols[c][r] // cols[col][r]
                if q:
                    cols[c] = [a - q*b for a, b in zip(cols[c], cols[col])]
                    V[c] = [a - q*b for a, b in zip(V[c], V[col])]
    for c in range(col, nc):
        assert all(x == 0 for x in cols[c]), "integer_kernel internal error"
    return [Matrix(V[c]) for c in range(col, nc)]

def restrict(Big, B):
    """X with Big*B = B*X (B full column rank). Returns (X, exact_and_integral)."""
    X = (B.T*B).inv() * (B.T*Big*B)
    ok = (B*X == Big*B) and all(x == floor(x) for x in X)
    return X, ok

# ---------------- finite quadratic form machinery ----------------
def normalize(vec):
    return tuple(x - floor(x) for x in vec)

def tadd(x, y):
    return tuple(a + b - floor(a + b) for a, b in zip(x, y))

def tneg(x):
    return tuple(-a - floor(-a) for a in x)

def group_closure(gens):
    k = len(gens[0])
    zero = tuple([Rational(0)]*k)
    elems = {zero}
    frontier = [zero]
    while frontier:
        new = []
        for e in frontier:
            for g in gens:
                s = tadd(e, g)
                if s not in elems:
                    elems.add(s)
                    new.append(s)
        frontier = new
    return elems

def disc_group(Gram):
    """A = Gram^{-1} Z^k / Z^k as a set of tuples of Rationals in [0,1)."""
    k = Gram.rows
    Ginv = Gram.inv()
    gens = [normalize(Ginv[:, j]) for j in range(k)]
    return group_closure(gens)

def elem_order(x):
    zero = tuple([Rational(0)]*len(x))
    o, y = 1, x
    while y != zero:
        y = tadd(y, x)
        o += 1
        assert o <= 200
    return o

def order_stats(elems):
    st = {}
    for e in elems:
        o = elem_order(e)
        st[o] = st.get(o, 0) + 1
    return st

def act(M, x):
    return normalize(M*Matrix(list(x)))

def mod2(x):
    return x - 2*floor(x/2)

def mod1(x):
    return x - floor(x)

def qval(Gram, x):
    v = Matrix(list(x))
    return mod2((v.T*Gram*v)[0, 0])

def bval(Gram, x, y):
    v = Matrix(list(x))
    u = Matrix(list(y))
    return mod1((v.T*Gram*u)[0, 0])

def pi_image(elems, Wsub):
    """(w-1) image of a subgroup given as a set of tuples."""
    return {tadd(act(Wsub, x), tneg(x)) for x in elems}

def signature(Gram):
    """(n_+, n_-) with multiplicity: Sturm counts distinct roots, so factor first."""
    cp = Poly(Gram.charpoly(t).as_expr(), t)
    pos = neg = 0
    for fac, mult in cp.factor_list()[1]:
        pf = Poly(fac, t)
        pos += mult*pf.count_roots(Rational(1, 10**9), 10**9)
        neg += mult*pf.count_roots(-10**9, Rational(-1, 10**9))
    return (pos, neg)

# ---------------- pipeline ----------------
def analyze(order, L, s3_checks=False):
    facts = {}
    W = coxeter(order)
    check(f"{L}: w isometry", W.T*G*W == G)
    cpw = expand(W.charpoly(t).as_expr())
    target = expand(f_expr*phi3_expr**2)
    check(f"{L}: charpoly(w) = f*Phi3^2", expand(cpw - target) == 0, f"charpoly={cpw}")
    facts['charpoly'] = cpw

    fW = W**4 - W**3 - 3*W**2 - W + eye(N)
    pW = W**2 + W + eye(N)
    Kf = integer_kernel(fW)
    Kc = integer_kernel(pW)
    check(f"{L}: rank K_f = 4", len(Kf) == 4)
    check(f"{L}: rank K_c = 4", len(Kc) == 4)
    Bf = Matrix.hstack(*Kf)
    Bc = Matrix.hstack(*Kc)
    check(f"{L}: K_f perp K_c", Bf.T*G*Bc == zeros(4, 4))
    Bfull = Bf.row_join(Bc)
    idx = abs(Bfull.det())
    check(f"{L}: [T : K_f (+) K_c] = 9", idx == 9, f"index={idx}")

    Gf = Bf.T*G*Bf
    Gc = Bc.T*G*Bc
    detf, detc = Gf.det(), Gc.det()
    check(f"{L}: det G_f = -27", detf == -27, f"{detf}")
    check(f"{L}: det G_c = +81", detc == 81, f"{detc}")
    check(f"{L}: G_f, G_c even",
          all(Gf[i, i] % 2 == 0 for i in range(4)) and all(Gc[i, i] % 2 == 0 for i in range(4)))
    sigf = signature(Gf)
    sigc = signature(Gc)
    check(f"{L}: sig K_f = (3,1), sig K_c = (4,0)", sigf == (3, 1) and sigc == (4, 0),
          f"sigf={sigf} sigc={sigc}")

    Wf, okf = restrict(W, Bf)
    Wc, okc = restrict(W, Bc)
    check(f"{L}: w preserves K_f, K_c (integral restriction)", okf and okc)
    check(f"{L}: w|K_c satisfies Phi3 (K_c is Z[zeta3]-module)", Wc**2 + Wc + eye(4) == zeros(4, 4))
    check(f"{L}: w|K_f satisfies f (K_f is Z[lambda]-module)",
          Wf**4 - Wf**3 - 3*Wf**2 - Wf + eye(4) == zeros(4, 4))

    # ---- discriminant groups ----
    Af = disc_group(Gf)
    Ac = disc_group(Gc)
    check(f"{L}: |A_f| = 27", len(Af) == 27)
    check(f"{L}: |A_c| = 81", len(Ac) == 81)
    stf = order_stats(Af)
    stc = order_stats(Ac)
    check(f"{L}: A_f group = (Z/3)^3", stf == {1: 1, 3: 26}, f"{stf}")
    check(f"{L}: A_c group = Z/3+Z/3+Z/9", stc == {1: 1, 3: 26, 9: 54}, f"{stc}")
    facts['stf'], facts['stc'] = stf, stc

    # ---- p3 = (w-1) filtrations ----
    F0, F1 = Af, pi_image(Af, Wf)
    F2, F3 = pi_image(F1, Wf), pi_image(pi_image(F1, Wf), Wf)
    filt_f = (len(F0), len(F1), len(F2), len(F3))
    check(f"{L}: |p3^k A_f| = (27,9,3,1)", filt_f == (27, 9, 3, 1), f"{filt_f}")
    C0, C1 = Ac, pi_image(Ac, Wc)
    C2, C3 = pi_image(C1, Wc), pi_image(pi_image(C1, Wc), Wc)
    filt_c = (len(C0), len(C1), len(C2), len(C3))
    check(f"{L}: |p3^k A_c| = (81,9,3,1)", filt_c == (81, 9, 3, 1), f"{filt_c}")
    facts['filt_f'], facts['filt_c'] = filt_f, filt_c
    # (w-1)^2 != 0 on A_f and on A_c come free: |F2| = |C2| = 3 > 1.

    # ---- A_f cyclic over Z[w] ----
    cyc_gen = None
    n_gens = 0
    for g in sorted(Af):
        gens = [g]
        for _ in range(3):
            gens.append(act(Wf, gens[-1]))
        if len(group_closure(gens)) == 27:
            n_gens += 1
            if cyc_gen is None:
                cyc_gen = g
    check(f"{L}: A_f cyclic over Z[w] (single generator exists)", cyc_gen is not None,
          f"{n_gens}/27 elements generate")
    # A_c needs 2 generators: |A_c/p3 A_c| = 81/9 = 9 => minimal generator number 2 (Nakayama).
    check(f"{L}: A_c NOT cyclic, needs exactly 2 generators", filt_c[0]//filt_c[1] == 9)

    # ---- glue group Gamma ----
    ok_dual = True
    glue_gens = []
    for i in range(N):
        e = zeros(N, 1)
        e[i, 0] = 1
        c = Bfull.LUsolve(e)
        cf = Matrix(c[:4])
        cc = Matrix(c[4:])
        ok_dual = ok_dual and all(x == floor(x) for x in Gf*cf) and all(x == floor(x) for x in Gc*cc)
        glue_gens.append(normalize(cf) + normalize(cc))
    check(f"{L}: projections of T land in K_f*, K_c*", ok_dual)
    Gamma = group_closure(glue_gens)
    check(f"{L}: |Gamma| = 9", len(Gamma) == 9)
    stg = order_stats(Gamma)
    check(f"{L}: Gamma = (Z/3)^2", stg == {1: 1, 3: 8}, f"{stg}")

    Hf = {x[:4] for x in Gamma}
    Hc = {x[4:] for x in Gamma}
    check(f"{L}: Gamma -> A_f bijective onto H_f (|H_f|=9)", len(Hf) == 9)
    check(f"{L}: Gamma -> A_c bijective onto H_c (|H_c|=9)", len(Hc) == 9)
    phi = {x[:4]: x[4:] for x in Gamma}

    # ---- claim 3: position identities ----
    check(f"{L}: H_f = p3*A_f exactly", Hf == F1)
    check(f"{L}: H_c = p3*A_c exactly", Hc == C1)

    # ---- claim 4: graph of a w-equivariant anti-isometry ----
    hom = all(phi[tadd(x1, x2)] == tadd(phi[x1], phi[x2]) for x1 in Hf for x2 in Hf)
    check(f"{L}: phi additive (Gamma is a graph)", hom)
    equi = all(phi[act(Wf, x)] == act(Wc, phi[x]) for x in Hf)
    check(f"{L}: phi w-equivariant (Gamma w-stable)", equi)
    anti_q = all(mod2(qval(Gf, x) + qval(Gc, phi[x])) == 0 for x in Hf)
    iso_q = all(mod2(qval(Gf, x) - qval(Gc, phi[x])) == 0 for x in Hf)
    check(f"{L}: ANTI-isometry q_f(x) + q_c(phi x) = 0 in Q/2Z", anti_q)
    anti_b = all(mod1(bval(Gf, x, y) + bval(Gc, phi[x], phi[y])) == 0 for x in Hf for y in Hf)
    check(f"{L}: bilinear anti-isometry b_f + b_c = 0 in Q/Z", anti_b)
    qmult_f = sorted(qval(Gf, x) for x in Hf)
    qmult_c = sorted(qval(Gc, y) for y in Hc)
    info(f"{L}: q_f multiset on H_f = {qmult_f}")
    info(f"{L}: q_c multiset on H_c = {qmult_c}")
    info(f"{L}: convention fork: anti-isometry (q_f=-q_c) holds: {anti_q}; "
         f"isometry (q_f=+q_c) holds: {iso_q}")
    facts['anti_q'], facts['iso_q'] = anti_q, iso_q
    facts['qmult_f'] = tuple(qmult_f)

    # ---- claim 6: fixed lines and self-linking beta ----
    Fixf = {x for x in Hf if act(Wf, x) == x}
    Fixc = {y for y in Hc if act(Wc, y) == y}
    check(f"{L}: w-fixed subgroup of H_f is a line (order 3)", len(Fixf) == 3)
    check(f"{L}: w-fixed subgroup of H_c is a line (order 3)", len(Fixc) == 3)
    check(f"{L}: Fix line of H_f = p3^2 A_f (canonical)", Fixf == F2)
    check(f"{L}: Fix line of H_c = p3^2 A_c (canonical)", Fixc == C2)
    beta_f_q = sorted(qval(Gf, x) for x in Fixf if x != tuple([Rational(0)]*4))
    beta_c_q = sorted(qval(Gc, y) for y in Fixc if y != tuple([Rational(0)]*4))
    beta_f_b = sorted(bval(Gf, x, x) for x in Fixf)
    beta_c_b = sorted(bval(Gc, y, y) for y in Fixc)
    check(f"{L}: beta_f = 0 (q_f = 0 on fixed line, Q/2Z)", all(v == 0 for v in beta_f_q),
          f"q values {beta_f_q}")
    check(f"{L}: beta_c = 0 (q_c = 0 on fixed line, Q/2Z)", all(v == 0 for v in beta_c_q),
          f"q values {beta_c_q}")
    check(f"{L}: b(g,g) = 0 in (1/3)Z/Z on both fixed lines",
          all(v == 0 for v in beta_f_b) and all(v == 0 for v in beta_c_b))
    # full fixed subgroups of A_f, A_c (context: expected orders 3 and 9)
    FixAf = {x for x in Af if act(Wf, x) == x}
    FixAc = {y for y in Ac if act(Wc, y) == y}
    info(f"{L}: |Fix(w, A_f)| = {len(FixAf)} (expect 3, = the line); "
         f"|Fix(w, A_c)| = {len(FixAc)} (expect 9, line sits inside H_c)")

    # ---- claim 5 extras: -I, S3, w stability (main ordering only) ----
    if s3_checks:
        negI_ok = all(tneg(x[:4]) + tneg(x[4:]) in Gamma for x in Gamma)
        check(f"{L}: Gamma stable under -I", negI_ok)
        w_ok = all(tuple(act(Wf, x[:4])) + tuple(act(Wc, x[4:])) in Gamma for x in Gamma)
        check(f"{L}: Gamma stable under w", w_ok)
        perms = [
            ("arm swap (23)(56)", {0: 0, 1: 1, 2: 3, 3: 2, 4: 4, 5: 6, 6: 5, 7: 7}),
            ("arm 3-cycle (234)(567)", {0: 0, 1: 1, 2: 3, 3: 4, 4: 2, 5: 6, 6: 7, 7: 5}),
        ]
        for pname, pm in perms:
            P = zeros(N, N)
            for i in range(N):
                P[pm[i], i] = 1
            check(f"{L}: {pname} is diagram isometry", P.T*G*P == G)
            check(f"{L}: {pname} commutes with w", P*W == W*P)
            Pf, okpf = restrict(P, Bf)
            Pc, okpc = restrict(P, Bc)
            check(f"{L}: {pname} preserves K_f and K_c", okpf and okpc)
            stab = {tuple(act(Pf, x[:4])) + tuple(act(Pc, x[4:])) for x in Gamma} == Gamma
            check(f"{L}: Gamma stable under {pname}", stab)
    return facts

# ================= main =================
print("=" * 78)
print("W2-c BASE LAYER blind twin: weld anti-isometry on affine-E6 + pendant lattice")
print("=" * 78)

check("T: det(Gram) = -27", G.det() == -27, f"det={G.det()}")
sigT = signature(G)
check("T: signature (7,1)", sigT == (7, 1), f"sig={sigT}")
fl = factor_list(f_expr)[1]
check("f irreducible /Q", len(fl) == 1 and fl[0][1] == 1)
check("f(1) = -3 (so N(lambda-1) = 3: (lambda-1) is a prime above 3)",
      f_expr.subs(t, 1) == -3)
fmod3 = Poly(f_expr, t, modulus=3)
check("f = (t-1)^4 mod 3 (3 totally ramified, unique prime p3)",
      fmod3 == Poly((t - 1)**4, t, modulus=3), f"f mod 3 = {fmod3.as_expr()}")
d = discriminant(f_expr, t)
dd, v3 = abs(int(d)), 0
while dd % 3 == 0:
    dd //= 3
    v3 += 1
check("v_3(disc f) = 3 = e-1 (tame => Z[lambda] is maximal at 3)", v3 == 3, f"disc f = {d}")

# ring-side orders: |O_L/p3^3| and |Z[zeta3]/p3^k|
Cf = zeros(4, 4)
for i in range(3):
    Cf[i + 1, i] = 1
Cf[0, 3], Cf[1, 3], Cf[2, 3], Cf[3, 3] = -1, 1, 3, 1
check("companion(f) correct", expand(Cf.charpoly(t).as_expr() - f_expr) == 0)
check("|O_L/p3| = 3, |O_L/p3^3| = 27",
      abs((Cf - eye(4)).det()) == 3 and abs(((Cf - eye(4))**3).det()) == 27)
Cz = Matrix([[0, -1], [1, -1]])
check("companion(Phi3) correct", expand(Cz.charpoly(t).as_expr() - phi3_expr) == 0)
check("|Z[zeta3]/p3| = 3, |Z[zeta3]/p3^3| = 27",
      abs((Cz - eye(2)).det()) == 3 and abs(((Cz - eye(2))**3).det()) == 27)

print("-" * 78)
print("MAIN ordering: S3-invariant bipartite [hub, outer arms | pendant, inner arms]")
print("-" * 78)
main_order = [0, 5, 6, 7, 1, 2, 3, 4]
facts_main = analyze(main_order, "main", s3_checks=True)

print("-" * 78)
print("ALTERNATIVE orderings (claim 5: ordering-independence at subgroup level)")
print("-" * 78)
all_facts = {'main': facts_main}
alt_orders = {'altS3': [2, 3, 4, 0, 5, 6, 7, 1]}   # another S3-invariant block order
rng = random.Random(20260711)
for k in range(1, 4):
    o = list(range(8))
    rng.shuffle(o)
    alt_orders[f'rand{k}'] = o
for lab, o in alt_orders.items():
    print(f"--- ordering {lab} = {o} ---")
    all_facts[lab] = analyze(o, lab, s3_checks=False)

same = all(all_facts[lab] == facts_main for lab in all_facts)
check("subgroup-level facts identical across all 5 orderings", same)

print("=" * 78)
print(f"TOTAL: {PASSED} passed, {FAILED} failed")
if FAILURES:
    print("FAILED CHECKS:")
    for x in FAILURES:
        print("  -", x)
if FAILED == 0:
    print("ALL_CHECKS_PASSED")
