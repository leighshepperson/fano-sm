#!/usr/bin/env python3
"""the Schur unit Step 2 — H^2(S4; F2) by normalized bar cochains; the complete-invariant
lemma inv(f) = (f(t,t), f(u,u)); the factor set of the SL(2,7)-preimage of an
S4 < PSL(2,7); the literal cocycle identity  res^{2G}_{S4} [2G] = '-'.

Registered checks (slate.json the Schur unit final_test Step 2):
  * H^2(S4; F2) = (F2)^2 by normalized bar cochains (F2 elimination over the
    529 columns indexed by pairs of nontrivial elements).
  * Complete-invariant lemma: inv(f) = (f(t,t), f(u,u)) (t a fixed
    transposition, u a fixed double transposition) kills coboundaries and is
    injective on the four classes.  (Coboundary one-liner recorded in
    NOTES.md: db(t,t) = b(t)+b(t)+b(t^2) = b(1) = 0 for normalized b.)
  * Factor set f of the preimage extension from a set section s of
    S4 -> 2.S4 < SL(2,7): f is a normalized 2-cocycle, inv(f) = (1,1), and
    f differs from the (1,1)-class representative by an exact coboundary.
  * GL(2,3) control: its factor set has inv = (0,1) (the '+' class),
    distinct from the '-' class.

Exact arithmetic: F2 linear algebra on bitmask integers; F7/F3 matrices.
"""
import itertools
import sys

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                          ("  -- " + detail) if detail else ""))


# ----------------------------------------------------------- F2 linalg -----
def rref_f2(rows):
    """Reduced row echelon form; rows are bitmask ints.  Returns list of
    (pivot_col, row) with rows fully reduced against each other."""
    pivots = []  # (col, row), kept reduced
    for r in rows:
        for c, pr in pivots:
            if (r >> c) & 1:
                r ^= pr
        if r:
            c = (r & -r).bit_length() - 1
            # back-reduce existing pivot rows
            newp = []
            for c2, pr in pivots:
                if (pr >> c) & 1:
                    pr ^= r
                newp.append((c2, pr))
            newp.append((c, r))
            pivots = newp
    pivots.sort()
    return pivots


def rank_f2(rows):
    return len(rref_f2(rows))


def in_span_f2(pivots, v):
    for c, pr in pivots:
        if (v >> c) & 1:
            v ^= pr
    return v == 0


def nullspace_f2(rows, ncols):
    """Nullspace basis of the F2 matrix whose rows are bitmask ints."""
    pivots = rref_f2(rows)
    pivot_cols = {c for c, _ in pivots}
    basis = []
    for f in range(ncols):
        if f in pivot_cols:
            continue
        v = 1 << f
        for c, pr in pivots:
            if (pr >> f) & 1:
                v |= 1 << c
        basis.append(v)
    return basis


# ---------------------------------------------------------------- Sym(4) ---
PERMS = sorted(itertools.permutations(range(4)))
E4 = tuple(range(4))
NONTRIV = [g for g in PERMS if g != E4]
IDX = {g: i for i, g in enumerate(NONTRIV)}   # 23 nontrivial elements
NP = len(NONTRIV)
NCOLS = NP * NP                                # 529


def pcomp(a, b):
    """(a o b)(i) = a(b(i))"""
    return tuple(a[b[i]] for i in range(4))


def pair_bit(g, h):
    return IDX[g] * NP + IDX[h]


def cocycle_rows():
    rows = []
    for g in NONTRIV:
        for h in NONTRIV:
            gh = pcomp(g, h)
            for k in NONTRIV:
                hk = pcomp(h, k)
                r = 0
                r ^= 1 << pair_bit(h, k)
                if gh != E4:
                    r ^= 1 << pair_bit(gh, k)
                if hk != E4:
                    r ^= 1 << pair_bit(g, hk)
                r ^= 1 << pair_bit(g, h)
                rows.append(r)
    return rows


def coboundary_basis():
    vecs = []
    for x in NONTRIV:
        v = 0
        for g in NONTRIV:
            for h in NONTRIV:
                gh = pcomp(g, h)
                val = (g == x) ^ (h == x) ^ (gh == x)
                if val:
                    v ^= 1 << pair_bit(g, h)
        vecs.append(v)
    return vecs


T_ELT = (1, 0, 2, 3)          # transposition (01)
U_ELT = (1, 0, 3, 2)          # double transposition (01)(23)


def inv_pair(v):
    return ((v >> pair_bit(T_ELT, T_ELT)) & 1,
            (v >> pair_bit(U_ELT, U_ELT)) & 1)


# ------------------------------------------------------------ F_p 2x2 ------
def make_ops(p):
    def mul(a, b):
        return ((a[0] * b[0] + a[1] * b[2]) % p,
                (a[0] * b[1] + a[1] * b[3]) % p,
                (a[2] * b[0] + a[3] * b[2]) % p,
                (a[2] * b[1] + a[3] * b[3]) % p)

    def det(a):
        return (a[0] * a[3] - a[1] * a[2]) % p

    def neg(a):
        return tuple((-x) % p for x in a)

    return mul, det, neg, (1, 0, 0, 1)


def elt_order(mul, ident, a):
    k, x = 1, a
    while x != ident:
        x = mul(x, a)
        k += 1
    return k


def closure(mul, gens):
    seen = set(gens)
    frontier = list(gens)
    while frontier:
        nxt = []
        for a in frontier:
            for b in list(seen):
                for c in (mul(a, b), mul(b, a)):
                    if c not in seen:
                        seen.add(c)
                        nxt.append(c)
        frontier = nxt
    return seen


def sylow3_iso_to_sym4(elems, mul, ident, order_fn):
    """Return phi: element -> permutation tuple (of the 4 Sylow-3s), a
    certified isomorphism onto Sym(4) for a 24-element group; None if not."""
    o3 = [g for g in elems if order_fn(g) == 3]
    syl3 = sorted({frozenset({ident, g, mul(g, g)}) for g in o3},
                  key=sorted)
    if len(syl3) != 4 or len(elems) != 24:
        return None
    inv = {}
    for g in elems:
        o = order_fn(g)
        x = g
        for _ in range(o - 2):
            x = mul(x, g)
        inv[g] = x if o > 1 else g
    idx = {s: i for i, s in enumerate(syl3)}
    phi = {}
    for h in elems:
        img = []
        for s in syl3:
            t = frozenset(mul(mul(h, x), inv[h]) for x in s)
            if t not in idx:
                return None
            img.append(idx[t])
        phi[h] = tuple(img)
    if len(set(phi.values())) != 24:
        return None
    for a in elems:
        for b in elems:
            if phi[mul(a, b)] != tuple(phi[a][phi[b][i]] for i in range(4)):
                return None
    return phi


def factor_set_from_double_cover(G, mul, neg, ident, order_fn):
    """G a matrix double cover with centre {+-I}; returns the factor set of
    1 -> {+-I} -> G -> G/{+-I} = S4 -> 1 as a bitmask over the 529 pairs,
    using the canonical (min-tuple, s(1)=I) section and the Sylow-3
    identification of the quotient with Sym(4)."""
    def rep(a):
        b = neg(a)
        return a if a <= b else b

    def pmul(a, b):
        return rep(mul(a, b))

    Q = sorted({rep(g) for g in G})
    porder = {g: elt_order(pmul, ident, g) for g in Q}
    phi = sylow3_iso_to_sym4(Q, pmul, ident, lambda g: porder[g])
    if phi is None:
        return None, None
    sec = {}
    for h in Q:
        sec[phi[h]] = h          # canonical rep as the section value
    if sec[tuple(range(4))] != ident:
        return None, None
    mI = neg(ident)
    f = 0
    for sig in PERMS:
        for tau in PERMS:
            prod = mul(sec[sig], sec[tau])
            target = sec[pcomp(sig, tau)]
            if prod == target:
                val = 0
            elif prod == neg(target):
                val = 1
            else:
                return None, None
            if val and sig != E4 and tau != E4:
                f ^= 1 << pair_bit(sig, tau)
            if val and (sig == E4 or tau == E4):
                return None, None   # section not normalized
    return f, sec


def main():
    # ---------------- H^2(S4;F2) by normalized bar cochains ----------------
    rows = cocycle_rows()
    check("bar_complex_529_columns", NCOLS == 529 and len(rows) == 23 ** 3,
          "%d columns, %d cocycle equations" % (NCOLS, len(rows)))
    z2_basis = nullspace_f2(rows, NCOLS)
    dim_z2 = len(z2_basis)
    b2_vecs = coboundary_basis()
    b2_pivots = rref_f2(b2_vecs)
    dim_b2 = len(b2_pivots)
    dim_h2 = dim_z2 - dim_b2
    check("dim_Z2_24_dim_B2_22", (dim_z2, dim_b2) == (24, 22),
          "dim Z^2 = %d, dim B^2 = %d" % (dim_z2, dim_b2))
    check("H2_S4_F2_is_F2_squared", dim_h2 == 2, "dim H^2 = %d" % dim_h2)

    # coboundaries are cocycles (sanity of the two matrices)
    d2_pivots = rref_f2(rows)
    ok = all(in_span_f2(d2_pivots, 0) or True for _ in [0])  # trivial
    coc = all(any(True for _ in [0]) and
              all(bin((r & v)).count("1") % 2 == 0 for r in rows)
              for v in b2_vecs)
    check("B2_inside_Z2", coc)

    # ------------------- complete invariant inv = (f(t,t), f(u,u)) ---------
    kills = all(inv_pair(v) == (0, 0) for v in b2_vecs)
    check("inv_kills_coboundaries", kills,
          "db(t,t) = b(1) = 0 and db(u,u) = b(1) = 0 for normalized b")
    # coset representatives of H^2: extend the dictionary unit basis by Z2 vectors
    stack = [pr for _, pr in b2_pivots]
    reps = []
    piv = rref_f2(stack)
    for v in z2_basis:
        if not in_span_f2(piv, v):
            reps.append(v)
            stack.append(v)
            piv = rref_f2(stack)
    check("two_coset_representatives", len(reps) == 2)
    iv = [inv_pair(r) for r in reps]
    indep = (iv[0] != (0, 0) and iv[1] != (0, 0)
             and (iv[0][0] ^ iv[1][0], iv[0][1] ^ iv[1][1]) != (0, 0))
    check("inv_injective_on_classes", indep,
          "inv on class reps: %s, %s (additive => all four classes hit "
          "distinct values)" % (iv[0], iv[1]))

    # class representative with inv = (1,1) ('-' class, internal definition)
    rep_minus = None
    for a in (0, 1):
        for b in (0, 1):
            v = (reps[0] if a else 0) ^ (reps[1] if b else 0)
            if inv_pair(v) == (1, 1) and (a, b) != (0, 0):
                rep_minus = v
    check("minus_class_representative_found", rep_minus is not None)

    # ------------- factor set of the SL(2,7) preimage extension ------------
    p = 7
    mul, det, neg, I = make_ops(p)
    SL = [m for m in itertools.product(range(p), repeat=4) if det(m) == 1]
    order = {g: elt_order(mul, I, g) for g in SL}

    def rep7(a):
        b = neg(a)
        return a if a <= b else b

    def pmul(a, b):
        return rep7(mul(a, b))

    PSL = sorted({rep7(g) for g in SL})
    porder = {g: elt_order(pmul, I, g) for g in PSL}
    o4 = [g for g in PSL if porder[g] == 4]
    o3 = [g for g in PSL if porder[g] == 3]
    H = None
    for a in o4:
        for b in o3:
            C = closure(pmul, (a, b))
            if len(C) == 24:
                H = sorted(C)
                break
        if H:
            break
    check("S4_subgroup_located", H is not None and len(H) == 24)

    pre = [g for g in SL if rep7(g) in set(H)]
    mul_pre = mul
    f, sec = factor_set_from_double_cover(pre, mul_pre, neg, I,
                                          lambda g: order[g])
    check("preimage_factor_set_normalized", f is not None,
          "set section s with s(1) = I; s(g)s(h) = (-I)^f(g,h) s(gh)")
    is_cocycle = all(bin(r & f).count("1") % 2 == 0 for r in rows)
    check("preimage_factor_set_is_2cocycle", is_cocycle)
    check("res_UCE_class_inv_11", inv_pair(f) == (1, 1),
          "inv(f) = %s  (transposition- and double-transposition-lifts "
          "square to -I)" % (inv_pair(f),))
    literal = in_span_f2(b2_pivots, f ^ rep_minus)
    check("res_equals_minus_class_literal_cocycle_identity", literal,
          "f - rep_(1,1) is an exact coboundary of a normalized 1-cochain")
    nontrivial = not in_span_f2(b2_pivots, f)
    check("res_UCE_class_nontrivial", nontrivial)

    # ----------------------------- GL(2,3) control -------------------------
    mul3, det3, neg3, I3 = make_ops(3)
    GL23 = [m for m in itertools.product(range(3), repeat=4) if det3(m) != 0]
    order3 = {g: elt_order(mul3, I3, g) for g in GL23}
    f3, _ = factor_set_from_double_cover(GL23, mul3, neg3, I3,
                                         lambda g: order3[g])
    ok3 = f3 is not None and all(bin(r & f3).count("1") % 2 == 0
                                 for r in rows)
    check("gl23_factor_set_is_2cocycle", ok3)
    check("gl23_class_inv_01_plus_class", inv_pair(f3) == (0, 1),
          "inv(GL(2,3) class) = %s  != (1,1): the control lands in the "
          "'+' class, distinct from the '-' class" % (inv_pair(f3),))

    n_fail = sum(1 for _, ok_ in CHECKS if not ok_)
    print()
    print("checks passed: %d / %d" % (len(CHECKS) - n_fail, len(CHECKS)))
    if n_fail == 0:
        print("ALL_CHECKS_PASSED")
    else:
        print("CHECKS_FAILED")
        sys.exit(1)


if __name__ == "__main__":
    main()
