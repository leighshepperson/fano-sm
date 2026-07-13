#!/usr/bin/env python3
"""the Schur unit Step 1 — F7 arithmetic: SL(2,7), unique involution, both S4 classes of
PSL(2,7), the 2.S4^- preimage profile, SL(2,3) even half, GL(2,3) control.

Registered checks (slate.json the Schur unit final_test Step 1):
  * SL(2,7) as 336 explicit matrices; unique-involution scan (+ 2-line hand
    proof recorded in NOTES.md).
  * Both S4 conjugacy classes of PSL(2,7) enumerated; constructive S4
    certification via the conjugation action on the four Sylow-3 subgroups.
  * Preimages: order 48, unique involution, transposition-lifts order 4,
    double-transposition-lifts order 4, 4-cycle-lifts order 8.
  * Even half pinned as SL2(F3) by the discriminating criterion
    (Sylow-2 = Q8 normal + |Z| = 2).
  * GL(2,3) control: invariant signature (2,4) (transposition-lifts order 2,
    double-transposition-lifts order 4), multiple involutions.

Everything is exact arithmetic over F7 / F3 (integers mod p).  Re-runnable.
"""
import itertools
import sys

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                          ("  -- " + detail) if detail else ""))


# ---------------------------------------------------------------- F_p 2x2 ---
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

    ident = (1, 0, 0, 1)
    return mul, det, neg, ident


def elt_order(mul, ident, a):
    k, x = 1, a
    while x != ident:
        x = mul(x, a)
        k += 1
    return k


def closure(mul, gens):
    """Subgroup closure by BFS (elements hashable, mul a group law)."""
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


def perm_cycle_type(perm):
    n = len(perm)
    seen, ct = set(), []
    for i in range(n):
        if i in seen:
            continue
        c, j = 0, i
        while j not in seen:
            seen.add(j)
            j = perm[j]
            c += 1
        ct.append(c)
    return tuple(sorted(ct, reverse=True))


def sylow3_certify_S4(elems, mul, ident, order_fn):
    """Constructive S4 certification of a 24-element group via the
    conjugation action on its Sylow-3 subgroups.  Returns (ok, phi) where
    phi maps each element to a permutation (tuple) of the 4 Sylow-3s."""
    if len(elems) != 24:
        return False, None
    o3 = [g for g in elems if order_fn(g) == 3]
    syl3 = set()
    for g in o3:
        syl3.add(frozenset({ident, g, mul(g, g)}))
    syl3 = sorted(syl3, key=sorted)
    if len(syl3) != 4:
        return False, None
    # inverses by order (finite group): g^-1 = g^(o-1)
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
                return False, None
            img.append(idx[t])
        phi[h] = tuple(img)
    # homomorphism into Sym(4); certify bijectivity (trivial kernel)
    images = set(phi.values())
    if len(images) != 24:
        return False, None
    # homomorphism property spot-proof: full check
    for a in elems:
        for b in elems:
            pa, pb = phi[a], phi[b]
            if phi[mul(a, b)] != tuple(pa[pb[i]] for i in range(4)):
                return False, None
    return True, phi


def main():
    # ------------------------------------------------------------ SL(2,7) --
    p = 7
    mul, det, neg, I = make_ops(p)
    SL = [m for m in itertools.product(range(p), repeat=4) if det(m) == 1]
    check("sl27_order_336", len(SL) == 336, "|SL(2,7)| = %d" % len(SL))

    order = {}
    for g in SL:
        order[g] = elt_order(mul, I, g)
    invols = [g for g in SL if order[g] == 2]
    mI = neg(I)
    check("sl27_unique_involution", invols == [mI],
          "involutions: %s" % (invols,))

    # ------------------------------------------------- PSL(2,7) machinery --
    def rep(a):
        b = neg(a)
        return a if a <= b else b

    def pmul(a, b):
        return rep(mul(a, b))

    PSL = sorted({rep(g) for g in SL})
    check("psl27_order_168", len(PSL) == 168)

    porder = {g: elt_order(pmul, I, g) for g in PSL}
    o4 = [g for g in PSL if porder[g] == 4]
    o3 = [g for g in PSL if porder[g] == 3]
    check("psl27_element_counts_4_3", (len(o4), len(o3)) == (42, 56),
          "order-4: %d, order-3: %d" % (len(o4), len(o3)))

    # -------------------------------- enumerate all order-24 subgroups -----
    # Every S4 <= PSL(2,7) is generated by an order-4 and an order-3 element
    # (any 4-cycle and any 3-cycle not normalising each other generate S4;
    # the loop below tries ALL such pairs, so every S4 subgroup is found).
    subs24 = set()
    for a in o4:
        for b in o3:
            H = closure(pmul, (a, b))
            if len(H) == 24:
                subs24.add(frozenset(H))
    subs24 = sorted(subs24, key=lambda s: sorted(s))
    check("fourteen_order24_subgroups", len(subs24) == 14,
          "found %d subgroups of order 24" % len(subs24))

    # conjugacy classes of these subgroups
    pinv = {}
    for g in PSL:
        o = porder[g]
        x = g
        for _ in range(o - 2):
            x = pmul(x, g)
        pinv[g] = x if o > 1 else g
    unassigned = set(subs24)
    classes = []
    while unassigned:
        s = next(iter(unassigned))
        orbit = {frozenset(pmul(pmul(g, x), pinv[g]) for x in s)
                 for g in PSL}
        classes.append(orbit)
        unassigned -= orbit
    check("two_S4_conjugacy_classes_of_7",
          sorted(len(c) for c in classes) == [7, 7],
          "class sizes %s" % sorted(len(c) for c in classes))

    # ------------------------- certify S4 and the 2.S4^- preimage profile --
    def psl_order_fn(g):
        return porder[g]

    all_s4, all_profiles = True, True
    even_half_ok = True
    for H in subs24:
        ok, phi = sylow3_certify_S4(sorted(H), pmul, I, psl_order_fn)
        if not ok:
            all_s4 = False
            continue
        ctype = {g: perm_cycle_type(phi[g]) for g in H}
        # preimage in SL(2,7)
        pre = [g for g in SL if rep(g) in H]
        if len(pre) != 48:
            all_profiles = False
        pre_set = set(pre)
        closed = all(mul(a, b) in pre_set for a in pre for b in pre)
        pre_invols = [g for g in pre if order[g] == 2]
        if not (closed and pre_invols == [mI]):
            all_profiles = False
        # lift orders per cycle type
        lift = {}
        for g in pre:
            ct = ctype[rep(g)]
            lift.setdefault(ct, set()).add(order[g])
        expected = {(1, 1, 1, 1): {1, 2},      # identity: I, -I
                    (2, 1, 1): {4},            # transposition lifts
                    (2, 2): {4},               # double-transposition lifts
                    (3, 1): {3, 6},            # 3-cycle lifts
                    (4,): {8}}                 # 4-cycle lifts
        if lift != expected:
            all_profiles = False
        # even half = preimage of A4 (even permutations under phi)
        even = [g for g in pre
                if perm_sign(phi[rep(g)]) == 1]
        if len(even) != 24:
            even_half_ok = False
            continue
        even_set = set(even)
        two_elts = [g for g in even if order[g] in (1, 2, 4, 8)]
        syl2_is_group = (len(two_elts) == 8 and
                         all(mul(a, b) in two_elts for a in two_elts
                             for b in two_elts))
        n_inv = sum(1 for g in two_elts if order[g] == 2)
        n_o4 = sum(1 for g in two_elts if order[g] == 4)
        q8 = syl2_is_group and n_inv == 1 and n_o4 == 6
        centre = [g for g in even
                  if all(mul(g, h) == mul(h, g) for h in even)]
        if not (q8 and sorted(centre) == sorted([I, mI])):
            even_half_ok = False
    check("all_14_certified_S4_via_sylow3_action", all_s4)
    check("preimage_profile_2S4_minus_all_14", all_profiles,
          "order 48, unique involution -I, lift orders "
          "(transposition,double,4-cycle,3-cycle,id) = ({4},{4},{8},{3,6},{1,2})")
    check("even_half_SL23_criterion_all_14", even_half_ok,
          "order 24, unique normal Sylow-2 = Q8 (1 involution, 6 of order 4), "
          "|Z| = 2 = {+-I}  => SL(2,3); mu_2 = Z = {+-I}")

    # ------------------------------------------------------ GL(2,3) control
    q = 3
    mul3, det3, neg3, I3 = make_ops(q)
    GL23 = [m for m in itertools.product(range(q), repeat=4) if det3(m) != 0]
    check("gl23_order_48", len(GL23) == 48)
    order3fn = {g: elt_order(mul3, I3, g) for g in GL23}
    invols3 = [g for g in GL23 if order3fn[g] == 2]
    mI3 = neg3(I3)
    check("gl23_multiple_involutions", len(invols3) == 13 and mI3 in invols3,
          "%d involutions (unique-involution property FAILS)" % len(invols3))
    centre3 = [g for g in GL23
               if all(mul3(g, h) == mul3(h, g) for h in GL23)]
    check("gl23_centre_pm_I", sorted(centre3) == sorted([I3, mI3]))

    def rep3(a):
        b = neg3(a)
        return a if a <= b else b

    def pmul3(a, b):
        return rep3(mul3(a, b))

    PGL23 = sorted({rep3(g) for g in GL23})
    porder3 = {g: elt_order(pmul3, I3, g) for g in PGL23}
    ok, phi3 = sylow3_certify_S4(PGL23, pmul3, I3, lambda g: porder3[g])
    check("gl23_quotient_is_S4", ok and len(PGL23) == 24)
    lift3 = {}
    for g in GL23:
        ct = perm_cycle_type(phi3[rep3(g)])
        lift3.setdefault(ct, set()).add(order3fn[g])
    sig_ok = (lift3.get((2, 1, 1)) == {2} and lift3.get((2, 2)) == {4}
              and lift3.get((4,)) == {8})
    check("gl23_invariant_signature_2_4", sig_ok,
          "transposition-lifts %s, double-transposition-lifts %s, "
          "4-cycle-lifts %s" % (lift3.get((2, 1, 1)), lift3.get((2, 2)),
                                lift3.get((4,))))

    n_fail = sum(1 for _, ok_ in CHECKS if not ok_)
    print()
    print("checks passed: %d / %d" % (len(CHECKS) - n_fail, len(CHECKS)))
    if n_fail == 0:
        print("ALL_CHECKS_PASSED")
    else:
        print("CHECKS_FAILED")
        sys.exit(1)


def perm_sign(perm):
    n = len(perm)
    sign = 1
    seen = set()
    for i in range(n):
        if i in seen:
            continue
        c, j = 0, i
        while j not in seen:
            seen.add(j)
            j = perm[j]
            c += 1
        if c % 2 == 0:
            sign = -sign
    return sign


if __name__ == "__main__":
    main()
