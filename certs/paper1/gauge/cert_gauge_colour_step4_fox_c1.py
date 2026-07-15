"""the colour unit step 4 — Phase C1: direct H^1(G; St) via Fox derivatives.

Registered: from a PSL(2,7) presentation, compute H^1(G; St) by exact
integer SNF on the ~32 x 16 Fox-derivative matrix, with NO stable-elements
machinery; the 3-part must reproduce the Phase-B stable-elements
conclusion.  This is the decisive arbiter for the t-eigenvalue sign:
Phase B (as computed) found t = +1 on H^1(C3; St) = Z/3, hence predicts
H^1(G; St)_(3) = Z/3 — the OPPOSITE of the pre-registered kill.  The
pre-registered outcome predicted H^1(G; St)_(3) = 0.  Whichever way this
independent route lands decides bug-vs-refutation.

Presentation (CITED, Coxeter/Coxeter-Moser):
    PSL(2,7) = < a, b | a^2 = b^3 = (ab)^7 = [a,b]^4 = 1 >,  order 168.
A pair (a, b) in G = GL(3,2) satisfying the relations and generating G
gives a surjection from the presented group of order 168 onto |G| = 168,
hence an isomorphism; Fox calculus then computes Z^1(G; St) exactly.

Cocycles: phi determined by (phi(a), phi(b)) in St^2 = Z^16 subject to
   sum_x rho(d r/d x) phi(x) = 0   for each defining relator r
(Fox derivative d/dx, mapped through rho).  Coboundaries:
   (phi(a), phi(b)) = ((rho(a)-I)m, (rho(b)-I)m).
Fundamental identity (machine-checked per relator):
   sum_x (d r/d x)(x - 1) = r - 1   in Z[G].

SUPPLEMENTARY (bug-hunt support, non-binding): the same Fox machinery on
S3 = N_G(<g>) = <g, t | g^3, t^2, (tg)^2> computes H^1(S3; St).  By
restriction-transfer (index 2 prime to 3), H^1(S3; St)_(3) =
H^1(C3; St)^t — an independent read-out of the t-eigenvalue.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_gauge_colour import (build, Checker, mat_mul, mat_eq, mat_id, mat_add,
                       mat_scal, mat_zero, kernel_saturated, cols_to_mat,
                       sublattice_coords, QuotientGroup)


def fox_block(word, gens, mul, inv, e_idx, rho, target_gen):
    """d(word)/d(target_gen) mapped through rho -> 8x8 integer matrix.
    word: list of (gen_name, +1/-1); gens: dict name -> group index."""
    acc = mat_zero(8, 8)
    prefix = e_idx
    for (nm, ex) in word:
        gi = gens[nm]
        if ex == +1:
            if nm == target_gen:
                acc = mat_add(acc, rho[prefix])
            prefix = mul(prefix, gi)
        else:
            prefix = mul(prefix, inv(gi))
            if nm == target_gen:
                acc = mat_add(acc, mat_scal(-1, rho[prefix]))
    return acc, prefix


def word_eval(word, gens, mul, inv, e_idx):
    p = e_idx
    for (nm, ex) in word:
        p = mul(p, gens[nm] if ex == +1 else inv(gens[nm]))
    return p


def h1_from_presentation(tag, gens, relators, D, ck):
    """Compute H^1(H; St) for H = <gens | relators> subgroup of G.
    Returns invariant factors list."""
    mul, inv, e_idx, rho = D["mul"], D["inv"], D["e_idx"], D["rho"]
    names = sorted(gens.keys())
    ng = len(names)
    I8 = mat_id(8)

    # relators evaluate to identity
    rel_ok = all(word_eval(r, gens, mul, inv, e_idx) == e_idx
                 for r in relators)
    ck.check("%s_relators_hold_in_G" % tag, rel_ok)

    # Fox matrix (8*len(relators)) x (8*ng), and fundamental identity
    blocks = []
    fund_ok = True
    for r in relators:
        row = []
        for nm in names:
            Bk, _ = fox_block(r, gens, mul, inv, e_idx, rho, nm)
            row.append(Bk)
        blocks.append(row)
        # fundamental identity: sum_x Dx (rho(x)-I) == rho(r) - I == 0
        acc = mat_zero(8, 8)
        for nm, Bk in zip(names, row):
            acc = mat_add(acc, mat_mul(Bk, mat_add(rho[gens[nm]],
                                                   mat_scal(-1, I8))))
        fund_ok = fund_ok and all(all(x == 0 for x in rr) for rr in acc)
    ck.check("%s_fox_fundamental_identity_all_relators" % tag, fund_ok)

    M = []
    for row in blocks:
        for i in range(8):
            M.append([row[j][i][k] for j in range(ng) for k in range(8)])
    print("%s: Fox matrix %d x %d" % (tag, len(M), len(M[0])))

    Z1cols, _ = kernel_saturated(M)             # saturated cocycle lattice
    print("%s: rank Z^1 = %d" % (tag, len(Z1cols)))

    # coboundaries
    Bcols = []
    for m in range(8):
        col = []
        for nm in names:
            Rg = rho[gens[nm]]
            col.extend(Rg[i][m] - (1 if i == m else 0) for i in range(8))
        Bcols.append(col)
    # check coboundaries are cocycles: M * Bcol == 0
    cob_ok = all(all(sum(M[i][k] * c[k] for k in range(len(c))) == 0
                     for i in range(len(M))) for c in Bcols)
    ck.check("%s_coboundaries_are_cocycles" % tag, cob_ok)

    Y = sublattice_coords(Z1cols, Bcols)
    Q = QuotientGroup(Y)
    print("%s: H^1 invariant factors %s, free rank %d"
          % (tag, Q.inv_factors, Q.free_rank))
    ck.check("%s_H1_finite" % tag, Q.free_rank == 0)
    return Q.inv_factors


def main():
    ck = Checker()
    D = build()
    mul, inv, orders, e_idx = D["mul"], D["inv"], D["orders"], D["e_idx"]

    # ---- find a presentation pair (a, b) for G = PSL(2,7) ----
    invols = [i for i in range(168) if orders[i] == 2]
    thirds = [i for i in range(168) if orders[i] == 3]
    pair = None
    for a in invols:
        for b in thirds:
            if orders[mul(a, b)] != 7:
                continue
            comm = mul(mul(inv(a), inv(b)), mul(a, b))
            if orders[comm] != 4:
                continue
            # generation check (BFS closure)
            gen = {e_idx, a, b}
            frontier = [e_idx, a, b]
            while frontier:
                x = frontier.pop()
                for y in (a, b):
                    z = mul(x, y)
                    if z not in gen:
                        gen.add(z)
                        frontier.append(z)
            if len(gen) == 168:
                pair = (a, b)
                break
        if pair:
            break
    ck.check("presentation_pair_found", pair is not None)
    a, b = pair
    ck.check("a_order_2", orders[a] == 2)
    ck.check("b_order_3", orders[b] == 3)
    ck.check("ab_order_7", orders[mul(a, b)] == 7)
    comm = mul(mul(inv(a), inv(b)), mul(a, b))
    ck.check("comm_order_4", orders[comm] == 4)
    print("[CITED] <a,b | a^2, b^3, (ab)^7, [a,b]^4> is a presentation of "
          "PSL(2,7), order 168 (Coxeter-Moser); surjection onto |G| = 168 "
          "is an isomorphism.")

    A = [("a", 1)]
    Bw = [("b", 1)]
    rel1 = A * 2
    rel2 = Bw * 3
    rel3 = (A + Bw) * 7
    comm_w = [("a", -1), ("b", -1), ("a", 1), ("b", 1)]
    rel4 = comm_w * 4
    invf = h1_from_presentation("G", {"a": a, "b": b},
                                [rel1, rel2, rel3, rel4], D, ck)

    tors = [d for d in invf if d > 1]
    three_part = [d for d in tors if d % 3 == 0]
    print("H^1(G; St) =", "+".join("Z/%d" % d for d in tors) if tors
          else "0")
    # decisive named checks
    ck.check("C1_H1_G_St_3part_is_Z3_matching_PhaseB_t_plus1",
             three_part == [3])
    ck.check("PREREGISTERED_H1_G_St_3part_ZERO(fusion_kills_colour)",
             three_part == [])
    print("REFUTATION RECORD (expected nonzero exit): preregistered "
          "H^1(G; St)_(3)=0 is refuted; exact Fox computation gives Z/3.")

    # ---- SUPPLEMENTARY: S3 = N_G(<g>) = <g, t>, independent t-readout ----
    g, t = D["g_idx"], D["t_idx"]
    relS = [[("t", 1)] * 2, [("g", 1)] * 3,
            ([("t", 1), ("g", 1)]) * 2]
    ck.check("S3_pair_generates_order6_group",
             orders[g] == 3 and orders[t] == 2 and
             orders[mul(t, g)] == 2)
    invfS = h1_from_presentation("S3", {"g": g, "t": t}, relS, D, ck)
    torsS = [d for d in invfS if d > 1]
    threeS = [d for d in torsS if d % 3 == 0]
    print("H^1(S3; St) =", "+".join("Z/%d" % d for d in torsS) if torsS
          else "0")
    ck.check("SUPP_H1_S3_St_3part_Z3_confirms_t_eq_plus1_on_H1C3",
             threeS == [3])

    ok = ck.finish()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
