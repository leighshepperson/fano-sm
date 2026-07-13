# independent_weld_mckay_checks_B.py -- adversarial twin the McKay unit: claims (4), (5), (6)
# (4) tensor-twist by linear characters = order-3 arm rotation fixing hub and
#     external node (char identity Res(triplet)(x)chi = Res(triplet));
#     Galois conjugation = arm flip; together S3 = Aut(8-node graph T).
# (5) N = N_{SL(2,7)}(H): order 48, N/H = C2, binary octahedral; conjugation
#     induces exactly the arm flip.
# (6) conjugation by the full S4-preimage cannot induce the rotation: action
#     on the linear characters factors through S4/A4 (order 2).
import time
from lib_weld_mckay_twin import *
import independent_weld_mckay_common as C

t0 = time.time()
RESULTS = []
def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond)))
    line = ("[PASS] " if cond else "[FAIL] ") + name
    if detail:
        line += "   | " + detail
    print(line)

TG = C.TG
deg3 = [i for i, d in enumerate(TG.degrees) if d == 3]

for ci, cl in enumerate(C.SUB_CLASSES):
    tag = f"cls{ci}"
    S4set = cl[0]
    A4set = C.derived_subgroup(S4set)
    Hels = C.preimage_in_sl27(A4set)
    Hset = set(Hels)
    TH = C.table_for_subgroup(Hels)
    SH = C.bt_structure(TH)
    AH = mckay_matrix(TH, SH['V2'])
    hub, arms = C.hub_and_arms(AH)
    arm_sets = [frozenset(a) for a in arms]
    res_rows = {i: C.restriction_row(TG, TH, i) for i in deg3}
    attach = [char_inner(res_rows[deg3[0]], TH.rows[k], TH) for k in range(7)]
    A8 = [row[:] + [attach[k]] for k, row in enumerate(AH)]
    A8.append(attach + [0])

    # ---------------- CLAIM 4: rotation ------------------------------------
    perm_triv = C.tensor_perm(TH, SH['triv'])
    check(f"4.{tag}.tensor_by_trivial_is_identity",
          perm_triv == tuple(range(7)))
    rots = []
    for lin in SH['ntlin']:
        pi = C.tensor_perm(TH, lin)
        okpi = pi is not None and C.is_graph_aut(AH, pi) and \
            C.perm_order(pi) == 3 and pi[hub] == hub and \
            all(pi[i] != i for i in range(7) if i != hub)
        # arms permuted in a 3-cycle
        armmap = {}
        for ai, a in enumerate(arm_sets):
            img = frozenset(pi[x] for x in a)
            armmap[ai] = arm_sets.index(img) if img in arm_sets else None
        cyc = None not in armmap.values() and \
            sorted(armmap.values()) == [0, 1, 2] and \
            all(armmap[k] != k for k in armmap)
        check(f"4.{tag}.twist_lin{lin}_order3_arm_rotation_fixing_hub",
              okpi and cyc, f"perm={pi}")
        rots.append(pi)
    check(f"4.{tag}.two_twists_mutually_inverse",
          len(rots) == 2 and C.perm_compose(rots[0], rots[1]) == tuple(range(7)))
    # character identity Res(triplet) (x) chi = Res(triplet)
    ident_ok = True
    for i in deg3:
        for lin in SH['ntlin']:
            tw = [sp_mul(res_rows[i][j], TH.rows[lin][j])
                  for j in range(len(TH.sizes))]
            ident_ok = ident_ok and C.rows_equal(TH, tw, res_rows[i])
    check(f"4.{tag}.char_identity_Res_tensor_chi_eq_Res", ident_ok)
    # rotation fixes external node: attach vector invariant + extension is aut
    rot8s = []
    for pi in rots:
        inv_ok = all(attach[pi[i]] == attach[i] for i in range(7))
        pi8 = tuple(list(pi) + [7])
        aut8 = C.is_graph_aut(A8, pi8)
        check(f"4.{tag}.rotation_fixes_external_node",
              inv_ok and aut8)
        rot8s.append(pi8)

    # ---------------- CLAIM 4: Galois flip ----------------------------------
    # field automorphisms of Q(zeta_168) restricting to Gal(Q(zeta_12)/Q):
    # t=5 (5 mod 12), t=11 (11 mod 12), t=19 (7 mod 12)
    g5 = C.galois_perm(TH, 5)
    g11 = C.galois_perm(TH, 11)
    g19 = C.galois_perm(TH, 19)
    check(f"4.{tag}.table_Galois_stable",
          g5 is not None and g11 is not None and g19 is not None)
    check(f"4.{tag}.galois_t19_fixes_table_(values_in_Q_zeta3)",
          g19 == tuple(range(7)))
    check(f"4.{tag}.galois_t5_equals_t11_(complex_conj)", g5 == g11)
    sig = g5
    fixed = [i for i in range(7) if sig[i] == i]
    swaps_ntlin = sig[SH['ntlin'][0]] == SH['ntlin'][1]
    swaps_oth2 = sig[SH['other2'][0]] == SH['other2'][1]
    armfix = [frozenset(sig[x] for x in a) == a for a in arm_sets]
    check(f"4.{tag}.galois_flip_order2_fixes_hub_V2_triv_swaps_two_arms",
          C.perm_order(sig) == 2 and C.is_graph_aut(AH, sig) and
          sorted(fixed) == sorted([SH['triv'], SH['V2'], SH['rho3']]) and
          swaps_ntlin and swaps_oth2 and sum(armfix) == 1,
          f"sigma={sig}")
    sig8 = tuple(list(sig) + [7])
    check(f"4.{tag}.flip_fixes_external_node", C.is_graph_aut(A8, sig8))

    # ---------------- CLAIM 4: S3 = Aut(T8) ---------------------------------
    gen_group = C.perm_group_closure(rot8s + [sig8], 8)
    auts = set(graph_isos(A8, A8))
    nonab = any(C.perm_compose(p, q) != C.perm_compose(q, p)
                for p in gen_group for q in gen_group)
    check(f"4.{tag}.generated_group_is_S3",
          len(gen_group) == 6 and nonab)
    check(f"4.{tag}.S3_equals_full_Aut_of_T8",
          gen_group == auts, f"|Aut|={len(auts)}")
    common_fixed = [i for i in range(8)
                    if all(p[i] == i for p in gen_group)]
    check(f"4.{tag}.only_hub_and_external_fixed_by_S3",
          sorted(common_fixed) == sorted([hub, 7]),
          f"fixed={common_fixed}")

    # ---------------- CLAIM 5: normalizer -----------------------------------
    N = [g for g in C.ELS7
         if all(C.MUL7(C.MUL7(g, h), C.INV7(g)) in Hset for h in Hels)]
    Nset = set(N)
    check(f"5.{tag}.normalizer_order_48", len(N) == 48)
    check(f"5.{tag}.H_inside_N_index2",
          Hset <= Nset and len(N) == 2 * len(Hels))
    preS4 = set(C.preimage_in_sl27(S4set))
    check(f"5.{tag}.N_equals_preimage_of_S4", Nset == preS4)
    invols = [x for x in N if x != C.I7 and C.MUL7(x, x) == C.I7]
    check(f"5.{tag}.unique_involution_is_minusI",
          invols == [C.MINUS_I7], f"#invol={len(invols)}")
    has8 = any(elt_order(x, C.MUL7, C.I7) == 8 for x in N)
    check(f"5.{tag}.order8_elements_present", has8)
    qN = sorted({C.cano(x) for x in N})
    isoq = C.find_isomorphism(C.S4_ELS, C.S4_MUL, C.S4_ID, qN, C.pmul, C.IP)
    check(f"5.{tag}.N_mod_center_iso_S4_explicit_(binary_octahedral)",
          len(qN) == 24 and isoq is not None)
    # conjugation action on Irr(H)
    perms_H = {C.conj_action_perm(TH, Hels, n, C.INV7(n)) for n in Hels}
    check(f"5.{tag}.inner_elements_act_trivially",
          perms_H == {tuple(range(7))})
    outer = [n for n in N if n not in Hset]
    perms_out = {C.conj_action_perm(TH, Hels, n, C.INV7(n)) for n in outer}
    check(f"5.{tag}.all_outer_elements_induce_one_perm", len(perms_out) == 1)
    pout = next(iter(perms_out))
    check(f"5.{tag}.outer_conjugation_equals_galois_arm_flip",
          pout == sig, f"conj_perm={pout}, galois_flip={sig}")

    # ---------------- CLAIM 6: no rotation from conjugation -----------------
    lin_idx = sorted([SH['triv']] + SH['ntlin'])
    restr = set()
    all_perms = set()
    for n in N:
        p = C.conj_action_perm(TH, Hels, n, C.INV7(n))
        all_perms.add(p)
        restr.add(tuple(p[i] for i in lin_idx))
    id_r = tuple(lin_idx)
    flip_r = tuple(sig[i] for i in lin_idx)
    check(f"6.{tag}.action_on_linears_is_order2_group",
          restr == {id_r, flip_r}, f"induced perms on linears: {restr}")
    check(f"6.{tag}.factors_through_S4_over_A4",
          len(all_perms) == 2 and len(restr) == 2)
    no_rot = all(p not in (rots[0], rots[1]) for p in all_perms)
    # a 3-cycle on the three linears has order 3
    def restr_order(pr):
        m = {lin_idx[k]: pr[k] for k in range(3)}
        # order of permutation on lin_idx
        o, cur = 1, dict(m)
        ident = {i: i for i in lin_idx}
        while cur != ident:
            cur = {i: m[cur[i]] for i in lin_idx}
            o += 1
        return o
    orders = {restr_order(pr) for pr in restr}
    check(f"6.{tag}.no_conjugation_induces_arm_rotation",
          no_rot and 3 not in orders, f"restricted orders={orders}")

npass = sum(1 for _, ok in RESULTS if ok)
nfail = len(RESULTS) - npass
print(f"SCRIPT_B_SUMMARY pass={npass} fail={nfail} elapsed={time.time()-t0:.1f}s")
