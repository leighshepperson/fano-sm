# independent_weld_mckay_checks_A.py -- adversarial twin the McKay unit: claims (1), (2), (3)
# (1) SL(2,3): unique rational faithful 2-dim V2 (FS = -1); McKay(V2) = E6^(1)
#     with hub rho3 and marks = dims; other faithful 2-dims give directed
#     non-E6^(1) graphs.
# (2) A4-preimage subgroups H < SL(2,7) are SL(2,3); exactly the two 3-dim
#     irreps of SL(2,7) (chi(-I) = +3) restrict irreducibly, both to rho3.
# (3) E6^(1) + external node at hub (mult 1 = <Res W, rho3>) is T
#     (affine E6 + pendant at hub), external node = the pendant.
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

# ===================== CLAIM 1: SL(2,3) standalone ==========================
T3 = C.T3
S3s = C.bt_structure(T3)
check("1.table_SL23_exact_verified", verify_table(T3),
      f"degrees={T3.degrees}, p={T3.p}, e={T3.e}")
check("1.degrees_1112223", sorted(T3.degrees) == [1, 1, 1, 2, 2, 2, 3])

two = S3s['two']
faithful = [row_kernel_trivial(T3, i) for i in two]
check("1.all_three_2dims_faithful", all(faithful), str(faithful))
rational = [all(sp_is_rational(v) for v in T3.rows[i]) for i in two]
check("1.unique_rational_2dim", sum(rational) == 1, str(rational))
V2 = S3s['V2']
check("1.V2_identified", V2 is not None)
fsV2 = fs_indicator(T3, V2)
check("1.V2_FS_is_minus1", fsV2 == -1, f"FS(V2)={fsV2}")
oth = S3s['other2']
fs_oth = [fs_indicator(T3, i) for i in oth]
nonreal = [any(not sp_eq(v, sp_conj(v)) for v in T3.rows[i]) for i in oth]
check("1.other_2dims_nonreal_FS0", fs_oth == [0, 0] and all(nonreal),
      f"FS={fs_oth}, nonreal={nonreal}")

A3 = mckay_matrix(T3, V2)
check("1.McKay_V2_symmetric_01_zero_diag",
      all(A3[i][j] == A3[j][i] for i in range(7) for j in range(7)) and
      all(A3[i][i] == 0 for i in range(7)) and
      all(A3[i][j] in (0, 1) for i in range(7) for j in range(7)))
E6 = e6_affine_adj()
isosE6 = graph_isos(A3, E6)
check("1.McKay_V2_is_affine_E6", len(isosE6) > 0, f"#isos={len(isosE6)}")
marks_ok = all(sum((2 * (i == j) - A3[i][j]) * T3.degrees[j] for j in range(7)) == 0
               for i in range(7))
check("1.marks_equal_dimensions_(2I-A)d=0", marks_ok)
ha = C.hub_and_arms(A3)
check("1.hub_is_rho3", ha is not None and ha[0] == S3s['rho3'],
      f"hub={ha[0] if ha else None}, rho3={S3s['rho3']}")

for w in oth:
    Aw = mckay_matrix(T3, w)
    nonsym = any(Aw[i][j] != Aw[j][i] for i in range(7) for j in range(7))
    not_e6 = len(graph_isos(Aw, E6)) == 0
    check(f"1.other2dim_row{w}_directed_not_E6", nonsym and not_e6,
          f"nonsym={nonsym}, iso_to_E6={not not_e6}")

# ===================== CLAIM 2: embedding in SL(2,7) ========================
TG = C.TG
check("2.table_SL27_exact_verified", verify_table(TG),
      f"degrees={TG.degrees}, p={TG.p}, e={TG.e}")
check("2.two_S4_conjugacy_classes",
      len(C.SUBS24) == 14 and sorted(len(c) for c in C.SUB_CLASSES) == [7, 7])
profs = [C.order_profile(sorted(cl[0]), C.pmul, C.IP) for cl in C.SUB_CLASSES]
check("2.S4_order_profiles", all(p == {1: 1, 2: 9, 3: 8, 4: 6} for p in profs),
      str(profs))
isoS4 = [C.find_isomorphism(C.S4_ELS, C.S4_MUL, C.S4_ID,
                            sorted(cl[0]), C.pmul, C.IP) is not None
         for cl in C.SUB_CLASSES]
check("2.subgroups_iso_S4_explicit", all(isoS4), str(isoS4))

mI_cls = TG.cls_of[C.MINUS_I7]
deg3 = [i for i, d in enumerate(TG.degrees) if d == 3]
check("2.exactly_two_3dim_irreps", len(deg3) == 2)
chi_mI = [sp_int(TG.rows[i][mI_cls]) for i in deg3]
check("2.triplets_chi_minusI_plus3", chi_mI == [3, 3], str(chi_mI))

# analyze BOTH S4 classes (adversarial: point/line convention immaterial?)
H_DATA = []
for ci, cl in enumerate(C.SUB_CLASSES):
    tag = f"cls{ci}"
    S4set = cl[0]
    A4set = C.derived_subgroup(S4set)
    check(f"2.{tag}.A4_derived_order12_profile",
          len(A4set) == 12 and
          C.order_profile(sorted(A4set), C.pmul, C.IP) == {1: 1, 2: 3, 3: 8})
    check(f"2.{tag}.A4_iso_A4_explicit",
          C.find_isomorphism(C.A4_ELS, C.A4_MUL, C.A4_ID,
                             sorted(A4set), C.pmul, C.IP) is not None)
    Hels = C.preimage_in_sl27(A4set)
    check(f"2.{tag}.preimage_order_24", len(Hels) == 24)
    check(f"2.{tag}.preimage_contains_minusI", C.MINUS_I7 in Hels)
    phi = C.find_isomorphism(C.ELS3, C.MUL3, C.I3, Hels, C.MUL7, C.I7)
    check(f"2.{tag}.H_iso_SL23_explicit", phi is not None)
    TH = C.table_for_subgroup(Hels)
    check(f"2.{tag}.H_table_exact_verified", verify_table(TH),
          f"degrees={TH.degrees}")
    SH = C.bt_structure(TH)
    check(f"2.{tag}.H_structure_complete",
          SH['triv'] is not None and SH['V2'] is not None and
          SH['rho3'] is not None and len(SH['ntlin']) == 2 and
          len(SH['other2']) == 2)
    # restriction of ALL irreps of G
    norms = []
    for i in range(len(TG.rows)):
        res = C.restriction_row(TG, TH, i)
        ip = char_inner(res, res, TH)
        norms.append(ip)
    irr_idx = [i for i, v in enumerate(norms) if v == 1]
    triv_G = [i for i, d in enumerate(TG.degrees)
              if d == 1 and all(sp_int(v) == 1 for v in TG.rows[i])]
    expected = sorted(triv_G + deg3)
    check(f"2.{tag}.exactly_triplets_restrict_irreducibly",
          sorted(irr_idx) == expected,
          f"irred restrictions at {irr_idx}, norms={norms}")
    both_rho3 = all(
        C.rows_equal(TH, C.restriction_row(TG, TH, i), TH.rows[SH['rho3']])
        for i in deg3)
    check(f"2.{tag}.both_triplets_restrict_to_rho3", both_rho3)
    H_DATA.append((tag, S4set, A4set, Hels, TH, SH))

# ===================== CLAIM 3: the 8-node graph T ==========================
T8 = t8_adj()
for (tag, S4set, A4set, Hels, TH, SH) in H_DATA:
    AH = mckay_matrix(TH, SH['V2'])
    # external node attachment = decomposition vector of Res(W)
    attach = []
    for i in deg3:
        res = C.restriction_row(TG, TH, i)
        vec = [char_inner(res, TH.rows[k], TH) for k in range(7)]
        attach.append(vec)
    same = attach[0] == attach[1]
    mult_rho3 = attach[0][SH['rho3']]
    only_hub = all(v == 0 for k, v in enumerate(attach[0]) if k != SH['rho3'])
    check(f"3.{tag}.attach_vector_hub_only_mult1",
          same and mult_rho3 == 1 and only_hub,
          f"attach={attach[0]}, rho3 at {SH['rho3']}")
    A8 = [row[:] + [attach[0][k]] for k, row in enumerate(AH)]
    A8.append(attach[0] + [0])
    isos = graph_isos(A8, T8)
    check(f"3.{tag}.eight_node_graph_is_T", len(isos) > 0, f"#isos={len(isos)}")
    ext_targets = {p[7] for p in isos}
    check(f"3.{tag}.external_node_is_pendant", ext_targets == {7},
          f"external maps to {ext_targets} (pendant=7)")

npass = sum(1 for _, ok in RESULTS if ok)
nfail = len(RESULTS) - npass
print(f"SCRIPT_A_SUMMARY pass={npass} fail={nfail} elapsed={time.time()-t0:.1f}s")
