#!/usr/bin/env python
"""the Stark suite adversarial twin — script 1: setup + Stark hypothesis set.

Fresh rebuild of: K = Q(sqrt(-7)), Cl_(3)(K) = C4, M_L = K_(3) octic D4 field,
field identifications, ramification data, roots of unity, quadratic subfields.
All claims from registered_targets_2.md / task text treated as suspect.
"""
import sys

import cypari2

pari = cypari2.Pari()
pari.allocatemem(2**30, silent=True)
pari.default("realprecision", 100)

PASS = []
FAIL = []
RESULTS = {}
def check(name, ok, detail=""):
    ok = bool(ok)
    RESULTS[name] = ok
    tag = "[PASS]" if ok else "[FAIL]"
    (PASS if ok else FAIL).append(name)
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))

# ---------------------------------------------------------------- K and ray class group
pari('Kb = bnfinit(y^2+7, 1)')
check("K_certify", int(pari('bnfcertify(Kb)')) == 1)
check("h(K)=1", int(pari('Kb.no')) == 1)
# 3 inert in K
dec3 = pari('idealprimedec(Kb.nf, 3)')
three_inert_in_K = len(dec3) == 1 and int(pari('idealprimedec(Kb.nf,3)[1].f')) == 2
check("3_inert_in_K", three_inert_in_K,
      f"g={len(dec3)}, f={pari('idealprimedec(Kb.nf,3)[1].f')}")
pari('B = bnrinit(Kb, 3, 1)')
cyc = pari('B.clgp.cyc')
rayclass_group_C4 = str(cyc) == "[4]"
check("Cl_(3)(K)=C4", rayclass_group_C4, f"cyc={cyc}")

# ---------------------------------------------------------------- ray class field K_(3)
pari('rel = bnrclassfield(B)[1]')
pari('abs8 = rnfequation(Kb.nf, rel)')
pari('P8 = polredbest(abs8)')
print("   K_(3) absolute polynomial (reduced):", pari('P8'))

pari('f = x^4 - x^3 - 3*x^2 - x + 1')
pari('g = x^8 + 36*x^6 + 270*x^4 + 4131*x^2 + 729')
check("f_irreducible", int(pari('polisirreducible(f)')) == 1)
check("g_irreducible", int(pari('polisirreducible(g)')) == 1)
pari('spl = nfsplitting(f)')
splitting_field_degree_8 = int(pari('poldegree(spl)')) == 8
check("splitting_field_f_degree_8", splitting_field_degree_8)
K3_isom_splitfield_f = pari('nfisisom(P8, spl)') != pari('0')
check("K3_isom_splitfield_f", K3_isom_splitfield_f,
      "M_L := splitting field of f equals ray class field K_(3)")
check("K3_isom_Q[x]/g", pari('nfisisom(P8, g)') != pari('0'),
      "the eps_S minimal-polynomial field IS K_(3)")

# Galois group D4 (GAP id [8,3] = D4)
gid = pari('galoisidentify(galoisinit(P8))')
check("Gal(M_L/Q)=D4", str(gid) == "[8, 3]", f"galoisidentify={gid}")

# discriminants (tower route sanity)
check("disc_L=-3^3*7^2", int(pari('nfdisc(f)')) == -1323)
check("disc_M_L=3^6*7^4", int(pari('nfdisc(g)')) == 3**6 * 7**4)

# ---------------------------------------------------------------- work in M := Q[x]/(g)
pari('M = nfinit(g)')
# ramification of 3 in M_L/Q
pr3 = pari('idealprimedec(M, 3)')
e3 = int(pari('idealprimedec(M,3)[1].e')); f3 = int(pari('idealprimedec(M,3)[1].f'))
three_in_ML = len(pr3) == 1 and e3 == 4 and f3 == 2
check("3_in_M_L: g=1,e=4,f=2", three_in_ML,
      f"g={len(pr3)}, e={e3}, f={f3}")
# since 3 is inert in K (f=2 there), e(the glue suite | p_3, M_L/K) = 4 = [M_L:K]: totally ramified
p3_totally_ramified = (three_inert_in_K and three_in_ML and rayclass_group_C4
                        and K3_isom_splitfield_f)
check("p_3_totally_ramified_in_M_L/K", p3_totally_ramified,
      "e(M_L/K)=4=[M_L:K] since the residue degree 2 is already achieved in K")
pr7 = pari('idealprimedec(M, 7)')
check("7_in_M_L: e=2", all(int(pari(f'idealprimedec(M,7)[{i+1}].e')) == 2 for i in range(len(pr7))),
      f"g={len(pr7)}")

# v_infty: K imaginary quadratic, its unique infinite place is complex, hence splits
# completely in ANY extension; M_L is totally complex, 4 places over v_infty.
sig = pari('M.sign')
ML_totally_complex = str(sig) == "[0, 4]"
check("M_L_totally_complex", ML_totally_complex, f"signature={sig}")
vinfty_splits_completely = ML_totally_complex and K3_isom_splitfield_f
check("v_infty_splits_completely", vinfty_splits_completely,
      "complex place: splits completely in M_L/K by definition (4 places over it)")

# roots of unity: e = |mu(M_L)| = 6  (this is the 'e' in the Stark formula;
# ramification index of 3 in M_L/Q is 4, NOT 6 -- disambiguation recorded)
rou = pari('nfrootsof1(M)')
check("mu(M_L)=mu_6", int(pari('nfrootsof1(M)[1]')) == 6, f"nfrootsof1={rou}")

# ---------------------------------------------------------------- subfields
subs2_M = pari('nfsubfields(M, 2)')
discs = sorted(int(pari(f'nfdisc(nfsubfields(M,2)[{i+1}][1])')) for i in range(len(subs2_M)))
check("quadratic_subfields_M_L={-7,-3,21}", discs == [-7, -3, 21], f"discs={discs}")
subs2_L = pari('nfsubfields(f, 2)')
discs_L = sorted(int(pari(f'nfdisc(nfsubfields(f,2)[{i+1}][1])')) for i in range(len(subs2_L)))
check("quadratic_subfields_L={21}", discs_L == [21], f"discs={discs_L}")
# x^2+3, x^2+7 irreducible over L (K and Q(sqrt-3) NOT subfields of L)
pari('Lnf = nfinit(subst(f, x, t))')
n3 = pari('nffactor(Lnf, x^2+3)'); n7 = pari('nffactor(Lnf, x^2+7)')
check("x^2+3_irred_over_L", int(pari('matsize(nffactor(Lnf, x^2+3))[1]')) == 1)
check("x^2+7_irred_over_L", int(pari('matsize(nffactor(Lnf, x^2+7))[1]')) == 1)

# L embeds in M (tower Q(sqrt21) < L < M_L)
check("L_embeds_in_M_L", pari('nfisincl(f, g)') != pari('0'))

# Stark rank check.  For the four characters chi_j of C4, j=0,...,3,
# r_S(chi_j) = dim chi_j^{D_inf} + dim chi_j^{D_p3} - [j=0].
# D_inf is trivial (the complex place splits completely), whereas D_p3=C4.
c4_characters = range(4)
infinity_invariants = [1 for _ in c4_characters]
p3_invariants = [1 if j == 0 else 0 for j in c4_characters]
stark_ranks = [infinity_invariants[j] + p3_invariants[j] - int(j == 0)
               for j in c4_characters]
rank_prerequisites = (
    "Cl_(3)(K)=C4", "K3_isom_splitfield_f",
    "p_3_totally_ramified_in_M_L/K", "v_infty_splits_completely",
)
rank_inputs = all(RESULTS.get(name, False) for name in rank_prerequisites)
check("stark_rank_uniform_1", rank_inputs and stark_ranks == [1, 1, 1, 1],
      f"r_S(chi_0,...,chi_3)={stark_ranks}; D_inf=1, D_p3=C4")

print()
print(f"checks: {len(PASS)} passed, {len(FAIL)} failed")
print("ALL_CHECKS_PASSED" if not FAIL else "FAILURES: " + ", ".join(FAIL))
if FAIL:
    raise SystemExit(1)
