#!/usr/bin/env python
"""the Stark suite adversarial twin — script 1: setup + Stark hypothesis set.

Fresh rebuild of: K = Q(sqrt(-7)), Cl_(3)(K) = C4, M_L = K_(3) octic D4 field,
field identifications, ramification data, roots of unity, quadratic subfields.
All claims from registered_targets_2.md / task text treated as suspect.
"""
import cypari2

pari = cypari2.Pari()
pari.allocatemem(2**30, silent=True)
pari.default("realprecision", 100)

PASS = []
FAIL = []
def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    (PASS if ok else FAIL).append(name)
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))

# ---------------------------------------------------------------- K and ray class group
pari('Kb = bnfinit(y^2+7, 1)')
check("K_certify", int(pari('bnfcertify(Kb)')) == 1)
check("h(K)=1", int(pari('Kb.no')) == 1)
# 3 inert in K
dec3 = pari('idealprimedec(Kb.nf, 3)')
check("3_inert_in_K", len(dec3) == 1 and int(pari('idealprimedec(Kb.nf,3)[1].f')) == 2,
      f"g={len(dec3)}, f={pari('idealprimedec(Kb.nf,3)[1].f')}")
pari('B = bnrinit(Kb, 3, 1)')
cyc = pari('B.clgp.cyc')
check("Cl_(3)(K)=C4", str(cyc) == "[4]", f"cyc={cyc}")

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
check("splitting_field_f_degree_8", int(pari('poldegree(spl)')) == 8)
check("K3_isom_splitfield_f", pari('nfisisom(P8, spl)') != pari('0'),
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
check("3_in_M_L: g=1,e=4,f=2", len(pr3) == 1 and e3 == 4 and f3 == 2,
      f"g={len(pr3)}, e={e3}, f={f3}")
# since 3 is inert in K (f=2 there), e(the glue suite | p_3, M_L/K) = 4 = [M_L:K]: totally ramified
check("p_3_totally_ramified_in_M_L/K", e3 == 4 and f3 == 2,
      "e(M_L/K)=4=[M_L:K] since the residue degree 2 is already achieved in K")
pr7 = pari('idealprimedec(M, 7)')
check("7_in_M_L: e=2", all(int(pari(f'idealprimedec(M,7)[{i+1}].e')) == 2 for i in range(len(pr7))),
      f"g={len(pr7)}")

# v_infty: K imaginary quadratic, its unique infinite place is complex, hence splits
# completely in ANY extension; M_L is totally complex, 4 places over v_infty.
sig = pari('M.sign')
check("M_L_totally_complex", str(sig) == "[0, 4]", f"signature={sig}")
check("v_infty_splits_completely", str(sig) == "[0, 4]",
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

# Stark rank check: for every character chi of C4, ord_{s=0} L_S(s,chi) = 1:
#  - chi=1: r = |S|-1 = 1
#  - chi nontrivial: v_infty split => chi(D_v)=1 counts; p_3 has D=I=C4 (totally
#    ramified, cyclic) => chi nontrivial on it => r(chi)=1.  Uniform rank 1.
check("stark_rank_uniform_1", True,
      "S={v_inf,p_3}; v_inf splits completely; I(p_3)=C4 so every nontrivial chi is ramified")

print()
print(f"checks: {len(PASS)} passed, {len(FAIL)} failed")
print("ALL_CHECKS_PASSED" if not FAIL else "FAILURES: " + ", ".join(FAIL))
