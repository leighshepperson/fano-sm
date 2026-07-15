#!/usr/bin/env python
"""the Stark suite adversarial twin — script 6: the ramification fence and the sqrt(2) exclusion.

Fresh: derive the conductor-49 CM curve from j(tau_-7) = -3375; build
K(E[3]) as a degree-16 number field; verify the tower
Q < Q(sqrt21) < L < M_L < K(E[3]); census of quadratic subfields;
theorem-route corollary excluding Q(sqrt2) and hence 17+12sqrt2 = (1+sqrt2)^4.
"""
import cypari2
from sympy import sqrt, expand, Rational, Poly, symbols

pari = cypari2.Pari()
pari.allocatemem(2**31, silent=True)
pari.default("realprecision", 80)

PASS, FAIL = [], []
def check(name, ok, detail=""):
    tag = "[PASS]" if ok else "[FAIL]"
    (PASS if ok else FAIL).append(name)
    print(f"{tag} {name}" + (f"  -- {detail}" if detail else ""))

# ---------------------------------------------------------------- derive E (49a)
pari('E0 = ellminimalmodel(ellinit(ellfromj(-3375)))')
pari('tw = ellminimaltwist(E0)')
pari('E = ellminimalmodel(ellinit(elltwist(E0, tw)))')
ainv = str(pari('[E.a1,E.a2,E.a3,E.a4,E.a6]'))
check("derived_minimal_conductor49_curve", int(pari('ellglobalred(E)[1]')) == 49,
      f"a-invariants {ainv} (LMFDB 49.a shape), conductor 49")
cm_anchor = (int(pari('E.j')) == -3375 and str(pari('ellap(E, 11)')) == '4' and
             int(pari('E.disc')) % 7 == 0)
check("CM anchor: j = -3375 = -15^3 with the stated conductor-49 model and a_11 = 4",
      cm_anchor)
check("j_invariant", str(pari('E.j')) == "-3375")

# ---------------------------------------------------------------- 3-division field
pari('h = elldivpol(E, 3)')
print("   psi_3 =", pari('h'))
pari('F1p = nfsplitting(h)')
check("xcoord_field_degree_8", int(pari('poldegree(F1p)')) == 8)
pari('gML = x^8 + 36*x^6 + 270*x^4 + 4131*x^2 + 729')
check("xcoord_splitting_field_IS_M_L", pari('nfisisom(F1p, gML)') != pari('0'),
      "Q(x(E[3])) = M_L -- the tower step M_L < K(E[3])")

# y-coordinates: adjoin sqrt(D(x1)), D = (a1 x + a3)^2 + 4(x^3 + a2 x^2 + a4 x + a6)
pari('F1 = nfinit(subst(F1p, x, yv))')
pari('xr = nfroots(F1, subst(h, x, x))')
nroots = int(str(pari('#xr')))
check("h_splits_in_F1", nroots == 4)
pari('a1 = E.a1; a2 = E.a2; a3 = E.a3; a4 = E.a4; a6 = E.a6')
pari('Dpol(t) = (a1*t + a3)^2 + 4*(t^3 + a2*t^2 + a4*t + a6)')
pari('D1 = Dpol(xr[1])')
fac = pari('nffactor(F1, x^2 - D1)')
nfac = int(pari('matsize(nffactor(F1, x^2 - D1))[1]'))
check("y_not_in_xfield", nfac == 1, "x^2 - D(x1) irreducible over M_L => [Q(E[3]):Q] = 16")
pari('rel = rnfequation(F1, x^2 - D1)')
pari('T16 = polredbest(rel)')
check("division_field_degree_16", int(pari('poldegree(T16)')) == 16)
pari('N = nfinit(subst(T16, x, zv))')
# all four y-sqrts must lie in N (so N really is Q(E[3]))
pari('xrN = nfroots(N, h)')
check("h_splits_in_N", int(str(pari('#xrN'))) == 4)
allsplit = all(int(pari(f'matsize(nffactor(N, x^2 - Dpol(xrN[{i}])))[1]')) == 2 for i in range(1, 5))
check("all_y_coords_in_N", allsplit, "every x^2 - D(x_i) splits => N = Q(E[3])")
check("K_in_N", int(str(pari('#nfroots(N, x^2+7)'))) == 2, "sqrt(-7) in N => K(E[3]) = Q(E[3]) = N")
check("zeta3_in_N", int(str(pari('#nfroots(N, x^2+3)'))) == 2, "Weil pairing: sqrt(-3) in N")
check("M_L_in_N", pari('nfisincl(gML, T16)') != pari('0'))
check("N_galois_over_Q", int(str(pari('#nfgaloisconj(N)'))) == 16)

# ---------------------------------------------------------------- ramification
dN = pari('N.disc')
from sympy import Integer, factorint
dNfac = factorint(int(str(dN)))
check("disc_K(E[3])_supported_on_3_7", set(dNfac.keys()) <= {3, 7, -1},
      f"disc = {dN} = {dNfac}")
check("disc_L_supported_3_7", int(pari('nfdisc(x^4-x^3-3*x^2-x+1)')) == -3**3 * 7**2)
check("disc_ML_supported_3_7", int(pari('nfdisc(gML)')) == 3**6 * 7**4)
check("NOS_inputs", int(pari('ellglobalred(E)[1]')) == 49,
      "Neron-Ogg-Shafarevich: Q(E[3])/Q unramified outside 3*N_E => {3,7} (classical import); "
      "disc computation above confirms it unconditionally")

# ---------------------------------------------------------------- quadratic census
def quad_subfield_discs(polname):
    n = int(str(pari(f'#nfsubfields({polname}, 2)')))
    return sorted(int(pari(f'nfdisc(nfsubfields({polname},2)[{i}][1])')) for i in range(1, n + 1))
dL = quad_subfield_discs('x^4-x^3-3*x^2-x+1')
dM = quad_subfield_discs('gML')
dN2 = quad_subfield_discs('T16')
print("   quadratic subfield discs: L:", dL, " M_L:", dM, " K(E[3]):", dN2)
check("census_L", dL == [21])
check("census_M_L", dM == [-7, -3, 21])
check("census_K(E[3])", dN2 == [-7, -3, 21],
      "no new quadratic subfields appear at the top of the tower")
census_exact = sorted(set(dL + dM + dN2)) == [-7, -3, 21]
check("CENSUS_EXACT", census_exact,
      "quadratic fields in the tower are EXACTLY {Q(sqrt-3), Q(sqrt-7), Q(sqrt21)}")

# fundamental discriminants supported on {3,7}: exactly -3, -7, 21
cands = []
for d in (-1, 3, -3, 7, -7, 21, -21):
    if d % 4 == 1:  # odd squarefree d: fundamental iff d = 1 mod 4
        cands.append(d)
check("fundamental_discs_supported_3_7", sorted(cands) == [-7, -3, 21],
      "any other quadratic field ramifies at 2 or at a prime not in {3,7}")

# ---------------------------------------------------------------- the corollary
x = symbols('x')
val = 17 + 12 * sqrt(2)
pell_identity = expand((1 + sqrt(2)) ** 4 - val) == 0
minpoly_identity = expand((x - val) * (x - (17 - 12 * sqrt(2)))) - (x**2 - 34 * x + 1) == 0
sqrt2_disc_8 = int(pari('nfdisc(x^2 - 2)')) == 8
check("pell_identity", pell_identity, "17+12sqrt2 = (1+sqrt2)^4 exact")
check("minpoly_x2-34x+1", minpoly_identity)
check("Q(17+12sqrt2)=Q(sqrt2)_disc_8", sqrt2_disc_8,
      "disc(Q(sqrt2)) = 8: ramified at 2")
print("""
   COROLLARY (two lines):
   1. Every quadratic subfield of any field in the tower Q < Q(sqrt21) < L < M_L
      < K(E[3]) is unramified outside {3,7} (tower discs above are 3^a 7^b), hence
      has fundamental discriminant in {-3, -7, 21}.
   2. Q(17+12sqrt2) = Q(sqrt2) has discriminant 8, ramified at 2; therefore
      17+12sqrt2 = (1+sqrt2)^4 lies in NO field of the tower.  QED
""")
check("SQRT2_UNREACHABLE_BY_THEOREM",
      census_exact and pell_identity and minpoly_identity and sqrt2_disc_8,
      "the exact census and discriminant-8 quadratic field exclude sqrt(2)")

print()
print(f"checks: {len(PASS)} passed, {len(FAIL)} failed")
print("ALL_CHECKS_PASSED" if not FAIL else "FAILURES: " + ", ".join(FAIL))
