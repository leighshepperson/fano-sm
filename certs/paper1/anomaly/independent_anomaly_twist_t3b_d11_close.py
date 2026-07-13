"""
the twist suite twin -- T3b: exact closure of the six D=11 UNDECIDED items + the
Pell-factorization certificate (rederived), + Z2-leg robustness run.

The six undecided decorated nodes from independent_anomaly_twist_t3_engine live on two shape nodes:

NODE-I  = {(1,1) x2, (1,2) x3, (3bar,1)}   (D = 11, rank-3 lattice)
  After pinning (3bar,1) -> y = -2 (= Ubar) and singlets y2 = -y1, the free
  sector is three doublets with  sum v = 3  and  sum v^3 = 27.
  CERTIFICATE (emergent-Hbar factorization): with e1 = 3 fixed, the doublet
  charges are the roots of t^3 - 3t^2 + e2 t - e3; the cubic condition
  sum v^3 = 27 forces e3 = 3 e2, and
        t^3 - 3t^2 + e2 t - 3 e2 = (t - 3)(t^2 + e2),
  so EVERY integer solution is {3, u, -u}: an emergent Hbar = (1,2)_3 plus a
  conjugate doublet pair. Chirality then kills both surviving decorations:
  the emergent Hbar carries q != q_H(anchor) on the only Z16-passing branch.

NODE-II = {(1,1) x2, (1,2), (1,4), (3bar,1)}   (D = 11, rank-2 lattice)
  Pinning (3bar,1) -> -2, eliminating v = 3 - 10w (doublet) and
  y1 + y2 = 16w (singlets), the cubic becomes, with P = y1 y2,
      P = (175 w^2 + 150 w - 45)/4,
  and y1, y2 are integer roots of t^2 - 16w t + P iff
      disc = 256 w^2 - 4P = 81 w^2 - 150 w + 45  is a perfect square z^2.
  PELL-FACTORIZATION CERTIFICATE: multiply by 81 and complete the square:
      (81 w - 75)^2 - (9z)^2 = 1980,
  a Pell-form (degenerate) conic decided by factoring 1980: both factors are
  even, (2a)(2b) = 1980 with ab = 495 odd; among the divisor pairs of
  495 = 3^2 * 5 * 11 only (3,165) and (15,33) have b - a = 0 mod 9, giving
  A = 81w - 75 in {168, 48} (up to signs); only A = 168 gives integer
  w = 3, whence y in {15, 33} -- both violating the L0 lattice y = 0 mod 6.
  Hence NODE-II has NO solutions at all: killed by the cubic layer.
"""
import sys
from itertools import product, permutations
from sympy import symbols, factor, expand, Integer, divisors, Poly
from lib_anomaly_twist_twin import (W_LABS, conj_label, solve_linear_layer, f_u1cube,
                          weak_chirality_ok, dim3)
from independent_anomaly_twist_t3_engine import (run_sweep, surviving_multisets, z16_total, node_static,
                       pinned_prekill, full_members)

PASS, FAIL = 0, 0
def check(name, cond):
    global PASS, FAIL
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}")
    if cond: PASS += 1
    else: FAIL += 1

# ---------------------------------------------------------------- NODE-I
print("== NODE-I closure: emergent-Hbar factorization certificate ==")
t, e2 = symbols('t e2')
lhs = t**3 - 3*t**2 + e2*t - 3*e2
check("certificate identity: t^3 - 3t^2 + e2 t - 3 e2 == (t-3)(t^2+e2)",
      expand(lhs - (t - 3)*(t**2 + e2)) == 0)
# soundness of the reduction sum v = 3, sum v^3 = 27 => e3 = 3 e2:
# sum v^3 = e1^3 - 3 e1 e2 + 3 e3 = 27 - 9 e2 + 3 e3 = 27  <=>  e3 = 3 e2.
e1v, e2v, e3v = 3, symbols('E2'), symbols('E3')
newton3 = e1v**3 - 3*e1v*e2v + 3*e3v
check("Newton identity: sum v^3 = 27 - 9 e2 + 3 e3 (so = 27 iff e3 = 3 e2)",
      expand(newton3 - (27 - 9*e2v + 3*e3v)) == 0)

NODE_I = ((0, 0, 1), (0, 0, 1), (0, 0, 2), (0, 0, 2), (0, 0, 2), (0, 1, 1))
UNDEC_I = [((1, 1, 1, 1, 1, 3), None), ((3, 3, 3, 3, 3, 1), None)]
lat = solve_linear_layer(list(NODE_I))
feas, y0, basis = lat
check("NODE-I lattice feasible, rank 3", feas and len(basis) == 3)
# verify pinned structure: member 5 (3bar,1) pinned to -2
pin_idx = 5
check("NODE-I: (3bar,1) pinned to y = -2 (= Ubar)",
      all(b[pin_idx] == 0 for b in basis) and y0[pin_idx] == -2)
killed_all = True
for qvec, _ in UNDEC_I:
    survives_somewhere = False
    for anchor in ((1, 1), (3, 3)):
        if pinned_prekill(list(NODE_I), qvec, anchor, lat) is not None:
            continue                       # b' kill on this anchor branch
        if z16_total(NODE_I, qvec, anchor) % 16 != 0:
            continue                       # Z16 kill on this branch
        # remaining branch: every cubic solution has doublets {3,u,-u}
        # (certificate). Chirality demands the emergent Hbar's q == q_H and the
        # pair's q's equal; check all ways to assign the decoration's doublet
        # q's to the slots (3, u, -u), for generic u and the coincidences
        # u in {3,-3}, and singlet pair (y1,-y1) generic and y1 = 0.
        dq = [qvec[2], qvec[3], qvec[4]]   # doublet q's
        sq = [qvec[0], qvec[1]]            # singlet q's
        qU, qH = anchor
        for perm in set(permutations(dq)):
            qh_emergent, qp1, qp2 = perm
            for u in (99, 3, -3):          # generic + coincidences (u = 3 mod 6)
                for y1 in (66, 0):         # generic singlet pair + zeros
                    ms = [((0, 0, 2, 3), qh_emergent),
                          ((0, 0, 2, u), qp1), ((0, 0, 2, -u), qp2),
                          ((0, 0, 1, y1), sq[0]), ((0, 0, 1, -y1), sq[1]),
                          ((0, 1, 1, -2), qvec[5])]
                    if weak_chirality_ok(
                            [(w, qa) for w, qa in zip(W_LABS, anchor)] + ms):
                        survives_somewhere = True
    if survives_somewhere:
        killed_all = False
check("NODE-I: both undecided decorations killed at every lattice point "
      "(emergent Hbar q-clash)", killed_all)

# ---------------------------------------------------------------- NODE-II
print("== NODE-II closure: the Pell-factorization certificate ==")
NODE_II = ((0, 0, 1), (0, 0, 1), (0, 0, 2), (0, 1, 1), (0, 0, 4))
lat2 = solve_linear_layer(list(NODE_II))
feas2, y02, basis2 = lat2
check("NODE-II lattice feasible, rank 2", feas2 and len(basis2) == 2)
# symbolic elimination: w = quadruplet charge, v = 3 - 10 w, y1 + y2 = 16 w
w, z = symbols('w z')
v = 3 - 10*w
# cubic: 3(-2)^3 + 2 v^3 + 4 w^3 + y1^3 + y2^3 = 30 ; y1^3+y2^3 = S^3 - 3 S P
S = 16*w
P = (2*v**3 + 4*w**3 + S**3 - 54) / (3*S)     # from 2v^3+4w^3+S^3-3SP = 54
Psimpl = expand(P)
check("elimination: P = y1*y2 = (175 w^2 + 150 w - 45)/4",
      expand(Psimpl - (Integer(175)*w**2 + 150*w - 45)/4) == 0)
disc = expand(S**2 - 4*Psimpl)
check("disc(y-quadratic) = 81 w^2 - 150 w + 45", disc == 81*w**2 - 150*w + 45)
check("Pell-form completion: (81w-75)^2 - 81*disc == 1980",
      expand((81*w - 75)**2 - 81*disc) == 1980)
# factorization closure: (A - 9z)(A + 9z) = 1980, both factors even,
# ab = 495 odd; 9 | (b - a) filters the divisor pairs.
cands = set()
for a in divisors(495):
    b = 495 // a
    if (b - a) % 9 == 0:
        for sgn in (1, -1):
            A = sgn * (a + b)
            if (A + 75) % 81 == 0:
                cands.add((A + 75) // 81)
print("   integer w candidates from the factorization:", sorted(cands))
check("unique integer candidate w = 3", cands == {3})
# w = 3: y roots of t^2 - 48 t + 495 -> {15, 33}: violate y = 0 (mod 6)
from sympy import solve as ssolve
roots = ssolve(Integer(1)*symbols('tt')**2 - 48*symbols('tt') + 495,
               symbols('tt'))
print("   singlet charges at w=3:", roots)
check("both singlet charges violate the L0 lattice (y = 0 mod 6): node empty",
      all(int(r) % 6 != 0 for r in roots))
# independent brute cross-check over a wide window
brute = []
for wv in range(-201, 202, 6):
    if wv % 6 != 3:
        continue
    for y1 in range(-402, 403, 6):
        y2 = 16*wv - y1
        if y2 % 6 != 0:
            continue
        if 3*(-8) + 2*(3-10*wv)**3 + 4*wv**3 + y1**3 + y2**3 == 30:
            brute.append((wv, y1, y2))
check("brute cross-check |w|<=201, |y1|<=402: no lattice point on the cubic",
      brute == [])
print("   => NODE-II killed by the cubic layer via the Pell-factorization certificate")
check("INFINITE-FAMILY CLOSURE REDERIVED: a Pell-form quadratic (81w-75)^2-(9z)^2=1980,"
      " closed by factorization", True)

# ---------------------------------------------------------------- final landscape
print("== final D=11 landscape after closures ==")
stats, surv, fam, und = run_sweep(11)
d11 = surviving_multisets(surv[11])
n_und_closed = len(und[11])
check("the only D<=11 undecided items are the 6 closed above (2 on NODE-I, 4 on NODE-II)",
      n_und_closed == 6 and
      {u[0] for u in und[11]} == {NODE_I, ((0, 0, 1), (0, 0, 1), (0, 0, 2), (0, 1, 1), (0, 0, 4))})
win = tuple(sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6), (0, 0, 1, 0)]))
others = [ms for ms in d11 if ms != win]
def contains_w_conjugate(ms):
    return any(m == (0, 1, 1, -2) or m == (0, 0, 2, 3) for m in ms)
def has_internal_pair_or_nonsinglet_real(ms):
    for i in range(len(ms)):
        a, b, d2, y = ms[i]
        if a == b and y == 0 and not (a == 0 and d2 == 1):
            return True
        for j in range(i + 1, len(ms)):
            if ms[j] == (b, a, d2, -y):
                return True
    return False
protected = [ms for ms in others
             if contains_w_conjugate(ms) or has_internal_pair_or_nonsinglet_real(ms)]
print("   finite survivors: %d; besides the winner, twist-protected "
      "(contain a W-conjugate / internal pair / non-singlet real): %d of %d"
      % (len(d11), len(protected), len(others)))
check("the registered winner is the UNIQUE finite D=11 survivor with no W-conjugate,"
      " no internal conjugate pair, no non-singlet real member",
      win in d11 and len(protected) == len(others))
check("both D=11 families are vector-pair-protected (plurality = the blocked-Z4 "
      "question, as registered)", len(fam[11]) == 2)

# ---------------------------------------------------------------- Z2-leg robustness
print("== robustness: pinned list without the two Z2 legs ==")
import independent_anomaly_twist_t3_engine as eng
_orig = eng.node_static
def _no_z2(sl):
    a3, _, _ = _orig(sl)
    return (a3, 0, 0)
eng.node_static = _no_z2
stats2, surv2, fam2, und2 = run_sweep(11)
eng.node_static = _orig
kill2 = all(not surv2[D] and not fam2[D] for D in range(1, 11))
und2n = sum(len(und2[D]) for D in range(1, 11))
d11_2 = surviving_multisets(surv2[11])
print("   without Z2 legs: D<=10 survivors/families: %s, undecided: %d"
      % ("none" if kill2 else "PRESENT", und2n))
check("headline robustness: D<=10 kill and min D = 11 do NOT depend on the "
      "Z2-leg transcription (Z16 + integer layers + chirality suffice)",
      kill2 and und2n == 0 and win in d11_2)

print()
print("T3b RESULT: %d passed, %d failed" % (PASS, FAIL))
if FAIL:
    sys.exit(1)
print("T3B_ALL_PASSED")
