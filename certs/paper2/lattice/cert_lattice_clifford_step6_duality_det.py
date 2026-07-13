#!/usr/bin/env python3
"""the Clifford unit STEP 6 (Q) — det_Q of the projective-duality action on the free layer.

Registered test: compute the duality action's det_Q on the free layer of
H^1 = Z^4 (+) Z/3, per incidence, from cert_3_5's BOTH transport conventions
(oriented-chain: (p,L) -> -(L^perp, p^perp); plain-permutation:
(p,L) -> (L^perp, p^perp)); report the transport-invariant reading.

  det_Q = -1  => unit branch passes (chi <-> chi-bar on Z(C0), equivariant
                 with the verified -1 on the H^1 colour class);
  det_Q = +1  => unit REFUTED (the Clifford centre and the Sector-I colour
                 ring transform OPPOSITELY under the one canonical symmetry);
  not canonically posable => BLOCKED (ingredient: canonical free-layer
                 duality anchoring).

Canonicity of the reading is itself certified: (i) the two transports differ
by the global sign -Q, which has det (+1)^4-invariant effect in even rank;
(ii) inner conjugation acts trivially on the H^1 quotient (so the outer
representative's choice of h_A transporters does not move det); (iii) det is
basis-independent (Smith-basis conjugation).

The heavy category machinery is imported read-only from the verified paper
certs (this is what "from cert_3_5's two conventions" registers); the induced
matrices, blocks and determinants are recomputed here, not read from any
stored artifact.

Why det on the free layer decides the centre action: for an even-rank even
lattice, an isometry g extends to the Clifford order and acts on the centre
Z(C0) = Z[zeta_3] by delta -> det(g) delta (the volume element is multiplied
by det g); det = +1 fixes chi, det = -1 swaps chi <-> chi-bar.  A duality
action on the FREE LAYER with det +1 therefore FIXES the Clifford colour
ring, while the same duality INVERTS the Sector-I colour class (paper
Lemma 4.5(ii), convention-free at group level: the outer automorphism swaps
the conjugate triplets).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# Vendored copies of the converged-paper cert modules this step imports
# (cert_3_5_duality + core/{category,group,intlinalg}) live in the sibling
# heawood/ directory of the vendored cross-corpus corpus (repo-relative).
CERTS = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib", "duality_core"))
sys.path.insert(0, CERTS)
sys.path.insert(0, os.path.join(CERTS, "core"))

import sympy as sp
from category import build
from group import G, ID, INV, PERM, NAMES, POINTS, matmul, order_of, EDGES, EDGE_INDEX
from intlinalg import snf_with_transforms
import cert_3_5_duality as c35

checks = {}

# ---- rebuild the polarity data (functions from cert_3_5, re-executed) -------
sperm = c35.sigma_edge_perm()
checks["sigma_edge_permutation_valid"] = sorted(sperm) == list(range(21))
checks["sigma_is_involution_on_edges"] = (
    [sperm[sperm[i]] for i in range(21)] == list(range(21)))

conj = {g: c35.conj_by_sigma(g) for g in G}
checks["conjugation_lands_in_G"] = all(c in set(G) for c in conj.values())

data = build()
sub, basis, dim, morph = data["sub"], data["basis"], data["dim"], data["morph"]
d0, K, M = data["d0"], data["K"], data["M"]
C0, C0i = data["C0"], data["C0i"]
C1, C1i = data["C1"], data["C1i"]
mor1 = data["mor1"]

def type_of(H):
    for nm in NAMES:
        A = sub[nm]
        if len(A) != len(H):
            continue
        for x in G:
            xi = INV[x]
            if frozenset(matmul(matmul(x, h), xi) for h in H) == A:
                return nm, x
    return None, None

typemap, hmap = {}, {}
for nm in NAMES:
    Hs = frozenset(conj[g] for g in sub[nm])
    nm2, x = type_of(Hs)
    typemap[nm] = nm2
    hmap[nm] = x
checks["object_map_bijection"] = sorted(typemap.values()) == sorted(NAMES)

U, S, _Vt = snf_with_transforms(M)
dfac = [int(S[i, i]) for i in range(min(S.shape))]
checks["smith_1x15_then_3"] = dfac == [1] * 15 + [3]
Uinv = U.inv()

def phi_matrix(nm, sign):
    nm2 = typemap[nm]
    Ba, Bb = basis[nm], basis[nm2]
    hp = PERM[hmap[nm]]
    pp = [hp[sperm[i]] for i in range(21)]
    cols = []
    for k in range(dim[nm]):
        u = Ba[:, k]
        v = sp.zeros(21, 1)
        for i in range(21):
            v[pp[i], 0] = sign * u[i, 0]
        sol, _ = Bb.gauss_jordan_solve(v)
        cols.append(sol)
    return sp.Matrix.hstack(*cols)

def morph_image(a, b, g):
    a2, b2 = typemap[a], typemap[b]
    g2 = matmul(hmap[b], matmul(conj[g], INV[hmap[a]]))
    key = frozenset(matmul(x, g2) for x in sub[b2])
    for gg in morph[(a2, b2)]:
        if frozenset(matmul(x, gg) for x in sub[b2]) == key:
            return (a2, b2, gg)
    raise RuntimeError("morphism image not found")

def transport_free_block(sign, tag):
    Phi = {nm: phi_matrix(nm, sign) for nm in NAMES}
    T0 = sp.zeros(len(C0), len(C0))
    for a in NAMES:
        a2 = typemap[a]
        Pm = Phi[a]
        for i in range(dim[a]):
            for j in range(dim[a2]):
                T0[C0i[(a2, j)], C0i[(a, i)]] += Pm[j, i]
    T1 = sp.zeros(len(C1), len(C1))
    for (a, b, g) in mor1:
        m2 = morph_image(a, b, g)
        Pm = Phi[a]
        for i in range(dim[a]):
            for j in range(dim[m2[0]]):
                T1[C1i[(m2, j)], C1i[((a, b, g), i)]] += Pm[j, i]
    checks[f"functoriality_T1_d0_eq_d0_T0[{tag}]"] = (
        T1 * d0 - d0 * T0).is_zero_matrix
    TK = T1 * K
    X = sp.Matrix.hstack(*[K.gauss_jordan_solve(TK[:, j])[0]
                           for j in range(K.cols)])
    checks[f"T_preserves_ker_d1[{tag}]"] = all(
        sp.Rational(X[i, j]).q == 1 for i in range(20) for j in range(20))
    Q = U * X * Uinv
    checks[f"Q_integral[{tag}]"] = all(
        sp.Rational(Q[i, j]).q == 1 for i in range(20) for j in range(20))
    # torsion (coordinate 15, invariant factor 3) maps to torsion:
    checks[f"torsion_to_torsion[{tag}]"] = all(
        int(Q[i, 15]) == 0 for i in range(16, 20))
    Fq = Q[16:20, 16:20]
    checks[f"free_block_involution[{tag}]"] = (Fq * Fq - sp.eye(4)).is_zero_matrix
    tors = int(Q[15, 15]) % 3
    return Q, Fq, tors

Q_chain, F_chain, t_chain = transport_free_block(-1, "oriented-chain")
Q_perm, F_perm, t_perm = transport_free_block(+1, "plain-permutation")

checks["transports_differ_by_global_sign"] = (Q_perm + Q_chain).is_zero_matrix
checks["torsion_minus1_oriented_chain"] = t_chain == 2      # -1 mod 3
checks["torsion_plus1_plain_permutation"] = t_perm == 1

det_chain = int(F_chain.det())
det_perm = int(F_perm.det())
eig_chain = sorted(int(k) for k, v in F_chain.eigenvals().items()
                   for _ in range(v))
print(f"  [info] free 4x4 block, oriented-chain transport:\n{F_chain}")
print(f"  [info] eigenvalues (oriented-chain) = {eig_chain}")
print(f"  [info] det_Q(free layer): oriented-chain = {det_chain}, "
      f"plain-permutation = {det_perm}")

# canonicity certificates for the det reading
checks["det_transport_invariant"] = det_chain == det_perm
# inner conjugation acts trivially on the quotient => outer rep canonical
g0 = next(g for g in G if order_of(g) == 7)
conj0 = {g: matmul(g0, matmul(g, INV[g0])) for g in G}
typemap0, hmap0 = {}, {}
for nm in NAMES:
    Hs = frozenset(conj0[g] for g in sub[nm])
    nm2, x = type_of(Hs)
    typemap0[nm] = nm2
    hmap0[nm] = x
checks["inner_fixes_types"] = all(typemap0[nm] == nm for nm in NAMES)
p0 = PERM[g0]
Phi0 = {}
for nm in NAMES:
    Ba, Bb = basis[nm], basis[typemap0[nm]]
    hp = PERM[hmap0[nm]]
    pp = [hp[p0[i]] for i in range(21)]
    cols = []
    for k in range(dim[nm]):
        u = Ba[:, k]
        v = sp.zeros(21, 1)
        for i in range(21):
            v[pp[i], 0] = u[i, 0]
        sol, _ = Bb.gauss_jordan_solve(v)
        cols.append(sol)
    Phi0[nm] = sp.Matrix.hstack(*cols)
T1_0 = sp.zeros(len(C1), len(C1))
for (a, b, g) in mor1:
    a2, b2 = typemap0[a], typemap0[b]
    g2 = matmul(hmap0[b], matmul(conj0[g], INV[hmap0[a]]))
    key = frozenset(matmul(x, g2) for x in sub[b2])
    m2 = None
    for gg in morph[(a2, b2)]:
        if frozenset(matmul(x, gg) for x in sub[b2]) == key:
            m2 = (a2, b2, gg)
            break
    Pm = Phi0[a]
    for i in range(dim[a]):
        for j in range(dim[m2[0]]):
            T1_0[C1i[(m2, j)], C1i[((a, b, g), i)]] += Pm[j, i]
TK0 = T1_0 * K
X0 = sp.Matrix.hstack(*[K.gauss_jordan_solve(TK0[:, j])[0]
                        for j in range(K.cols)])
Q0 = U * X0 * Uinv
checks["inner_acts_trivially_on_quotient"] = (
    int(Q0[15, 15]) % 3 == 1
    and all(int(Q0[i, 15]) == 0 for i in range(16, 20))
    and (Q0[16:20, 16:20] - sp.eye(4)).is_zero_matrix)

# ---- the registered verdict logic -------------------------------------------
canonically_posed = (checks["det_transport_invariant"]
                     and checks["inner_acts_trivially_on_quotient"]
                     and checks["free_block_involution[oriented-chain]"])
checks["det_Q_canonically_posed"] = canonically_posed

if canonically_posed:
    if det_chain == -1:
        verdict = "BRIDGE BRANCH PASSES: det_Q = -1 (chi <-> chi-bar induced)"
        checks["Q_BRANCH_det_minus1"] = True
    elif det_chain == +1:
        verdict = ("Q-BRANCH REFUTED: det_Q = +1 -- the Clifford centre "
                   "Z[zeta_3] is FIXED (volume element preserved) while the "
                   "Sector-I colour class is INVERTED by the same duality; "
                   "the two 'colour rings' transform OPPOSITELY under the one "
                   "canonical symmetry available")
        checks["Q_BRANCH_det_minus1"] = False
    else:
        verdict = "UNEXPECTED det value"
        checks["Q_BRANCH_det_minus1"] = False
else:
    verdict = ("BLOCKED: canonical free-layer duality anchoring missing")
    checks["Q_BRANCH_det_minus1"] = False
print(f"  [info] VERDICT (Q): {verdict}")

print("=== cert_lattice_clifford_step6_duality_det: STEP 6 (Q) ===")
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
# NOTE: Q_BRANCH_det_minus1 is the registered -1 test, NOT a script-health
# check; the script's health = all checks except the branch verdict.
health = all(v for k, v in checks.items() if k != "Q_BRANCH_det_minus1")
print(f"Q_BRANCH_det_minus1 = {checks['Q_BRANCH_det_minus1']}")
print(f"ALL_CHECKS_PASSED = {health}   (excludes the registered branch bit, "
      "reported separately above)")
raise SystemExit(0 if health else 1)
