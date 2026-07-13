"""the twist suite Step 6 — HEADLINE two-branch enumeration, D-graded bands to 12,
exact arithmetic, under the Step-4 the lambda3 unit pinned-partial-list cap.

Universe: Irr(G) x {q} decorated multisets (census pinned in Step 1);
anchor W with CANONICAL twist q_W = (1,1) (L-T1 corollary; Xi-orbit
{(1,1)~(3,3)}); quantifier: EXISTS q over the completion's member slots.

Pipeline per shape node (declared order; stages y/q-independent first):
  (a1) su3cube = -1        (integer layer, unchanged)
  (a2) T3 = a c2(U(2)) target 1 mod 2   [= the generation suite witten functional]
  (a3) T2 = a c2(U(3)) target 1 mod 2   [NEW twisted colour leg]
  (a4) L0 congruence feasibility (mod-6 shadow of the linear rows)
  (p)  T1 Z16 parity: D(X) even => dead (L-T2 corollary; full-list valid)
  (b)  exact linear solve on the mod-6 residue lattice (integer layer)
  (c)  cubic U(1)^3 = +30: rank 0 evaluate; rank 1 exact integer roots or
       identically-30 => FAMILY; rank >= 2 => FAMILY
  (q)  decorated decision per exact solution: weakened chirality
       (no (G x Z4)-invariant bilinear) + T1 = 0 mod 16, EXISTS q,
       exhaustive over 2^n; both indicator conventions asserted equal.
  (f)  FAMILY nodes: (f1) uniform T1 kill with pinned-conjugate-to-anchor
       q-forcing (sound superset test; y-independent) — a full-list-valid
       kill; (f2) else bounded witness search (|t_i| <= 4 on the lattice
       parameters) + decorated decision; witness => PINNED-SURVIVOR-FAMILY
       (T4-pending); no witness => recorded honestly (bounded search
       exhausted = BLOCKED-at-node if at/below minimum, never REFUTED).

Survivor grading under the lambda3 unit cap:
  every kill above uses PINNED legs only => valid for the FULL twisted
  list; every survivor is graded: the canonical 16 (winner, uniform-q
  orbit) passes the FULL list by the SO(10)/SU(5) import (Step 4);
  all other survivors are T4-PENDING (named).  The candidate-T4 value
  (recorded, NOT pinned) is reported for every survivor.

Pre-named threats (must be killed by registered conditions, not silenced):
  D=5 twisted mirror W u Wbar — verified to die ONLY via equal-odd-charge
  Z16 addition, both conventions;
  D=11 'Z4-protected mirror' Wbar + {(1,1)_{+-1},(1,1)_{+-2},(1,1)_{+-3}}
  — as written its singlets violate the L0 descent congruence (killed by
  L0 membership); the L0-compatible repair (y = +-6,+-12,+-18) is part of
  the D=11 band and its exact fate is reported.

Controls: Xi-audit extended by q -> 4-q (full flipped rerun, exact
stage-by-stage correspondence).
"""
import os
import sys
from itertools import combinations, product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_anomaly_twist import (dim3, A3, twoT3, twoT2, member_dim, residue, conj,
                     decorated_decision, twisted_process_node,
                     xi_multiset, anomaly_vector, W_ANCHOR, W_ANCHOR_Q,
                     completion_targets, enumerate_nodes, shape_dim,
                     solve_affine_lattice, integer_poly_roots, eps,
                     t1_member, t2_member, t3_member, t4cand_member,
                     chirality_ok, fmt_node, fmt_multiset, check, record,
                     finish)

BAND = 12

# ===================================================================== run
TARGETS = completion_targets(W_ANCHOR)
check("targets equal the registered negatives of W's vector "
      "(-1,-2,+3,+30,0,1)", TARGETS == (-1, -2, 3, 30, 0, 1))

nodes = enumerate_nodes(BAND)
check("shape-node census D<=12 = 832; decorated census 45,754 verified in "
      "Step 1", len(nodes) == 832)

results = {}
census = {}
for nd in nodes:
    stage, payload = twisted_process_node(nd, W_ANCHOR, W_ANCHOR_Q, TARGETS)
    results[nd] = (stage, payload)
    census[stage] = census.get(stage, 0) + 1
record("stage census (declared pipeline order)", census)
raw_stages = {nd: v[0] for nd, v in results.items()}   # pre-reclassification

# ---------------- exact decision of the single bounded-search-exhausted node
# {(1,1),(1,1),(1,2),(1,4),(3bar,1)} at D=11: rank-2 family; the generic
# witness search exhausts.  EXACT decision by reduction to a finite
# factorization (Pell-type), certified below: the family has NO integer
# L0 solutions at all — an integer-layer (cubic) kill, full-list-valid.
QNODE = tuple(sorted([(0, 0, 1), (0, 0, 1), (0, 0, 2), (0, 0, 4),
                      (0, 1, 1)]))
nowit_nodes = [nd for nd, v in results.items()
               if v[0] == "FAMILY-NO-WITNESS"]
check("exactly one node in the whole band needed a beyond-search decision: "
      "{(1,1),(1,1),(1,2),(1,4),(3bar,1)} at D=11",
      nowit_nodes == [QNODE], [fmt_node(n) for n in nowit_nodes])

import sympy as sp
mm = sp.symbols("m", integer=True)
yq = 3 + 6 * mm                    # (0,0;4) member: residue 3 mod 6
yd = 3 - 10 * yq                   # su2sq row: y_d + twoT2(4) y_q = 3
Ssym = 6 - 2 * yd - 4 * yq         # grav: s1+s2 = 6 - 2 y_d - 4 y_q
Csym = 54 - 2 * yd ** 3 - 4 * yq ** 3   # cubic: s1^3+s2^3 = C
# s1+s2 = S, s1^3+s2^3 = C  =>  T^2 = (4C - S^3)/(3S), T = 2 s1 - S
T2 = sp.simplify((4 * Csym - Ssym ** 3) / (3 * Ssym))
check("QNODE algebra: T^2 = 36(81 m^2 + 56 m + 9) exactly (sympy)",
      sp.expand(T2 - 36 * (81 * mm ** 2 + 56 * mm + 9)) == 0, T2)
check("QNODE algebra: S = 48 + 96m never vanishes over the integers "
      "(root m = -1/2 is not integral)",
      sp.expand(Ssym) == 48 + 96 * mm and 48 % 96 != 0
      and sp.solve(sp.Eq(Ssym, 0), mm) == [])
# T = 6V with V^2 = 81 m^2 + 56 m + 9  <=>  (162m+56)^2 - (18V)^2 = 220
lhs = sp.expand((162 * mm + 56) ** 2 - 324 * (81 * mm ** 2 + 56 * mm + 9))
check("QNODE algebra: (162m+56)^2 - 324 V^2 = 220 identically",
      lhs == 220, lhs)
sols_m = set()
for d1 in [d for d in range(-220, 221) if d and 220 % d == 0]:
    d2 = 220 // d1
    if (d1 - d2) % 2:
        continue
    A = (d1 + d2) // 2             # A = 162m + 56
    if (A - 56) % 162 == 0:
        m0 = (A - 56) // 162
        V2 = 81 * m0 ** 2 + 56 * m0 + 9
        r = sp.sqrt(V2)
        if r.is_integer:
            sols_m.add(m0)
check("QNODE: complete integer solution set of the square condition is "
      "m = 0 (finite factorization of 220, all divisor pairs)",
      sols_m == {0}, sols_m)
s_candidates = [(48 + 18) // 2, (48 - 18) // 2]   # m=0: S=48, T=+-18
check("QNODE: at m = 0 the singlet hypercharges would be {33, 15}, both "
      "= 3 mod 6 — violating the L0 descent congruence: the family is "
      "provably EMPTY (no integer L0 solution exists)",
      all(s % 6 == 3 for s in s_candidates), s_candidates)
results[QNODE] = ("kill-c-family-empty", ("pell-certificate",))
record("QNODE reclassified", "kill-c-family-empty — an INTEGER-LAYER kill "
       "(cubic + L0), valid for the full twisted list; the bounded-search "
       "gap is closed exactly, no BLOCKED-at-node from this node")

ALIVE_STAGES = ("SURVIVES-PINNED", "FAMILY-SURVIVES-PINNED",
                "FAMILY-NO-WITNESS")
alive = {nd: v for nd, v in results.items() if v[0] in ALIVE_STAGES}
by_D = {}
for nd, v in alive.items():
    by_D.setdefault(sum(shape_dim(s) for s in nd), []).append((nd, v))

# ------------------------------------------------------- bands below minimum
below = [D for D in by_D if D < 11]
check("HEADLINE: every node with D(X) <= 10 is DEAD under the PINNED legs "
      "alone (kills full-list-valid) — no twist-protected completion at "
      "odd D < 11 survives, branch (ii) does NOT fire; zero "
      "UNDECIDED-below-minimum", not below,
      sorted(below) if below else "D<=10 empty")
check("HEADLINE: min D = 11 — the D=11 band is nonempty (survivors exist) "
      "and D=12 dies wholesale by Z16 parity",
      11 in by_D and 12 not in by_D,
      "D=11 nodes alive: %d" % len(by_D.get(11, [])))

# --------------------------------------------------------------- the winner
WNODE = ((0, 0, 1), (0, 0, 1), (0, 1, 2), (1, 0, 1))
WINNER = tuple(sorted([(0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6),
                       (0, 0, 1, 0)]))
stage, payload = results.get(WNODE, ("?", None))
check("winner node {(1,1),(1,1),(3bar,2),(3,1)} SURVIVES-PINNED",
      stage == "SURVIVES-PINNED", stage)
wsols = payload if stage == "SURVIVES-PINNED" else []
check("winner node has exactly one surviving multiset "
      "X = {(3bar,2)_1,(3,1)_-4,(1,1)_6,(1,1)_0} (registered branch-(i) X)",
      len(wsols) == 1 and wsols[0][0] == WINNER,
      fmt_multiset(wsols[0][0]) if wsols else "none")
orbits = wsols[0][1] if wsols else []
# report the winning twist orbit(s); slots ordered as sorted(X):
# ((0,0,1,0),(0,0,1,6),(0,1,2,1),(1,0,1,-4)) = (nu, e^c, Q, u^c)
CANON = (1, 1, 1, 1)
check("the canonical uniform twist q = (1,1,1,1) is a winning decoration "
      "(SO(10)-spinor assignment; FULL-LIST pass by the Step-4 import)",
      CANON in orbits, orbits)
record("winning twist orbit(s) under the pinned list (slots = "
       "(nu, e^c, Q, u^c); Xi maps each to its global 4-q flip)", orbits)
for qs in orbits:
    t4v = (sum(t4cand_member(r, q) for r, q in
               zip(tuple(W_ANCHOR) + WINNER,
                   tuple(W_ANCHOR_Q) + qs))) % 4
    record("candidate-T4 value on winner orbit %s" % (qs,),
           "%d mod 4" % t4v)

# 16 states, SO(10)-spinor shape; exterior identity SUBTRACTION-FREE
total = tuple(sorted(tuple(W_ANCHOR) + WINNER))
check("W u X = 16 Weyl states (SO(10)-spinor shape)",
      sum(member_dim(r) for r in total) == 16)


def su3_weights_of_irrep(a, b):
    l1, l2, l3 = a + b, b, 0
    wts = []
    for m1 in range(l2, l1 + 1):
        for m2 in range(l3, l2 + 1):
            for k in range(m2, m1 + 1):
                w = (k, m1 + m2 - k, l1 + l2 + l3 - m1 - m2)
                wts.append((w[0] - w[1], w[1] - w[2]))
    return sorted(wts)


def identify_su3(wm):
    wm = sorted(wm)
    for a in range(0, 5):
        for b in range(0, 5):
            if len(wm) == dim3(a, b) and su3_weights_of_irrep(a, b) == wm:
                return (a, b)
    raise ValueError(wm)


E = su3_weights_of_irrep(1, 0)
lam_odd = []
for k in (1, 3, 5):
    for a in range(0, min(k, 3) + 1):
        b = k - a
        if b < 0 or b > 2:
            continue
        if a == 0:
            ab = (0, 0)
        else:
            ws = [(sum(E[i][0] for i in c), sum(E[i][1] for i in c))
                  for c in combinations(range(3), a)]
            ab = identify_su3(ws)
        d2 = 2 if b == 1 else 1
        lam_odd.append((ab[0], ab[1], d2, 2 * a - 3 * b))
lam_odd = tuple(sorted(lam_odd))
check("EXTERIOR IDENTITY, SUBTRACTION-FREE: W u X = Lambda^odd W literally "
      "(the P1 identity sheds its 'minus det W'; det W = (1,1)_0 is the "
      "restored slot)", lam_odd == total,
      "%s vs %s" % (fmt_multiset(lam_odd), fmt_multiset(total)))
check("det W = (0,0;1;y=0) is a member of Lambda^odd W and of W u X",
      (0, 0, 1, 0) in lam_odd and (0, 0, 1, 0) in total)

# ------------------------------------------------------- pre-named threats
# THREAT 1: D=5 twisted mirror W u Wbar
MNODE = ((0, 0, 2), (0, 1, 1))
mstage, mpayload = results[MNODE]
check("THREAT D=5 twisted mirror: node {(1,2),(3bar,1)} is DEAD",
      mstage in ("kill-q-Z16",), mstage)
# verify 'dies ONLY via equal-odd-charge Z16 addition': it passes the
# integer layer exactly (X = Wbar), passes T2/T3 at stage (a), chirality
# FORCES equal q on both conjugate pairs, and the T1 value is then
# 10 or -10 (addition, not cancellation), nonzero mod 16 for both
# conventions.
WBAR = xi_multiset(W_ANCHOR)
avm = anomaly_vector(WBAR)
check("THREAT D=5: X = Wbar passes the entire integer layer "
      "(anomaly vector equals targets)", avm == (-1, -2, 3, 30, 0, 1), avm)
chir_pass = [qs for qs in product((1, 3), repeat=2)
             if chirality_ok(tuple(W_ANCHOR) + WBAR,
                             tuple(W_ANCHOR_Q) + qs)]
check("THREAT D=5: weakened chirality forces EQUAL odd charge on both "
      "mirror pairs (only qs = (1,1) survives chirality against the "
      "canonical anchor)", chir_pass == [(1, 1)], chir_pass)
nus = {conv: sum(t1_member(r, q, conv) for r, q in
                 zip(tuple(W_ANCHOR) + WBAR, (1, 1, 1, 1))) % 16
       for conv in ("A", "B")}
check("THREAT D=5: dies ONLY via equal-odd-charge Z16 ADDITION — "
      "nu = +-10 != 0 mod 16 under both indicator conventions",
      nus["A"] == 10 and nus["B"] == 6 and all(v != 0 for v in nus.values()),
      nus)

# THREAT 2: D=11 'Z4-protected mirror' as written: Wbar + (1,1)_{+-1,+-2,+-3}
bad_singlets = [(0, 0, 1, y) for y in (1, -1, 2, -2, 3, -3)]
viol = [r for r in bad_singlets if r[3] % 6 != residue(0, 0, 1)]
check("THREAT D=11 as written: every singlet (1,1)_{+-1,+-2,+-3} violates "
      "the L0 descent congruence (y != 0 mod 6) — killed by L0 "
      "membership, the mildest registered condition (killed, not "
      "silenced)", len(viol) == 6)
# L0-compatible repair: Wbar + (1,1)_{+-6,+-12,+-18} — its exact fate:
RNODE = tuple(sorted([(0, 0, 1)] * 6 + [(0, 0, 2), (0, 1, 1)]))
rstage, rpayload = results[RNODE]
check("THREAT D=11 (L0-compatible repair): node {(1,1)x6,(1,2),(3bar,1)} "
      "reaches the FAMILY stage and SURVIVES the pinned legs "
      "(witnessed) — its full-list fate is T4-PENDING (B1-named); "
      "the registered conditions do NOT kill it at pinned level",
      rstage == "FAMILY-SURVIVES-PINNED", rstage)
rep = tuple(sorted([(0, 0, 1, 6), (0, 0, 1, -6), (0, 0, 1, 12),
                    (0, 0, 1, -12), (0, 0, 1, 18), (0, 0, 1, -18),
                    (0, 0, 2, 3), (0, 1, 1, -2)]))
rpass = decorated_decision(W_ANCHOR, W_ANCHOR_Q, rep)
t4rep = sum(t4cand_member(r, q) for r, q in
            zip(tuple(W_ANCHOR) + rep,
                tuple(W_ANCHOR_Q) + rpass[0])) % 4 if rpass else None
record("THREAT D=11 repair, exact instance y = (+-6,+-12,+-18): "
       "pinned-passing decorations %d (all-equal-q); candidate-T4 value "
       "%s (0 => even the candidate functional does not kill this "
       "instance)" % (len(rpass), t4rep))

# --------------------------------------------- D=11 survivor census + grading
d11 = sorted(by_D.get(11, []))
record("D=11 survivor nodes (pinned list)", len(d11))
sing_free = []
nowit = []
for nd, (stage, payload) in d11:
    if stage == "SURVIVES-PINNED":
        sols = payload
    elif stage == "FAMILY-SURVIVES-PINNED":
        sols = payload[1]
    else:                                   # FAMILY-NO-WITNESS
        nowit.append(nd)
        print("  node %-46s %-24s (T1-feasible family, bounded witness "
              "search exhausted)" % (fmt_node(nd), stage))
        continue
    has_singlet = all(any((a, b, d) == (0, 0, 1) for (a, b, d, y) in X)
                      for (X, _) in sols)
    t4vals = sorted({sum(t4cand_member(r, q) for r, q in
                         zip(tuple(W_ANCHOR) + X,
                             tuple(W_ANCHOR_Q) + qs)) % 4
                     for (X, qsl) in sols for qs in qsl})
    print("  node %-46s %-24s all-found-solutions-contain-singlet=%s "
          "candidate-T4 values %s" % (fmt_node(nd), stage,
                                      has_singlet, t4vals))
    for (X, qsl) in sols[:2]:
        print("      e.g. X = %s  orbits %s" % (fmt_multiset(X), qsl))
    if not has_singlet:
        sing_free.append(nd)
check("no bounded-search-exhausted node remains anywhere in the band "
      "(every alive node carries an explicit exact witness)",
      not nowit, [fmt_node(nd) for nd in nowit])
check("plurality at the minimum is REAL under the pinned list "
      "(more than one D=11 node survives) — 'uniqueness' is a secondary "
      "claim, plurality recorded, resolution T4-PENDING (B1)",
      len(d11) > 1, len(d11))
check("the 'odd-twist G-singlet is FORCED' sentence is T4-PENDING: at "
      "least one pinned-surviving D=11 node has solutions with NO "
      "G-singlet member (named below) — under the B1 cap the sentence "
      "may NOT be recorded as forced (never a partial layer sold as "
      "forcing)", len(sing_free) >= 1,
      [fmt_node(nd) for nd in sing_free])
record("SAME-NUMBER GUARDS (registered verbatim)",
       "16 = 15+1 is imported and proves nothing about the frame; the "
       "frame's proven 2-layer is mod-2 torsion, invisible at depth 2^4 — "
       "success may NOT be spun as the frame predicting 16; the D=11 "
       "numerical collision with the C-b colour-blind exotic is "
       "meaningless; Witten-mod-2 vs Z16 2-primary conflation forbidden; "
       "no generation counting, no '3 nu_R' — the generation blind spot "
       "stays intact; at G-level 'nu_R' means only 'odd-twist G-singlet' "
       "(indistinguishable from a sterile singlet without the imported "
       "label).")

# ------------------------------------------------------------------ Xi-audit
WBAR_ANCHOR = xi_multiset(W_ANCHOR)
WBAR_Q = (3, 3)
TARG_F = completion_targets(WBAR_ANCHOR)
mismatch = []
for nd in nodes:
    nd_xi = tuple(sorted((b, a, d) for (a, b, d) in nd))
    stage_f, payload_f = twisted_process_node(nd_xi, WBAR_ANCHOR, WBAR_Q, TARG_F)
    stage_o = raw_stages[nd]
    if stage_f != stage_o:
        mismatch.append((fmt_node(nd), stage_o, stage_f))
        continue
    if stage_o == "SURVIVES-PINNED":
        sols_o = {(xi_multiset(X), tuple(sorted(tuple(4 - q for q in qs)
                                                for qs in qsl)))
                  for (X, qsl) in results[nd][1]}
        # note: Xi maps solution X (sorted) to xi_multiset(X); the slot
        # order of qs follows sorted(X), so re-derive instead of permuting:
        sols_f = {(tuple(sorted(X)), tuple(sorted(qsl)))
                  for (X, qsl) in payload_f}
        got = set()
        for (X, qsl) in results[nd][1]:
            Xf = xi_multiset(X)
            pf = decorated_decision(WBAR_ANCHOR, WBAR_Q, Xf)
            got.add((Xf, tuple(sorted(pf))))
        if {(tuple(sorted(X)), tuple(sorted(q))) for (X, q) in payload_f} \
                != got:
            mismatch.append((fmt_node(nd), "solution-set"))
check("Xi-AUDIT (extended by q -> 4-q): full flipped rerun (anchor Wbar, "
      "twist (3,3), negated targets) matches the original stage-by-stage "
      "on all 832 nodes, and flipped survivor sets equal the Xi-images",
      not mismatch, mismatch[:4])

# --------------------------------------------------------- canonical output
out = os.path.join(HERE, "anomaly_twist_step6_nodes.txt")
with open(out, "w") as f:
    f.write("# W2-a Step 6 canonical node table, D <= 12, declared order\n")
    f.write("# node | D | stage | survivors\n")
    for nd in nodes:
        stage, payload = results[nd]
        s = ""
        if stage == "SURVIVES-PINNED":
            s = ";".join("%s%s" % (fmt_multiset(X), list(map(list, qsl)))
                         for (X, qsl) in payload)
        elif stage == "FAMILY-SURVIVES-PINNED":
            s = "rank%d;" % payload[0] + ";".join(
                "%s%s" % (fmt_multiset(X), list(map(list, qsl)))
                for (X, qsl) in payload[1][:3])
        f.write("%s | %d | %s | %s\n"
                % (fmt_node(nd), sum(shape_dim(x) for x in nd), stage, s))
print("canonical node table written: %s" % out)

finish()
