"""the twist suite Step 7 — the stipulation-cell outcome table + disclosure record.

The registration fixes the stipulation cell (per-member q in {1,3};
(G x Z4)-chirality; EXISTS-q quantifier) and states that the original
L-nuR wording ('add the mod-16 condition and rerun the pinned
enumeration') was REJECTED as TREBLY ill-posed, with the cell-outcome
table for the other three cells printed as: (headline unposable / false /
plural).  This step computes the outcome of each unfixed reading exactly,
so the registered three-word table is backed by machine evidence:

  CELL-U (no quantifier fixed = FORALL-q reading)   -> headline UNPOSABLE
  CELL-F ((G)-only chirality, EXISTS q)             -> headline FALSE
  CELL-P (no per-member labels = one GLOBAL q)      -> headline PLURAL
"""
import os
import sys
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_anomaly_twist import (dim3, member_dim, conj, residue, W_ANCHOR, W_ANCHOR_Q,
                     completion_targets, enumerate_nodes, shape_dim,
                     twisted_process_node, t1_member, chirality_ok,
                     fmt_node, fmt_multiset, check, record, finish)

TARGETS = completion_targets(W_ANCHOR)
nodes = enumerate_nodes(12)

# recompute the headline terminal states fresh (independent of step 6)
results = {nd: twisted_process_node(nd, W_ANCHOR, W_ANCHOR_Q, TARGETS)
           for nd in nodes}
alive = [nd for nd, (s, p) in results.items()
         if s in ("SURVIVES-PINNED", "FAMILY-SURVIVES-PINNED",
                  "FAMILY-NO-WITNESS")]

# ---------------------------------------------------------------- CELL-U
# FORALL-q reading: every decoration must pass T1.  Flipping one member's
# q changes nu by 2*dim; so a FORALL-q-consistent completion needs
# 2*dim = 0 mod 16, i.e. dim = 0 mod 8, for EVERY member.  In the band
# every node has a member of dim < 8 not divisible by 8 (indeed every
# node needs a colour member with A3 != 0, of dim 3 or 6 at D <= 12).
flip_inv = [nd for nd in nodes
            if all((2 * dim3(a, b) * d) % 16 == 0 for (a, b, d) in nd)]
# a FORALL-q completion needs every member's dim divisible by 8 (else a
# single q-flip moves nu by 2*dim != 0 mod 16); the only such nodes in
# band are the two dim-8 singletons, and BOTH fail su3cube = -1 (A3 = 0),
# and would fail T1 anyway (nu = 5 + 8k = 5 or 13 mod 16, never 0):
ok_u = all(results[nd][0] == "kill-a-su3cube" and
           (sum(member_dim(m) for m in W_ANCHOR)
            + sum(dim3(a, b) * d for (a, b, d) in nd)) % 8 == 5 % 8
           for nd in flip_inv)
check("CELL-U (FORALL-q): a q-flip-invariant completion needs all member "
      "dims divisible by 8; the only such in-band nodes are %s, both "
      "killed by su3cube (A3 = 0) and with nu = 5 mod 8 regardless — the "
      "admissible set is EMPTY at every D <= 12; the headline question "
      "('the minimal completion') is UNPOSABLE in this cell"
      % [fmt_node(nd) for nd in flip_inv],
      len(flip_inv) == 2 and ok_u, [fmt_node(nd) for nd in flip_inv])

# ---------------------------------------------------------------- CELL-F
# (G)-only chirality, EXISTS q: the generation suite predicate excludes real members and
# all conjugate pairs regardless of q.  (1,1)_0 is real, so the registered
# winner is predicate-excluded A PRIORI.  Moreover the whole D=11 band
# dies exactly:
w_alive = [nd for nd in alive if results[nd][0] == "SURVIVES-PINNED"]
f_alive = [nd for nd in alive if results[nd][0] != "SURVIVES-PINNED"]
# exact-solution nodes: every solution must be G-chiral against W:
ok_exact = True
for nd in w_alive:
    for (X, _) in results[nd][1]:
        total = tuple(W_ANCHOR) + X
        s = set(total)
        if not any(conj(r) in s for r in total):
            ok_exact = False   # a G-chiral survivor would keep the cell alive
check("CELL-F ((G)-chirality, EXISTS q): every exact-solution survivor of "
      "the twisted band fails (G)-chirality (the winner via its REAL "
      "member (1,1)_0)", ok_exact)
# family nodes: each family PINS a member conjugate to an anchor member
# (Ubar or Hbar), so every member of every family is G-chirality-dead:
ok_fam = True
detail = []
for nd in f_alive:
    # recompute the pinned members of the family exactly as the engine does
    from lib_anomaly_twist import (A3, twoT3, twoT2, solve_affine_lattice)
    n = len(nd)
    Amat = [[twoT3(a, b) * d for (a, b, d) in nd],
            [dim3(a, b) * twoT2(d) for (a, b, d) in nd],
            [dim3(a, b) * d for (a, b, d) in nd]]
    cvec = [TARGETS[1], TARGETS[2], TARGETS[4]]
    r = [residue(a, b, d) for (a, b, d) in nd]
    cp = [(cvec[i] - sum(Amat[i][j] * r[j] for j in range(n))) // 6
          for i in range(3)]
    k0, basis = solve_affine_lattice(Amat, cp)
    y0 = [r[j] + 6 * k0[j] for j in range(n)]
    dirs = [[6 * v[j] for j in range(n)] for v in basis]
    pinned = [(nd[j][0], nd[j][1], nd[j][2], y0[j]) for j in range(n)
              if all(v[j] == 0 for v in dirs)]
    hit = [m for m in pinned if conj(m) in set(W_ANCHOR)]
    detail.append((fmt_node(nd), [fmt_multiset([m])[1:-1] for m in hit]))
    if not hit:
        ok_fam = False
check("CELL-F: every surviving FAMILY pins a member conjugate to an anchor "
      "member (Ubar or Hbar), so ALL its members are (G)-chirality-dead "
      "uniformly in y — the D=11 band is EXACTLY EMPTY in this cell; "
      "min > 12 in-band; the headline (min D = 11, that winner) is FALSE",
      ok_fam, detail)

# ---------------------------------------------------------------- CELL-P
# no per-member labels (one GLOBAL q for all matter): all bilinears carry
# Z4-charge 2q = 2 mod 4, so the chirality predicate never binds; T1 is
# +-(5 + D) mod 16, which vanishes iff D = 11 mod 16 — EVERY node with an
# exact integer-layer solution at D = 11 is then a minimal completion:
plural = [nd for nd in alive
          if results[nd][0] in ("SURVIVES-PINNED", "FAMILY-SURVIVES-PINNED")]
glob_ok = all(
    sum(t1_member(rr, 1) for rr in tuple(W_ANCHOR) + X) % 16 == 0
    for nd in plural
    for (X, _) in (results[nd][1] if results[nd][0] == "SURVIVES-PINNED"
                   else results[nd][1][1]))
check("CELL-P (one global q): the uniform decoration passes T1 on every "
      "integer-layer solution at D = 11 and the predicate never binds — "
      "%d distinct nodes (several = infinite y-families) tie at the "
      "minimum: the headline uniqueness is PLURAL (degenerate cell)"
      % len(plural), glob_ok and len(plural) >= 7, len(plural))

record("CELL-OUTCOME TABLE (registered parenthetical, now with computed "
       "content)",
       "chosen cell (per-member q in {1,3}; (G x Z4)-bilinear predicate; "
       "EXISTS q) = the executed headline; FORALL-q reading = UNPOSABLE "
       "(empty admissible set); (G)-chirality reading = FALSE (winner "
       "predicate-excluded; in-band empty); global-q reading = PLURAL "
       "(all D=11 integer-layer solutions tie).  The original L-nuR "
       "wording was trebly ill-posed exactly because it fixed none of "
       "the three stipulations.")

record("DISCLOSURE (registered verbatim)",
       "mod-16-forces-nu_R is published textbook material "
       "(Garcia-Etxebarria-Montero 2018; Hsieh; Tachikawa-Yonekura; "
       "Davighi et al) — ZERO prediction credit; the only novel content "
       "is universe-wide minimal-uniqueness inside the frame's Irr(G) "
       "(the literature fixes SM content and checks consistency; it does "
       "not run the minimization).")

finish()
