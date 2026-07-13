"""the eta suite Step 5 — D* ADJUDICATION (family-level closed forms) and the
D <= 12 BAND RERUN (fresh engine, EXISTS-q, the twist suite stipulation cell
unchanged), under the FROZEN condition list:

  pinned legs (integer layer, T1 Z16, T2, T3, chirality)  [the twist suite inheritance]
  + 15 product conditions P_{mu,mu'}(C) = 0 mod 4          [Route A-even]
  + 5 flat-RP5 conditions K_g(C) = 0 mod 16                [Route A-odd]

All new conditions are total-eta values of explicitly constructed closed
5-manifolds with the structure: necessary, import-free for kills.

FAMILY CLOSED FORMS (registration: witness-only evaluation inadmissible
for kills).  The new conditions on a member depend on y only through
y mod 24 (P: w mod 4 <=> y mod 24; K: y mod 12; T1: y-independent) —
CERTIFIED below.  For a node whose integer-layer solutions form an affine
lattice y0 + Lambda (Lambda entries multiples of 6), the family verdict
is decided on the finite set of classes (y0 + Lambda) mod 24 (a SUPERSET
of the cubic-solution family: kills are a fortiori exact):
  - a (class, decoration) is condition-killed if some frozen condition is
    nonzero on it (constant on the class);
  - structural chirality: decorations forbidden identically on a class
    (conjugate slot pairs with y_i + y_j identically 0 on the class) are
    excluded exactly;
  - if every (class, admissible decoration) is condition-killed: the
    family is KILLED at family level (exact residue argument, no
    witnesses involved);
  - else: witness search inside surviving classes (cubic + full list incl.
    exact chirality); a passing witness = family SURVIVES (informative);
    surviving classes with no witness found = BLOCKED-family (named,
    never REFUTED).

BAND RERUN: fresh engine (this file + lib_anomaly_eta solver; independent of the
the twist suite pipeline code), stage order: su3cube, T3-parity(witten), T2-colour,
congruence, Z16-parity (D even), integer solve, cubic, decoration
decisions with the FULL frozen list.  Hard-abort guards armed: the
canonical winner orbit (1,1,1,1) or the SO(10)-16 being killed aborts the
run (source-conflict escalation).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from itertools import product as ip
import lib_anomaly_eta as L

# ---------------------------------------------------- period certification
ok12, ok24 = True, True
for s in L.shapes_upto(12):
    r0 = L.residue(*s)
    for k in (0, 1, -2):
        y = r0 + 6 * k
        r, r24 = (s[0], s[1], s[2], y), (s[0], s[1], s[2], y + 24)
        r12 = (s[0], s[1], s[2], y + 12)
        for q in (1, 3):
            for gname in L.G_LIST:
                E = L.G_ELEMS[gname]
                if L.K_member(r, q, E) != L.K_member(r12, q, E):
                    ok12 = False
            for (m1, m2) in L.PAIR_LIST:
                mu, mup = L.COCHARS[m1], L.COCHARS[m2]
                if (L.P_member(r, q, mu, mup) % 4
                        != L.P_member(r24, q, mu, mup) % 4):
                    ok24 = False
L.check("period cert: K conditions have y-period 12", ok12)
L.check("period cert: P conditions have y-period 24 (mod 4)", ok24)

# twin-trap convention pin (registered verbatim):
CD_incl = L.W_ANCHOR + L.CDISC_X
co_incl = sum(L.coarse_member(r, 1) for r in CD_incl)
ht_incl = sum(L.ht4_member(r, 1) for r in CD_incl)
co_x = sum(L.coarse_member(r, 1) for r in L.CDISC_X)
ht_x = sum(L.ht4_member(r, 1) for r in L.CDISC_X)
L.check("convention pin: anchor-inclusive coarse 84 = 0, minimal-circle 2;"
        " X-only 54 = 2 and 0 (twin trap honoured)",
        co_incl == 84 and ht_incl % 4 == 2 and co_x == 54
        and co_x % 4 == 2 and ht_x % 4 == 0)

# ------------------------------------------------------- member memo cache
MEMO = {}
def member_vec(r, q):
    a, b, d, y = r
    key = (a, b, d, y % 24, q)
    if key not in MEMO:
        rr = (a, b, d, y % 24 if L.residue(a, b, d) == (y % 24) % 6
              else y)  # keep congruence-consistent representative
        # (y % 24 preserves y mod 6, so rr is always congruent)
        rr = (a, b, d, y % 24)
        P = tuple(L.P_member(rr, q, L.COCHARS[m1], L.COCHARS[m2]) % 4
                  for (m1, m2) in L.PAIR_LIST)
        K = tuple(L.K_member(rr, q, L.G_ELEMS[g]) % 16 for g in L.G_LIST)
        MEMO[key] = (P, K)
    return MEMO[key]

def content_conditions_zero(members, fq):
    n = len(L.PAIR_LIST)
    Ptot = [0] * n
    Ktot = [0] * len(L.G_LIST)
    for r, q in zip(members, fq):
        P, K = member_vec(r, q)
        for i in range(n):
            Ptot[i] = (Ptot[i] + P[i]) % 4
        for i in range(len(Ktot)):
            Ktot[i] = (Ktot[i] + K[i]) % 16
    return all(v == 0 for v in Ptot) and all(v == 0 for v in Ktot)

# ------------------------------------------------------------ the pipeline
TARGETS = tuple(-v for v in L.anomaly_vector(L.W_ANCHOR)[:5]) \
    + ((-L.anomaly_vector(L.W_ANCHOR)[5]) % 2,)
T2_W = sum(L.t2_member(r) for r in L.W_ANCHOR) % 2

def exact_decision(node, ys):
    """Full EXISTS-q decision for the exact content X = node+ys."""
    X = tuple(sorted((node[j][0], node[j][1], node[j][2], ys[j])
                     for j in range(len(node))))
    members = L.W_ANCHOR + X
    av = L.anomaly_vector(members)
    assert all(v == 0 for v in av[:5]) and av[5] % 2 == 0, (X, av)
    full = []
    pinned_alive = False
    for qs in ip((1, 3), repeat=len(X)):
        fq = L.W_ANCHOR_Q + qs
        if not L.chirality_ok(members, fq):
            continue
        if L.t1_total(members, fq) != 0:
            continue
        pinned_alive = True
        if content_conditions_zero(members, fq):
            full.append(qs)
    return X, pinned_alive, full

def process_node(node):
    n = len(node)
    D = sum(L.shape_dim(s) for s in node)
    if sum(L.A3(a, b) * d for (a, b, d) in node) != TARGETS[0]:
        return ("kill-su3cube", None)
    if sum(L.dim3(a, b) * L.twoT2(d) for (a, b, d) in node) % 2 \
            != TARGETS[5] % 2:
        return ("kill-witten", None)
    if (sum(L.twoT3(a, b) * d for (a, b, d) in node) + T2_W) % 2 != 0:
        return ("kill-T2colour", None)
    rows = [[L.twoT3(a, b) * d for (a, b, d) in node],
            [L.dim3(a, b) * L.twoT2(d) for (a, b, d) in node],
            [L.dim3(a, b) * d for (a, b, d) in node]]
    cvec = [TARGETS[1], TARGETS[2], TARGETS[4]]
    res = [L.residue(a, b, d) for (a, b, d) in node]
    for i in range(3):
        if (cvec[i] - sum(rows[i][j] * res[j] for j in range(n))) % 6 != 0:
            return ("kill-congruence", None)
    if D % 2 == 0:
        return ("kill-Z16parity", None)
    cp = [(cvec[i] - sum(rows[i][j] * res[j] for j in range(n))) // 6
          for i in range(3)]
    k0, basis = L.solve_integer(rows, cp)
    if k0 is None:
        return ("kill-linear", None)
    y0 = [res[j] + 6 * k0[j] for j in range(n)]
    dirs = [[6 * v[j] for j in range(n)] for v in basis]
    rank = len(dirs)
    coef = [L.dim3(a, b) * d for (a, b, d) in node]
    # size-reduce y0 against dirs (exact integer steps)
    for _ in range(8):
        moved = False
        for v in dirs:
            vv = sum(x * x for x in v)
            t = round(sum(y0[j] * v[j] for j in range(n)) / vv)
            if t:
                y0 = [y0[j] - t * v[j] for j in range(n)]
                moved = True
        if not moved:
            break
    cub = lambda ys: sum(coef[j] * ys[j] ** 3 for j in range(n))

    if rank == 0:
        if cub(y0) != TARGETS[3]:
            return ("kill-cubic", None)
        X, pa, full = exact_decision(node, tuple(y0))
        if full:
            return ("SURVIVES-FULL", [(X, full)])
        return (("kill-newlayer", [X]) if pa else ("kill-pinnedq", [X]))

    if rank == 1:
        v = dirs[0]
        c0 = cub(y0) - TARGETS[3]
        c1 = sum(3 * coef[j] * y0[j] ** 2 * v[j] for j in range(n))
        c2 = sum(3 * coef[j] * y0[j] * v[j] ** 2 for j in range(n))
        c3 = sum(coef[j] * v[j] ** 3 for j in range(n))
        if not (c0 == c1 == c2 == c3 == 0):
            # exact integer roots via sympy factorization (fast for large
            # coefficients; engine-internal only, no condition change)
            from sympy import Poly, Symbol, Rational
            tsym = Symbol("t")
            pol = Poly(c3 * tsym ** 3 + c2 * tsym ** 2 + c1 * tsym + c0,
                       tsym)
            roots = sorted(int(rt) for rt, mult in pol.ground_roots().items()
                           if rt == int(rt))
            for t in roots:
                assert ((c3 * t + c2) * t + c1) * t + c0 == 0
            if not roots:
                return ("kill-cubic", None)
            results, alive, seenX = [], [], set()
            pinned_any = False
            for t in roots:
                ys = tuple(y0[j] + t * v[j] for j in range(n))
                X, pa, full = exact_decision(node, ys)
                if X in seenX:
                    continue
                seenX.add(X)
                pinned_any = pinned_any or pa
                results.append((X, full))
                if full:
                    alive.append((X, full))
            if alive:
                return ("SURVIVES-FULL", alive)
            return (("kill-newlayer", results) if pinned_any
                    else ("kill-pinnedq", results))
        # cubic identically satisfied on the line: FAMILY (full lattice)
    # FAMILY treatment (rank >= 1, kills valid on the full-lattice superset)
    members_shape = [(node[j][0], node[j][1], node[j][2]) for j in range(n)]
    # slots pinned across the ENTIRE family lattice (all dirs zero there):
    pinned_slot = [all(v[j] == 0 for v in dirs) for j in range(n)]
    # exact anchor-conjugate chirality forcing (the twist suite forced_plus analogue):
    # a pinned slot whose exact member is conjugate to an anchor member
    # admits no q with q + q_anchor = 0 mod 4, for EVERY family member.
    forbidden_q = [set() for _ in range(n)]
    for j in range(n):
        if pinned_slot[j]:
            mj = (node[j][0], node[j][1], node[j][2], y0[j])
            for (ra, qa) in zip(L.W_ANCHOR, L.W_ANCHOR_Q):
                if L.conj(mj) == ra:
                    forbidden_q[j].add((-qa) % 4)
    mem0 = L.W_ANCHOR + tuple((node[j][0], node[j][1], node[j][2], y0[j])
                              for j in range(n))
    decos = []
    for qs in ip((1, 3), repeat=n):
        if any(qs[j] in forbidden_q[j] for j in range(n)):
            continue
        fq = L.W_ANCHOR_Q + qs
        if L.t1_total(mem0, fq) == 0:
            decos.append(qs)
    if not decos:
        return ("kill-fam-T1", None)
    # classes mod 24
    seen, classes = set(), []
    for cvals in ip(range(4), repeat=rank):
        ys = tuple((y0[j] + sum(cvals[i] * dirs[i][j] for i in range(rank)))
                   % 24 for j in range(n))
        if ys not in seen:
            seen.add(ys)
            classes.append((cvals, ys))
    # structural chirality per class: conjugate slot pairs with identically
    # opposite y on the class sublattice (24*dirs moves preserve y mod 24;
    # exact structural pairing requires y_i + y_j == 0 identically):
    conj_pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if (node[i][1], node[i][0], node[i][2]) == node[j]:
                conj_pairs.append((i, j))
    surviving = []
    killed_all = True
    for cvals, ysmod in classes:
        yrep = [y0[j] + sum(cvals[i] * dirs[i][j] for i in range(rank))
                for j in range(n)]
        forced = []
        for (i, j) in conj_pairs:
            if yrep[i] + yrep[j] == 0 and all(v[i] + v[j] == 0 for v in dirs):
                forced.append((i, j))
        for qs in decos:
            fq = L.W_ANCHOR_Q + qs
            if any((qs[i] + qs[j]) % 4 == 0 for (i, j) in forced):
                continue  # structurally chirality-forbidden on the class
            mem = L.W_ANCHOR + tuple((node[j][0], node[j][1], node[j][2],
                                      yrep[j]) for j in range(n))
            if content_conditions_zero(mem, fq):
                killed_all = False
                surviving.append((cvals, qs))
    if killed_all:
        return ("FAMILY-KILLED", (rank, len(classes), len(decos)))
    # witness hunt: enumerate cubic solutions in a box ONCE, then match
    # against the surviving (class, deco) set (4*dirs = 0 mod 24, so class
    # membership is read off ys mod 24).
    surv_by_class = {}
    for (cvals, qs) in surviving:
        ysmod = tuple((y0[j] + sum(cvals[i] * dirs[i][j]
                                   for i in range(rank))) % 24
                      for j in range(n))
        surv_by_class.setdefault(ysmod, []).append(qs)
    B = {1: 60, 2: 16, 3: 8, 4: 5, 5: 4}.get(rank, 3)
    for tt in ip(range(-B, B + 1), repeat=rank):
        ys = tuple(y0[j] + sum(tt[i] * dirs[i][j] for i in range(rank))
                   for j in range(n))
        if cub(ys) != TARGETS[3]:
            continue
        key = tuple(y % 24 for y in ys)
        if key not in surv_by_class:
            continue
        X = tuple((node[j][0], node[j][1], node[j][2], ys[j])
                  for j in range(n))
        members = L.W_ANCHOR + X
        for qs in surv_by_class[key]:
            fq = L.W_ANCHOR_Q + qs
            if not L.chirality_ok(members, fq):
                continue
            if L.t1_total(members, fq) != 0:
                continue
            if content_conditions_zero(members, fq):
                return ("FAMILY-SURVIVES-FULL", (rank, X, qs))
    return ("FAMILY-BLOCKED", (rank, len(surviving)))

# ------------------------------------------------------------- the rerun
def main():
    nodes = L.enumerate_nodes(12)
    L.check("fresh engine: 832 nodes at D <= 12", len(nodes) == 832,
            len(nodes))
    census = {}
    survivors, blocked, famkilled = [], [], []
    for ndi, nd in enumerate(nodes):
        if ndi % 50 == 0:
            print("  ...node %d/832" % ndi, file=sys.stderr, flush=True)
        stage, payload = process_node(nd)
        census[stage] = census.get(stage, 0) + 1
        D = sum(L.shape_dim(s) for s in nd)
        if stage in ("SURVIVES-FULL", "FAMILY-SURVIVES-FULL"):
            survivors.append((D, nd, payload))
        elif stage == "FAMILY-BLOCKED":
            blocked.append((D, nd, payload))
        elif stage == "FAMILY-KILLED":
            famkilled.append((D, nd, payload))
    L.record("stage census", census)
    for (D, nd, p) in survivors:
        L.record("SURVIVOR D=%d" % D, "%s %s" % (nd, p))
    for (D, nd, p) in blocked:
        L.record("BLOCKED-family D=%d" % D, "%s rank=%d residual=%d"
                 % (nd, p[0], p[1]))
    for (D, nd, p) in famkilled:
        L.record("FAMILY-KILLED (closed form) D=%d" % D,
                 "%s rank=%d classes=%d decos=%d" % ((nd,) + p))

    # hard-abort guards:
    w_stage, w_payload = process_node(L.DSTAR_NODES[0][1])
    L.check("HARD-ABORT GUARD: canonical winner orbit (1,1,1,1) SURVIVES the "
            "full frozen list", w_stage == "SURVIVES-FULL"
            and any(set(f) == {(1, 1, 1, 1)} or (1, 1, 1, 1) in f
                    for X, f in w_payload), (w_stage, w_payload))
    cv16 = L.condition_vector(L.GEN16, (1,) * 6)
    L.check("HARD-ABORT GUARD: SO(10)-16 passes everything",
            all(v == 0 for v in cv16.values()))

    # D* family verdicts (named):
    for name, node in L.DSTAR_NODES:
        stage, payload = process_node(node)
        L.record("D* node %s" % name, "%s %s" % (stage, payload))

    # ------------------------------------------------------------- sentences
    minD = min(D for (D, nd, p) in survivors) if survivors else None
    n_surv_11 = [(nd, p) for (D, nd, p) in survivors if D == 11]
    L.check("S-i: min D = 11 with a UNIQUE full-list survivor node",
            minD == 11 and len(survivors) == 1, "survivors: %s" % survivors)
    only = survivors[0]
    L.check("S-i: the unique survivor is the winner node with the canonical "
            "SO(10)-spinor decoration (1,1,1,1) ONLY (exotic orbit dead)",
            only[1] == L.DSTAR_NODES[0][1]
            and [f for X, f in only[2]] == [[(1, 1, 1, 1)]])
    sf_nodes = [nd for name, nd in L.DSTAR_NODES if name in ("fam-sf1",
                                                             "fam-sf2")]
    sf_verdicts = [process_node(nd)[0] for nd in sf_nodes]
    L.check("S-ii: BOTH singlet-free D=11 families are killed at FAMILY level "
            "(exact residue closed form, not witness-only)",
            all(v == "FAMILY-KILLED" for v in sf_verdicts), sf_verdicts)
    L.check("S-iii: the winner's exotic twist orbit (3,3,3,1) is killed "
            "(K_g02 = K_g22 = 8): the SO(10)-spinor twist assignment is the "
            "unique surviving orbit", (1, 1, 1, 1) in only[2][0][1]
            and (3, 3, 3, 1) not in only[2][0][1])
    L.check("no BLOCKED-family residue anywhere in the band", not blocked,
            blocked)
    L.finish()


if __name__ == "__main__":
    main()
