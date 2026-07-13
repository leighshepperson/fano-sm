"""
the twist suite twin -- T3: the pinned-partial-list enumeration engine (fresh code).

Pinned condition list exactly as registered:
  L0 (descent congruence, built into the y-lattice)
  + five integer layers ([SU(3)]^3, [SU(3)]^2U(1), [SU(2)]^2U(1), U(1)^3, grav^2U(1))
  + Z16 leg  (eta(PD(a)); indicator +1 per Weyl state q=1, -1 per q=3)
  + two Z2 legs (a c2(U(3)) and a c2(U(2)); fresh transcription WW 1910.14668 Table 16)
  + weak/twisted chirality: no (G x Z4)-invariant bilinear
  [Z4 leg c1(U(3))^2 eta' EXCLUDED as BLOCKED -- per registration]

Anchor W carries the canonical twist q_W in {(1,1),(3,3)} (X = 5(B-L)-4Y = 1
mod 4 on both members; Xi-image (3,3)); existential over the orbit.

Verified here:
  (T0) twist-trivial control reproduces the generation suite (min D = 10, unique winner, y=(1,-4,6));
  (K)  every decorated node at D <= 10 is killed by pinned legs (no UNDECIDED);
  (M)  min D = 11; registered winner passes with the canonical twist;
  (F)  all infinite families at D <= 10 closed with recorded reasons;
  (FK) convention forks (eta indicator flip; free-anchor reading).
"""
import sys
from itertools import product
from collections import Counter, defaultdict
from sympy import symbols, expand, Integer, divisors
from lib_anomaly_twist_twin import (W_LABS, U_LAB, H_LAB, UBAR_LAB, HBAR_LAB, X_P1, X_W2A,
                          shapes_upto, dim3, multisets_upto, member_dim,
                          congr_residue, conj_label, is_real_label,
                          f_su3cube, f_u1cube, f_z2_colour, f_z2_weak, f_z16,
                          solve_linear_layer, weak_chirality_ok,
                          strong_chirality_ok, leg_vector, A3, T3x2, T2x2)

PASS, FAIL = 0, 0
def check(name, cond):
    global PASS, FAIL
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}")
    if cond: PASS += 1
    else: FAIL += 1

# ---------------------------------------------------------------- helpers
def int_roots(coeffs):
    """integer roots of sum coeffs[k] t^k (ascending ints); None if identically 0."""
    cs = list(coeffs)
    while cs and cs[-1] == 0:
        cs.pop()
    if not cs:
        return None
    roots = set()
    m = 0
    while cs and cs[0] == 0:
        cs.pop(0); m += 1
    if m > 0:
        roots.add(0)
    if cs:
        for d in divisors(abs(cs[0])):
            for r in (d, -d):
                if sum(c * r ** k for k, c in enumerate(cs)) == 0:
                    roots.add(r)
    return sorted(roots)

def cubic_value(shape_list, yvec):
    return sum(f_u1cube((a, b, d2, y)) for (a, b, d2), y in zip(shape_list, yvec))

BOX_BY_RANK = {1: 8, 2: 8, 3: 5, 4: 3, 5: 2, 6: 2}

def node_cubic_data(shape_list, lat):
    """Decoration-independent solution structure of (linear lattice + cubic).
    Returns one of:
      ('infeasible',)
      ('points', [yvec,...])                 - complete finite list
      ('ident', y0, basis)                   - cubic identically satisfied on lattice
      ('box', [yvec,...], y0, basis)         - rank>=2, non-ident: INEXHAUSTIVE box list
    """
    feas, y0, basis = lat
    if not feas:
        return ('infeasible',)
    r = len(basis)
    n = len(shape_list)
    if r == 0:
        return ('points', [tuple(y0)] if cubic_value(shape_list, y0) == 30 else [])
    if r == 1:
        c = [ -30, 0, 0, 0 ]
        for i, (a, b, d2) in enumerate(shape_list):
            dd = dim3(a, b) * d2
            y_, b_ = y0[i], basis[0][i]
            c[0] += dd * y_ ** 3
            c[1] += dd * 3 * y_ ** 2 * b_
            c[2] += dd * 3 * y_ * b_ ** 2
            c[3] += dd * b_ ** 3
        roots = int_roots(c)
        if roots is None:
            return ('ident', y0, basis)
        pts = [tuple(y0[i] + basis[0][i] * t for i in range(n)) for t in roots]
        return ('points', pts)
    # rank >= 2: symbolic identity test
    ts = symbols('t0:%d' % r, integer=True)
    expr = Integer(-30)
    for i, (a, b, d2) in enumerate(shape_list):
        yi = Integer(y0[i])
        for k in range(r):
            yi = yi + Integer(basis[k][i]) * ts[k]
        expr = expr + Integer(dim3(a, b) * d2) * yi ** 3
    if expand(expr) == 0:
        return ('ident', y0, basis)
    B = BOX_BY_RANK.get(r, 2)
    pts = []
    for tvals in product(range(-B, B + 1), repeat=r):
        yvec = tuple(y0[i] + sum(basis[k][i] * tvals[k] for k in range(r))
                     for i in range(n))
        if cubic_value(shape_list, yvec) == 30:
            pts.append(yvec)
            if len(pts) >= 400:
                break
    return ('box', pts, y0, basis)

def anchor_members(anchor):
    return [(U_LAB, anchor[0]), (H_LAB, anchor[1])]

def full_members(shape_list, yvec, qvec, anchor):
    mem = anchor_members(anchor)
    for (a, b, d2), y, q in zip(shape_list, yvec, qvec):
        mem.append(((a, b, d2, y), q))
    return mem

def z16_total(shape_list, qvec, anchor, conv=+1):
    tot = sum(f_z16(m, qa, conv) for m, qa in zip(W_LABS, anchor))
    for (a, b, d2), q in zip(shape_list, qvec):
        tot += f_z16((a, b, d2, 0), q, conv)
    return tot

def node_static(shape_list):
    a3 = sum(d2 * A3(a, b) for (a, b, d2) in shape_list)
    z2c = (1 + sum((d2 * T3x2(a, b)) for (a, b, d2) in shape_list)) % 2
    z2w = (1 + sum((dim3(a, b) * T2x2(d2)) for (a, b, d2) in shape_list)) % 2
    return a3, z2c, z2w

def family_decide(shape_list, y0, basis, qvec, anchor, chir):
    """Cubic identically satisfied on rank-r lattice: kill or exhibit witness."""
    n, r = len(shape_list), len(basis)
    # identically-active forbidden bilinears (q-clash on identically-pinned pairs)
    for i in range(n):
        if all(basis[k][i] == 0 for k in range(r)):
            lab_i = shape_list[i] + (y0[i],)
            for wlab, wq in zip(W_LABS, anchor):
                if lab_i == conj_label(wlab) and (qvec[i] + wq) % 4 == 0:
                    return ('kill:chirality', 'family: pinned W-conjugate q-clash')
    for i in range(n):
        for j in range(i + 1, n):
            if (shape_list[j][0], shape_list[j][1], shape_list[j][2]) == \
               (shape_list[i][1], shape_list[i][0], shape_list[i][2]):
                if y0[i] + y0[j] == 0 and \
                   all(basis[k][i] + basis[k][j] == 0 for k in range(r)):
                    if (qvec[i] + qvec[j]) % 4 == 0:
                        return ('kill:chirality', 'family: identically-conjugate pair q-clash')
    B = BOX_BY_RANK.get(r, 2)
    for box in range(0, B + 1):
        for tvals in product(range(-box, box + 1), repeat=r):
            yvec = [y0[i] + sum(basis[k][i] * tvals[k] for k in range(r))
                    for i in range(n)]
            if chir(full_members(shape_list, yvec, qvec, anchor)):
                return ('family', tuple(yvec))
    return ('undecided', 'identically-satisfied cubic; no chirality witness in box')

def pinned_prekill(shape_list, qvec, anchor, lat, weak=True):
    """the generation suite stage (b'): chirality kills on PINNED lattice coordinates, applied
    BEFORE any cubic work or UNDECIDED marking. A coordinate is pinned iff all
    basis vectors vanish there; its value is constant across the whole affine
    lattice, so a forbidden bilinear on pinned members kills the entire node.
    Returns a kill reason string or None."""
    feas, y0, basis = lat
    if not feas:
        return None
    n, r = len(shape_list), len(basis)
    pinned = [i for i in range(n) if all(basis[k][i] == 0 for k in range(r))]
    labs = {i: shape_list[i] + (y0[i],) for i in pinned}
    for i in pinned:
        for wlab, wq in zip(W_LABS, anchor):
            if labs[i] == conj_label(wlab):
                if not weak:
                    return "pinned W-conjugate %s (strong kill)" % (labs[i],)
                if (qvec[i] + wq) % 4 == 0:
                    return "pinned W-conjugate %s q-clash (q=%d vs anchor %d)" % \
                        (labs[i], qvec[i], wq)
        if not weak and is_real_label(labs[i]):
            return "pinned real member %s (strong kill)" % (labs[i],)
    for ii, i in enumerate(pinned):
        for j in pinned[ii + 1:]:
            if labs[j] == conj_label(labs[i]):
                if not weak:
                    return "pinned conjugate pair %s,%s (strong kill)" % (labs[i], labs[j])
                if (qvec[i] + qvec[j]) % 4 == 0:
                    return "pinned conjugate pair %s,%s q-clash" % (labs[i], labs[j])
    return None

def decide(shape_list, qvec, anchor, static, cdata, lat, conv=+1, torsion_on=True,
           weak=True):
    a3, z2c, z2w = static
    if a3 != -1:
        return ('kill:A3', a3)
    if torsion_on:
        if z2c != 0:
            return ('kill:Z2colour', z2c)
        if z2w != 0:
            return ('kill:Z2weak', z2w)
        nu = z16_total(shape_list, qvec, anchor, conv)
        if nu % 16 != 0:
            return ('kill:Z16', nu)
    chir = (weak_chirality_ok if weak
            else (lambda mem: strong_chirality_ok([m for m, q in mem])))
    kind = cdata[0]
    if kind == 'infeasible':
        return ('kill:linear', None)
    pk = pinned_prekill(shape_list, qvec, anchor, lat, weak=weak)
    if pk is not None:
        return ('kill:chirality', "b': " + pk)
    if kind == 'points':
        pts = cdata[1]
        if not pts:
            return ('kill:cubic', 'no lattice point on the cubic')
        sols = [yv for yv in pts
                if chir(full_members(shape_list, yv, qvec, anchor))]
        if sols:
            return ('survivor', sols)
        return ('kill:chirality', 'all %d cubic points fail' % len(pts))
    if kind == 'ident':
        return family_decide(shape_list, cdata[1], cdata[2], qvec, anchor, chir)
    if kind == 'box':
        pts = cdata[1]
        sols = [yv for yv in pts
                if chir(full_members(shape_list, yv, qvec, anchor))]
        if sols:
            return ('survivor', sols)
        return ('undecided', 'rank>=2 non-ident cubic; no witness in box (INEXHAUSTIVE)')
    raise RuntimeError(kind)

def canon_decorated(shape_list, qvec):
    return tuple(sorted(zip(shape_list, qvec)))

RANKV = {'survivor': 3, 'family': 2, 'undecided': 1}

def run_sweep(maxD, anchors=((1, 1), (3, 3)), conv=+1, torsion_on=True, weak=True):
    shapes = shapes_upto(maxD)
    nodes = multisets_upto(shapes, lambda s: dim3(s[0], s[1]) * s[2], maxD)
    stats = defaultdict(Counter)
    survivors = defaultdict(list)
    families = defaultdict(list)
    undecided = defaultdict(list)
    seen = set()
    lat_cache, cub_cache, static_cache = {}, {}, {}
    for node in nodes:
        D = sum(dim3(a, b) * d2 for (a, b, d2) in node)
        sl = list(node)
        if node not in static_cache:
            static_cache[node] = node_static(sl)
            lat_cache[node] = solve_linear_layer(sl)
            # only pay for cubic data if the node can matter
            if static_cache[node][0] == -1:
                cub_cache[node] = node_cubic_data(sl, lat_cache[node])
            else:
                cub_cache[node] = ('kill-early',)
        static, cdata = static_cache[node], cub_cache[node]
        for qvec in product((1, 3), repeat=len(node)):
            key = canon_decorated(sl, qvec)
            if key in seen:
                continue
            seen.add(key)
            best = None
            for anchor in anchors:
                if cdata == ('kill-early',):
                    v, dd = ('kill:A3', static[0])
                else:
                    v, dd = decide(sl, qvec, anchor, static, cdata,
                                   lat_cache[node], conv=conv,
                                   torsion_on=torsion_on, weak=weak)
                if best is None or RANKV.get(v, 0) > RANKV.get(best[0], 0):
                    best = (v, dd, anchor)
                if RANKV.get(v, 0) == 3:
                    break
            v, dd, anchor = best
            stats[D][v] += 1
            if v == 'survivor':
                survivors[D].append((node, qvec, anchor, dd))
            elif v == 'family':
                families[D].append((node, qvec, anchor, dd))
            elif v == 'undecided':
                undecided[D].append((node, qvec, anchor, dd))
    return stats, survivors, families, undecided

def surviving_multisets(surv_list):
    out = set()
    for node, qvec, anchor, dd in surv_list:
        sols = dd if isinstance(dd, list) else [dd]
        for yv in sols:
            out.add(tuple(sorted((a, b, d2, y) for (a, b, d2), y in zip(node, yv))))
    return out

# =========================================================================
if __name__ == '__main__':
    print("== C-T0 twist-trivial control: strong chirality, integer layers only ==")
    stats0, surv0, fam0, und0 = run_sweep(10, anchors=((1, 1),), torsion_on=False,
                                          weak=False)
    n_below = sum(len(surv0[D]) for D in range(1, 10))
    check("C-T0: zero survivors at D <= 9", n_below == 0)
    check("C-T0: zero families/undecided at D <= 10",
          all(not fam0[D] and not und0[D] for D in range(1, 11)))
    uniq0 = surviving_multisets(surv0[10])
    print("   D=10 distinct surviving multisets:", uniq0)
    check("C-T0: unique D=10 winner = P1's X = {(3bar,2)_1,(3,1)_-4,(1,1)_6}",
          uniq0 == {tuple(sorted(X_P1))})

    print()
    print("== MAIN SWEEP: pinned partial list, canonical anchor orbit, D <= 11 ==")
    stats, surv, fam, und = run_sweep(11)
    for D in sorted(stats):
        print("   D=%2d: %s" % (D, dict(stats[D])))
    kill_ok = all(not surv[D] and not fam[D] and not und[D] for D in range(1, 11))
    check("HEADLINE KILL: zero survivors, zero families, zero UNDECIDED at D <= 10",
          kill_ok)
    for D in range(1, 11):
        for tag, coll in (('survivor', surv), ('family', fam), ('undecided', und)):
            for item in coll[D]:
                print("   !! D=%d %s: %s" % (D, tag, item))

    print()
    print("== D = 11 landscape (plurality allowed; uniqueness = the BLOCKED Z4 question) ==")
    win_key = tuple(sorted(X_W2A))
    d11 = surviving_multisets(surv[11])
    print("   distinct D=11 surviving finite multisets: %d" % len(d11))
    for ms in sorted(d11):
        print("      ", ms)
    print("   D=11 families: %d" % len(fam[11]))
    fam_nodes = sorted({f[0] for f in fam[11]})
    for fn in fam_nodes:
        exs = [f for f in fam[11] if f[0] == fn][0]
        print("      family node:", fn, " e.g. q:", exs[1], "anchor:", exs[2],
              "witness y:", exs[3])
    print("   D=11 undecided: %d" % len(und[11]))
    for node, qvec, anchor, dd in und[11][:10]:
        print("      undecided:", node, "q:", qvec, dd)
    winner_decs = []
    for node, qvec, anchor, dd in surv[11]:
        sols = dd if isinstance(dd, list) else [dd]
        for yv in sols:
            ms = tuple(sorted((a, b, d2, y) for (a, b, d2), y in zip(node, yv)))
            if ms == win_key:
                winner_decs.append((tuple(sorted(zip([s for s in node], qvec))), anchor))
    check("WINNER: registered X = P1 generation + restored (1,1)_0 slot survives at D=11",
          win_key in d11)
    print("   winner-passing decorations:")
    canon_seen = False
    for decq, a in sorted(set(winner_decs)):
        allq = [q for s, q in decq]
        print("      anchor", a, "q per member:", decq)
        if (a == (1, 1) and all(q == 1 for q in allq)) or \
           (a == (3, 3) and all(q == 3 for q in allq)):
            canon_seen = True
    check("WINNER passes with the CANONICAL twist orbit (all q=1 / Xi-image all q=3)",
          canon_seen)
    check("HEADLINE: min D = 11 under the pinned partial list",
          kill_ok and win_key in d11)

    print()
    print("== convention forks ==")
    statsF, survF, famF, undF = run_sweep(11, conv=-1)
    killF = all(not survF[D] and not famF[D] and not undF[D] for D in range(1, 11))
    check("fork(eta indicator flipped): identical kill at D <= 10", killF)
    check("fork(eta indicator flipped): same D=11 finite survivor multisets",
          surviving_multisets(survF[11]) == d11)
    statsA, survA, famA, undA = run_sweep(10, anchors=((1, 1), (3, 3), (1, 3), (3, 1)))
    leak = [(D, (survA[D] + famA[D])) for D in range(1, 11) if survA[D] or famA[D]]
    if leak:
        Dmin = min(D for D, _ in leak)
        ex = [x for D, xs in leak if D == Dmin for x in xs][0]
        print("   free-anchor leak at D=%d: node %s q=%s anchor=%s" %
              (Dmin, ex[0], ex[1], ex[2]))
    check("fork(anchor): FREE-anchor (q_U != q_H) reading admits D <= 10 "
          "survivors/families -- canonical-anchor stipulation is load-bearing", bool(leak))

    print()
    print("T3 RESULT: %d passed, %d failed" % (PASS, FAIL))
    if FAIL:
        sys.exit(1)
    print("T3_ALL_PASSED")
