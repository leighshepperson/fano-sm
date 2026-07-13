#!/usr/bin/env python3
"""the morphism suite shared exact machinery (fresh code; no import of the generation suite/paper cert code).

Everything integer/Fraction exact. SU(5) irreps are Dynkin strings
(a1,a2,a3,a4); the corresponding GL(5) partition is
f = (a1+a2+a3+a4, a2+a3+a4, a3+a4, a4, 0)  (f5 = 0 normalisation; the
6Y direction diag(2,2,2,-3,-3) is traceless so all block labels are
normalisation-independent).

SM labels are the generation suite's (a, b, d2, y): SU(3) Dynkin (a,b) with 3 = (1,0),
SU(2) dimension d2, integer y = 6Y.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb

# ---------------------------------------------------------------- Weyl dims

def dim_su5(a):
    """Weyl dimension formula for A4: product over 1<=i<=j<=4 of
    (a_i+...+a_j + (j-i+1)) / (j-i+1)."""
    num, den = 1, 1
    for i in range(4):
        for j in range(i, 4):
            num *= sum(a[i:j + 1]) + (j - i + 1)
            den *= (j - i + 1)
    assert num % den == 0
    return num // den


def dim_su3(ab):
    a, b = ab
    return (a + 1) * (b + 1) * (a + b + 2) // 2


def conj_su5(a):
    return tuple(reversed(tuple(a)))


def partition_from_dynkin(a):
    a1, a2, a3, a4 = a
    return (a1 + a2 + a3 + a4, a2 + a3 + a4, a3 + a4, a4, 0)


def dynkin_from_partition(f):
    return tuple(f[i] - f[i + 1] for i in range(len(f) - 1))


# ------------------------------------------------- Gelfand-Tsetlin weights

def _interlacing_rows(top):
    """All rows g (len = len(top)-1) with top[i] >= g[i] >= top[i+1]."""
    if len(top) == 1:
        yield ()
        return
    ranges = [range(top[i + 1], top[i] + 1) for i in range(len(top) - 1)]

    def rec(i, cur):
        if i == len(ranges):
            yield tuple(cur)
            return
        for v in ranges[i]:
            if not cur or cur[-1] >= v:
                yield from rec(i + 1, cur + [v])
    yield from rec(0, [])


def gt_weights(f):
    """Weight multiset (list, with repetition) of the GL(n) irrep with
    partition f: weights m = (m1..mn), m_k = |row_k| - |row_{k-1}| where
    row_n = f down to row_1."""
    n = len(f)
    results = []

    def rec(row, acc_sums):
        if len(row) == 1:
            sums = acc_sums + [row[0]]
            # sums[k] = |row_{n-k}| for k=0.. ; reconstruct weights
            totals = list(reversed(sums))  # |row_1|, |row_2|, ..., |row_n|
            w = [totals[0]] + [totals[k] - totals[k - 1]
                               for k in range(1, n)]
            results.append(tuple(w))
            return
        for g in _interlacing_rows(row):
            rec(list(g), acc_sums + [sum(row)])
    rec(list(f), [])
    return results


@lru_cache(maxsize=None)
def weights_su5(a):
    ws = gt_weights(partition_from_dynkin(a))
    assert len(ws) == dim_su5(a), (a, len(ws))
    return tuple(ws)


# ------------------------------------------------------- cubic anomaly A(R)

CUBE_DIRS = ((1, 1, 1, 1, -4), (2, 2, 2, -3, -3), (3, 1, 1, -2, -3))


def _cube_sum(weights, T):
    return sum((sum(m * t for m, t in zip(w, T))) ** 3 for w in weights)


@lru_cache(maxsize=None)
def anomaly_weight_route(a, dir_index=0):
    T = CUBE_DIRS[dir_index]
    denom = _cube_sum(weights_su5((1, 0, 0, 0)), T)
    assert denom != 0
    num = _cube_sum(weights_su5(a), T)
    q = Fraction(num, denom)
    assert q.denominator == 1, (a, T, q)
    return int(q)


@lru_cache(maxsize=None)
def anomaly_okubo(a):
    """Okubo closed form: A(R) = dim(R) * S3(R) / (dim(5) * S3(5)),
    S3 = sum_i sigma_i^3, sigma_i = f_i - |f|/5 + 3 - i (i = 1..5)."""
    f = partition_from_dynkin(a)
    fbar = Fraction(sum(f), 5)
    s3 = sum((Fraction(fi) - fbar + 3 - i) ** 3
             for i, fi in enumerate(f, start=1))
    f0 = partition_from_dynkin((1, 0, 0, 0))
    fbar0 = Fraction(sum(f0), 5)
    s30 = sum((Fraction(fi) - fbar0 + 3 - i) ** 3
              for i, fi in enumerate(f0, start=1))
    q = Fraction(dim_su5(a)) * s3 / (Fraction(5) * s30)
    assert q.denominator == 1, (a, q)
    return int(q)


def anomaly(a):
    """Certified anomaly: all three weight directions and Okubo must agree."""
    vals = {anomaly_weight_route(a, i) for i in range(3)}
    vals.add(anomaly_okubo(a))
    assert len(vals) == 1, (a, vals)
    return vals.pop()


# ------------------------------------------------ GL(n) tensor decomposition

@lru_cache(maxsize=None)
def _char_counter(f):
    from collections import Counter
    return Counter(gt_weights(f))


def decompose_gl(weight_counter, n):
    """Decompose a GL(n) weight multiset (Counter of n-tuples, all
    entries nonnegative) into partitions. Returns dict partition -> mult.
    Self-certifying: exact roundtrip enforced by construction (loop ends
    only when the counter is empty; multiplicities must stay >= 0)."""
    from collections import Counter
    rem = Counter(weight_counter)
    out = {}
    while rem:
        hw = max(w for w, c in rem.items() if c > 0)
        assert all(hw[i] >= hw[i + 1] for i in range(n - 1)), (
            "lex-max weight not dominant", hw)
        mult = rem[hw]
        assert mult > 0
        ch = _char_counter(tuple(hw))
        for w, c in ch.items():
            rem[w] -= c * mult
            assert rem[w] >= 0, ("negative multiplicity", hw, w)
            if rem[w] == 0:
                del rem[w]
        out[tuple(hw)] = out.get(tuple(hw), 0) + mult
    return out


def tensor_su5(a, b):
    """Decompose the tensor product of two SU(5) irreps (Dynkin labels).
    Returns dict dynkin -> mult, plus an exact dimension assert."""
    from collections import Counter
    wa, wb = weights_su5(a), weights_su5(b)
    prod = Counter()
    for x in wa:
        for y in wb:
            prod[tuple(p + q for p, q in zip(x, y))] += 1
    parts = decompose_gl(prod, 5)
    out = {}
    for f, m in parts.items():
        d = dynkin_from_partition(f)
        out[d] = out.get(d, 0) + m
    assert sum(dim_su5(d) * m for d, m in out.items()) == \
        dim_su5(a) * dim_su5(b)
    return out


# --------------------------------------------------- restriction to the generation suite SM

def _decompose_gl3xgl2(weight_counter):
    """Decompose a GL(3)xGL(2) weight multiset (Counter of (w3, w2) pairs of
    tuples) into pairs of partitions. Lex-max on the concatenated weight is a
    highest weight of a component (lex refines dominance factorwise)."""
    from collections import Counter
    rem = Counter(weight_counter)
    out = {}
    while rem:
        hw = max(rem)  # lex on ((m1,m2,m3),(m4,m5))
        w3, w2 = hw
        assert w3[0] >= w3[1] >= w3[2] and w2[0] >= w2[1], (
            "lex-max not dominant", hw)
        mult = rem[hw]
        assert mult > 0
        ch3 = _char_counter(tuple(w3))
        ch2 = _char_counter(tuple(w2))
        for x3, c3 in ch3.items():
            for x2, c2 in ch2.items():
                key = (x3, x2)
                rem[key] -= c3 * c2 * mult
                assert rem[key] >= 0, ("negative multiplicity", hw, key)
                if rem[key] == 0:
                    del rem[key]
        out[hw] = out.get(hw, 0) + mult
    return out


def restrict_weights_to_sm(weights):
    """Restrict a GL(5) weight multiset along the pinned block embedding
    (6Y = diag(2,2,2,-3,-3)) and decompose into the generation suite labels (a,b,d2,y).
    Returns dict label -> mult."""
    from collections import Counter
    by_y = {}
    for w in weights:
        y = 2 * (w[0] + w[1] + w[2]) - 3 * (w[3] + w[4])
        by_y.setdefault(y, Counter())[((w[0], w[1], w[2]),
                                       (w[3], w[4]))] += 1
    out = {}
    for y, cnt in sorted(by_y.items()):
        parts = _decompose_gl3xgl2(cnt)
        for (p3, p2), m in parts.items():
            a, b = p3[0] - p3[1], p3[1] - p3[2]
            d2 = p2[0] - p2[1] + 1
            lab = (a, b, d2, y)
            out[lab] = out.get(lab, 0) + m
    return out


@lru_cache(maxsize=None)
def restrict_su5(a):
    out = restrict_weights_to_sm(weights_su5(a))
    assert sum(dim_sm(l) * m for l, m in out.items()) == dim_su5(a)
    return tuple(sorted(out.items()))


# ------------------------------------------------------------- SM label ops

def dim_sm(lab):
    a, b, d2, y = lab
    return dim_su3((a, b)) * d2


def conj_sm(lab):
    a, b, d2, y = lab
    return (b, a, d2, -y)


def descent_congruence_ok(lab):
    """the generation suite L0: y = 2t - 3p~ (mod 6), t = triality (a-b mod 3),
    p~ = SU(2)-parity (d2+1 mod 2)."""
    a, b, d2, y = lab
    t = (a - b) % 3
    pt = (d2 + 1) % 2
    return (y - (2 * t - 3 * pt)) % 6 == 0


def totally_chiral_sm(labels):
    """the generation suite predicate on a list of SM labels (with repetition): no member
    self-conjugate, no conjugate pair among members."""
    for l in labels:
        if conj_sm(l) == l:
            return False
    lset = set(labels)
    for l in lset:
        if conj_sm(l) in lset and conj_sm(l) != l:
            return False
    return True


def totally_chiral_su5(labels):
    for l in labels:
        if conj_su5(l) == l:
            return False
    lset = set(labels)
    for l in lset:
        if conj_su5(l) in lset and conj_su5(l) != l:
            return False
    return True


# -------------------------------------------------------- SU(3) dictionary

def a3_int(ab):
    """Integer SU(3) cubic anomaly, closed form
    A(a,b) = dim * (a-b)(a+2b+3)(2a+b+3) / 60, with divisibility assert."""
    a, b = ab
    num = dim_su3(ab) * (a - b) * (a + 2 * b + 3) * (2 * a + b + 3)
    assert num % 60 == 0, ab
    return num // 60


def a3_weight_route(ab):
    """Independent route: cube sums of the SU(3) weight system (GT for
    GL(3), partition (a+b, b, 0)) against two traceless directions."""
    a, b = ab
    f = (a + b, b, 0)
    ws = gt_weights(f)
    assert len(ws) == dim_su3(ab)
    vals = []
    for T in ((1, 1, -2), (2, -1, -1)):
        denom = _cube_sum(gt_weights((1, 0, 0)), T)
        assert denom != 0
        q = Fraction(_cube_sum(ws, T), denom)
        assert q.denominator == 1, (ab, T)
        vals.append(int(q))
    assert vals[0] == vals[1], ab
    return vals[0]


def a3_mod3_b2(ab):
    """the dictionary unit dictionary residue: C(dim,3)*(a-b) mod 3."""
    a, b = ab
    return (comb(dim_su3(ab), 3) * (a - b)) % 3


# ----------------------------------------------------- multiset enumeration

def multisets_up_to_dim(items, cap):
    """All multisets (as sorted tuples of indices into items) of items
    (label, dim) with total dim <= cap, including the empty multiset."""
    items = list(items)
    out = []

    def rec(start, cur, total):
        out.append(tuple(cur))
        for i in range(start, len(items)):
            d = items[i][1]
            if total + d <= cap:
                cur.append(i)
                rec(i, cur, total + d)
                cur.pop()
    rec(0, [], 0)
    return out


# ------------------------------------------------------------ check harness

class Harness:
    def __init__(self, name):
        self.name = name
        self.passed = 0
        self.failed = 0
        print(f"=== {name} ===")

    def check(self, label, ok):
        if ok:
            self.passed += 1
            print(f"  [PASS] {label}")
        else:
            self.failed += 1
            print(f"  [FAIL] {label}")
        return ok

    def finish(self):
        ok = self.failed == 0
        print(f"checks: {self.passed} passed, {self.failed} failed")
        print(f"ALL_CHECKS_PASSED = {ok}")
        return 0 if ok else 1


# --------------------------------------------------------------- constants

FUND = (1, 0, 0, 0)
ANTIFUND = (0, 0, 0, 1)
TEN = (0, 1, 0, 0)
TENBAR = (0, 0, 1, 0)
FIFTEEN = (2, 0, 0, 0)
FIFTEENBAR = (0, 0, 0, 2)
ADJ24 = (1, 0, 0, 1)
TRIV = (0, 0, 0, 0)

P1_W = ((1, 0, 1, 2), (0, 0, 2, -3))
P1_X = ((0, 1, 2, 1), (1, 0, 1, -4), (0, 0, 1, 6))
P1_WBAR = ((0, 1, 1, -2), (0, 0, 2, 3))
P1_EXOTIC = ((0, 0, 2, 3), (0, 0, 2, 3), (0, 0, 2, 3), (0, 0, 2, -9),
             (0, 0, 1, 12), (0, 0, 1, -6), (0, 0, 1, -6))
