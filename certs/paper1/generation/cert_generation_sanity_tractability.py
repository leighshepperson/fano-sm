# Tractability-only validation of the generation suite design's cost claims.
# Computes: (a) superset-box menu sizes at N=5,6,7 with the d<=16 cap,
# (b) exact counts of multisets with total dim <= 16 (= DFS node counts),
# both sigma-reduced (K6-pruned skeleton) and unreduced.
# NO anomaly/success conditions are evaluated anywhere (pre-registration rule).

def dim3(p, q):
    num = (p + 1) * (q + 1) * (p + q + 2)
    assert num % 2 == 0
    return num // 2

def menu(N):
    ymax = 3 * N
    nmax = N + 1
    items = []
    for p in range(N + 1):
        for q in range(N + 1 - p):
            t = (p - q) % 3
            for n in range(1, nmax + 1):
                d3 = dim3(p, q)
                d = d3 * n
                if d > 16:
                    continue
                pt = (n - 1) % 2
                r = (2 * t - 3 * pt) % 6
                for y in range(-ymax, ymax + 1):
                    if y % 6 == r % 6:
                        items.append((p, q, n, y, d))
    return items

CAP = 16

def poly_mul(a, b):
    out = [0] * (CAP + 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj and i + j <= CAP:
                    out[i + j] += ai * bj
    return out

def count_unreduced(items):
    acc = [0] * (CAP + 1); acc[0] = 1
    for (p, q, n, y, d) in items:
        f = [0] * (CAP + 1); f[0] = 1
        k = d
        while k <= CAP:
            f[k] = 1
            k += d
        acc = poly_mul(acc, f)
    return sum(acc) - 1  # nonempty multisets

def count_reduced(items):
    # sigma-orbits; sigma-fixed items excluded entirely
    seen = set(); orbits = []
    S = {(p, q, n, y): d for (p, q, n, y, d) in items}
    for (p, q, n, y, d) in items:
        key = (p, q, n, y)
        if key in seen:
            continue
        sk = (q, p, n, -y)
        if sk == key:
            seen.add(key)  # sigma-fixed: excluded
            continue
        seen.add(key); seen.add(sk)
        assert sk in S and S[sk] == d, (key, sk)
        orbits.append(d)
    acc = [0] * (CAP + 1); acc[0] = 1
    for d in orbits:
        f = [0] * (CAP + 1); f[0] = 1
        k = d
        while k <= CAP:
            f[k] = 2  # x^k copies of either member, not both
            k += d
        acc = poly_mul(acc, f)
    return sum(acc) - 1

for N in (5, 6, 7):
    it = menu(N)
    print(f"N={N}: box-menu items (d<=16 cap): {len(it)}")
    print(f"   unreduced nonempty multisets (dim<=16): {count_unreduced(it):,}")
    print(f"   sigma-reduced nonempty multisets      : {count_reduced(it):,}")
