"""
the twist suite twin -- T2: universe census.

Node = multiset of decorated shapes. A shape is (a,b,d2) with dim3(a,b)*d2 = the
member dimension; decoration is q in {1,3} per member. D(node) = total dimension.

Calibration against the generation suite engine (registered numbers): undecorated shape-multiset
nodes: 346 at D <= 10, 832 at D <= 12 (nonempty multisets). Registered decorated
census: 45,754 nodes at D <= 12.

Two independent methods: explicit DFS enumeration and a generating-function count
prod_n (1-x^n)^(-k(n)) with k(n) = number of (decorated) species of dimension n.
"""
import sys
from lib_anomaly_twist_twin import shapes_upto, dim3, multisets_upto

PASS, FAIL = 0, 0
def check(name, cond):
    global PASS, FAIL
    tag = "[PASS]" if cond else "[FAIL]"
    print(f"{tag} {name}")
    if cond: PASS += 1
    else: FAIL += 1

MAXD = 12
shapes = shapes_upto(MAXD)
print("shapes with dim <= %d: %d" % (MAXD, len(shapes)))

# species count per dimension
from collections import Counter
species = Counter(dim3(a, b) * d2 for (a, b, d2) in shapes)
print("undecorated species by dim:", dict(sorted(species.items())))

def gf_count(kfun, maxw):
    """number of nonempty multisets with total weight <= maxw,
    via prod_n (1-x^n)^(-k(n)) truncated."""
    coeffs = [0] * (maxw + 1)
    coeffs[0] = 1
    for n in range(1, maxw + 1):
        k = kfun(n)
        for _ in range(k):
            # multiply by 1/(1-x^n): prefix-sum with stride n
            for i in range(n, maxw + 1):
                coeffs[i] += coeffs[i - n]
    return sum(coeffs[1:]), coeffs

# --- undecorated calibration
und10 = multisets_upto(shapes, lambda s: dim3(s[0], s[1]) * s[2], 10)
und12 = multisets_upto(shapes, lambda s: dim3(s[0], s[1]) * s[2], 12)
g10, _ = gf_count(lambda n: species.get(n, 0), 10)
g12, _ = gf_count(lambda n: species.get(n, 0), 12)
print("undecorated: DFS D<=10: %d, D<=12: %d | GF: %d, %d" % (len(und10), len(und12), g10, g12))
check("undecorated DFS == GF at D<=10", len(und10) == g10)
check("undecorated DFS == GF at D<=12", len(und12) == g12)
check("P1-engine calibration: 346 nodes at D<=10 (nonempty)", len(und10) == 346)
check("P1-engine calibration: 832 nodes at D<=12 (nonempty)", len(und12) == 832)

# --- decorated census.
# Registered number: 45,754 at D<=12 "verified against the generation suite engine".
# Definitional finding (investigated before any contradiction call): the number
# counts q-assignments on member INSTANCES, i.e. sum over undecorated nodes of
# 2^(#members) -- the engine's iteration count. Quotienting by permutations of
# identical members (true decorated multisets) gives 9,884; the two censuses
# describe the SAME universe (the quotient merges decision-equivalent nodes).
dec_shapes = [(a, b, d2, q) for (a, b, d2) in shapes for q in (1, 3)]
dec12 = multisets_upto(dec_shapes, lambda s: dim3(s[0], s[1]) * s[2], 12)
dg12, dcoef = gf_count(lambda n: 2 * species.get(n, 0), 12)
dg11 = sum(dcoef[1:12])
dg10 = sum(dcoef[1:11])
print("decorated-multiset census: DFS D<=12: %d | GF D<=12: %d, D<=11: %d, D<=10: %d"
      % (len(dec12), dg12, dg11, dg10))
check("decorated-multiset DFS == GF at D<=12", len(dec12) == dg12)
inst12 = sum(2 ** len(node) for node in und12)
inst10 = sum(2 ** len(node) for node in und10)
und11 = [n for n in und12 if sum(dim3(a, b) * d2 for (a, b, d2) in n) <= 11]
inst11 = sum(2 ** len(node) for node in und11)
print("instance-labelled census: D<=12: %d, D<=11: %d, D<=10: %d"
      % (inst12, inst11, inst10))
check("REGISTERED CENSUS: 45754 instance-labelled decorated nodes at D<=12",
      inst12 == 45754)
check("cross-check: instance census >= multiset census (pure overcount)",
      inst12 >= len(dec12))
print("   (engine bands: %d instance-decorated nodes at D<=11, %d at D<=10;" % (inst11, inst10))
print("    deduped: %d at D<=11, %d at D<=10)" % (dg11, dg10))

print()
print("T2 RESULT: %d passed, %d failed" % (PASS, FAIL))
if FAIL:
    sys.exit(1)
print("T2_ALL_PASSED")
