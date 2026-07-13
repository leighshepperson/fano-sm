"""the generation suite Step 2 — CLAIM C-R (residue control, branch-independent).

At layer L0 + L-R posed on shapes sigma: Irr(G) -> Irr(SU(3)xSU(2)) (forget
integer y), exhaustively enumerate ALL nonempty shape multisets with
D <= 10 and impose the residue conditions for completing sigma(W):

  total  sum d2*A(R3)            = -1 = 2 (mod 3)   [the dictionary unit dictionary leg]
  total  sum dim3*[d2 = 2 mod 4] = -1 = 1 (mod 2)   [Witten leg]

Record the minimum D and ALL minimizers.
Registered prediction: min = 5, unique minimizer {(3bar,1),(1,2)} = sigma(Wbar)
— the program's internally proven arithmetic alone sees only the MIRROR of W.
Refute clause R7 if this fails.  Exact arithmetic; complete within the band
by construction (every multiset with total dim <= 10 uses only shapes of
dim <= 10, all enumerated).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_generation import (dim3, A3, wittenbit, enumerate_nodes, shape_dim,
                    fmt_node, check, finish)
from math import comb

# residue charge of a shape multiset (mod 3 leg uses the dictionary unit dictionary A(R):
# A(R) = C(dim,3)(a-b) mod 3; Step 0 proved A3 = A mod 3 on the band)
def residue_class(node):
    m3 = sum(d * comb(dim3(a, b), 3) * (a - b) for (a, b, d) in node) % 3
    m2 = sum(dim3(a, b) * wittenbit(d) for (a, b, d) in node) % 2
    return (m3, m2)

TARGET = (2, 1)  # -(1,1) mod (3,2): W's own residue class is (1,1)

nodes = enumerate_nodes(10)
print("shape multisets with 1 <= D <= 10: %d" % len(nodes))

passing = [nd for nd in nodes if residue_class(nd) == TARGET]
Dmin = min(sum(shape_dim(s) for s in nd) for nd in passing)
minimizers = [nd for nd in passing
              if sum(shape_dim(s) for s in nd) == Dmin]

print("residue-passing nodes: %d ; minimum D = %d" % (len(passing), Dmin))
for nd in minimizers:
    print("  minimizer: %s (D=%d)" % (fmt_node(nd), Dmin))

MIRROR = ((0, 0, 2), (0, 1, 1))  # {(1,2),(3bar,1)} in canonical sorted order
check("C-R: minimum D over the residue layer = 5", Dmin == 5)
check("C-R: exactly one minimizer", len(minimizers) == 1)
check("C-R: the unique minimizer is sigma(Wbar) = {(3bar,1),(1,2)} (mirror "
      "shape)", tuple(sorted(minimizers[0])) == MIRROR)

# context lines for NOTES (not success-weighted): next-smallest solutions
nxt = sorted(set(sum(shape_dim(s) for s in nd) for nd in passing))[:3]
print("smallest passing D values: %s" % nxt)

# the registered honesty-cap wording, verified quantitatively:
check("C-R cap: the minimizer is NOT generation-shaped (it is the mirror of "
      "sigma(W), D=5, vs the generation completion D=10)",
      sum(shape_dim(s) for s in minimizers[0]) == 5)

finish()
