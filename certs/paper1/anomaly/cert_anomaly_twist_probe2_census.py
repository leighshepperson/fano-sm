import sys, os
from math import comb
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "generation"))
from lib_generation import enumerate_nodes, shape_dim
from collections import Counter

nodes12 = enumerate_nodes(12)
nodes10 = enumerate_nodes(10)

def count(nodes, nq):
    total = 0
    for nd in nodes:
        c = Counter(nd)
        p = 1
        for s, m in c.items():
            p *= comb(m + nq - 1, nq - 1)
        total += p
    return total

for nq in (2, 3, 4):
    print("q-alphabet size %d: D<=10 %d, D<=12 %d" % (nq, count(nodes10, nq), count(nodes12, nq)))

# alternative: bands to 12 meaning D(WuX)<=12+5? try 13,14,15,16,17 with 2 charges
for band in (13, 14, 15, 16, 17):
    nds = enumerate_nodes(band)
    print("band %d: P1 nodes %d, decorated(2) %d" % (band, len(nds), count(nds, 2)))
