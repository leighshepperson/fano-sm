import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "generation"))
from lib_generation import enumerate_nodes, shape_dim
from collections import Counter

# decorated census: multisets over shapes x {1,3}; per the generation suite node, decorations = prod (m_s+1)
for band in (10, 12):
    nodes = enumerate_nodes(band)
    total = 0
    for nd in nodes:
        c = Counter(nd)
        p = 1
        for s, m in c.items():
            p *= (m + 1)
        total += p
    print("band D<=%d: P1 nodes %d, decorated nodes %d" % (band, len(nodes), total))
