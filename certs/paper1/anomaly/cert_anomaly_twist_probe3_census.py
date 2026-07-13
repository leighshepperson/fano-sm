import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "generation"))
from lib_generation import enumerate_nodes
from collections import Counter

for band in (10, 12):
    nodes = enumerate_nodes(band)
    tot_pow = sum(2 ** len(nd) for nd in nodes)
    print("band %d: sum 2^n over nodes = %d" % (band, tot_pow))

# and with anchor decorations x4:
nodes12 = enumerate_nodes(12)
dec = 0
for nd in nodes12:
    c = Counter(nd)
    p = 1
    for s, m in c.items():
        p *= (m + 1)
    dec += p
print("decorated x4 anchor:", dec * 4, " +nodes:", dec*4+832, " x2:", dec*2)
