import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_anomaly_twist import *
from cert_anomaly_twist_step6_headline import process_node
from itertools import product

TARGETS = completion_targets(W_ANCHOR)
for nd in enumerate_nodes(12):
    stage, payload = process_node(nd, W_ANCHOR, W_ANCHOR_Q, TARGETS)
    if stage in ("FAMILY-NO-WITNESS", "SURVIVES-PINNED", "FAMILY-SURVIVES-PINNED", "kill-q-Z16", "kill-f-Z16uniform"):
        D = sum(shape_dim(s) for s in nd)
        print(D, fmt_node(nd), stage, (payload if stage in ("FAMILY-NO-WITNESS","kill-f-Z16uniform") else ""))
