from collections import Counter

import numpy as np

from datatomics.triworld import TWorld, total_U_edge
from datatomics.graphcensus import (triworld_graph, tri_edge_energy, census, clusters, kind, topo_class,
                                    recurrence)


def test_matches_triangle_world():
    w = TWorld(32, 0.15, 0.05, 1)
    w.run(5000)
    lab, ed = triworld_graph(w)
    E = [tri_edge_energy(lab[i], lab[j], el) for i, j, el in ed]
    assert sum(E) == total_U_edge(w.UP, w.DN, 32)
    assert Counter(len(n) for n, _ in clusters(len(lab), ed)) == Counter(s for _, s in w.clusters())


def test_kind_is_isomorphism_invariant():
    # the same labelled path, numbered two different ways
    labels = ['a', 'b', 'c']
    e1 = [(0, 1, None), (1, 2, None)]
    labels2 = ['c', 'a', 'b']
    e2 = [(1, 2, None), (2, 0, None)]
    assert kind([0, 1, 2], [0, 1], labels, e1) == kind([0, 1, 2], [0, 1], labels2, e2)
    assert kind([0, 1, 2], [0, 1], labels, e1) != kind([0, 1, 2], [0, 1], ['a', 'c', 'b'], e1)


def test_topo_classes_and_recurrence():
    assert topo_class(2, 1) == 'small' and topo_class(4, 3) == 'tree'
    assert topo_class(6, 6) == 'ring' and topo_class(7, 8) == 'net'
    assert recurrence([Counter('aab'), Counter('abb')], k=2) == 1.0
