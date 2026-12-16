# Unit test suite for the nj_tree package tested up to my presentation

import numpy as np
import pytest

from experiments.simulate import simulate
from nj_tree.distances import distances
from nj_tree.neighbor_joining import neighbor_joining
from nj_tree.robinson_foulds import rf
from nj_tree.upgma import upgma


def path_matrix(newick, names):
    """Leaf-to-leaf path lengths of a Newick tree."""
    edges, token, groups, last = [], "", [[]], set()
    for ch in newick:
        if ch == "(":
            groups.append([])
        elif ch in "),;":
            name, _, length = token.partition(":")
            if name:
                edges.append(({name}, float(length)))
                groups[-1].append(name)
            elif length:
                edges.append((last, float(length)))
            token = ""
            if ch == ")":
                clade = groups.pop()
                groups[-1].extend(clade)
                last = set(clade)
        else:
            token += ch
    return np.array([[sum(t for side, t in edges if (a in side) != (b in side))
                      for b in names] for a in names])


@pytest.mark.parametrize("n", [4, 8, 25])
def test_additive_recovery(n):
    truth, names, _ = simulate(n, 1, 0.5, False, np.random.default_rng(5))
    D = path_matrix(truth, names)
    tree = neighbor_joining(D, names)
    assert rf(truth, tree) == 0
    assert np.allclose(path_matrix(tree, names), D, atol=1e-4)


def test_upgma_small_matrix():
    D = [[0, 2, 6], [2, 0, 6], [6, 6, 0]]
    assert upgma(D, "ABC") == "(C:3.000000,(A:1.000000,B:1.000000):2.000000);"


def test_jukes_cantor():
    D, capped = distances(["a", "b"], ["ACGT", "ACGA"])
    assert np.isclose(D[0, 1], -0.75 * np.log(1 - 1 / 3))
    assert not capped


def test_saturated_pair_is_capped():
    assert distances(["a", "b"], ["AAAA", "CCCC"])[1] == [("a", "b")]


def test_robinson_foulds():
    assert rf("((a,b),c,(d,e));", "((a,c),b,(d,e));") == 2
