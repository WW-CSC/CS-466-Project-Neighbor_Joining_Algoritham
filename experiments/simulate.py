# Synthetic evolutionary tree and sequence alignment generator
# Sample random branch lengths from an exponential or uniform distribution
# Draw ancestral root sequence from stationary nucleotide base frequencies
# Evolve child sequences along each edge according to branch transition probabilities

import numpy as np

def simulate(n, length, scale, clock, rng):
    """Return (true Newick, names, sequences). `scale` is about half the
    expected tree depth, in substitutions per site; with clock=False each branch gets its own random rate."""
    names = [f"t{i}" for i in range(n)]
    nodes = [(x, 0.0, [], x) for x in names]
    height = 0.0
    while len(nodes) > 1:
        k = len(nodes)
        height += rng.exponential(2 * scale / (k * (k - 1)))
        i, j = sorted(rng.choice(len(nodes), 2, replace=False))
        pair = [nodes.pop(j), nodes.pop(i)]
        kids = []
        for c in pair:
            t = height - c[1]
            if not clock:
                t *= rng.lognormal(-0.5, 1.0)
            kids.append((c, t))
        text = "(" + ",".join(f"{c[0]}:{t:.8f}" for c, t in kids) + ")"
        nodes.append((text, height, kids, None))
    seqs = {}
    todo = [(nodes[0], rng.integers(0, 4, length))]
    while todo:
        (_, _, kids, leaf), s = todo.pop()
        if leaf:
            seqs[leaf] = "".join(np.array(list("ACGT"))[s])
        for child, t in kids:
            change = rng.random(length) < 0.75 * (1 - np.exp(-4 * t / 3))
            new = np.where(change, (s + rng.integers(1, 4, length)) % 4, s)
            todo.append((child, new))
    return nodes[0][0] + ";", names, [seqs[x] for x in names]
