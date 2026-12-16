# Neighbor-Joining phylogenetic tree reconstruction algorithm
# Compute the Q-matrix to identify the pair of taxa with minimal net divergence
# Calculate limb lengths from the newly created internal node to taxa i and j
# Update distances from all remaining active nodes to the new joined node
# Terminate loop when 2 nodes remain and connect them with the final edge

import numpy as np

def neighbor_joining(D, names, clamp=True):
    
    D = np.array(D, dtype=float)
    nodes = list(names)
    if len(nodes) < 2 or D.shape != (len(nodes), len(nodes)):
        raise ValueError("need at least 2 taxa and a matching square matrix")
    if not np.allclose(D, D.T) or not np.allclose(np.diag(D), 0):
        raise ValueError("matrix must be symmetric with a zero diagonal")

    def branch(node, length):
        if clamp:
            length = max(length, 0.0)
        return f"{node}:{length:.6f}"

    while len(nodes) > 3:
        n = len(nodes)
        totals = D.sum(axis=1)

        Q = (n - 2) * D - totals[:, None] - totals[None, :]
        np.fill_diagonal(Q, np.inf)
        i, j = divmod(int(np.argmin(Q)), n)

        li = 0.5 * D[i, j] + (totals[i] - totals[j]) / (2 * (n - 2))
        lj = D[i, j] - li

        keep = [k for k in range(n) if k not in (i, j)]
        new_row = 0.5 * (D[i, keep] + D[j, keep] - D[i, j])

        D = np.block([[D[np.ix_(keep, keep)], new_row[:, None]],
                      [new_row[None, :], np.zeros((1, 1))]])
        parent = f"({branch(nodes[i], li)},{branch(nodes[j], lj)})"
        nodes = [nodes[k] for k in keep] + [parent]

    if len(nodes) == 2:
        half = D[0, 1] / 2
        return f"({branch(nodes[0], half)},{branch(nodes[1], half)});"

    a, b, c = D[0, 1], D[0, 2], D[1, 2]
    lengths = [(a + b - c) / 2, (a + c - b) / 2, (b + c - a) / 2]
    return "(" + ",".join(map(branch, nodes, lengths)) + ");"
