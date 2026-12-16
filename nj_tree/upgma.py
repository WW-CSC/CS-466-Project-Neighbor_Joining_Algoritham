# UPGMA tree reconstruction
# Locate the minimum off-diagonal entry in the current distance matrix
# Set new node height to half the pairwise distance under the ultrametric assumption
# Compute cluster-size-weighted arithmetic mean for the merged distance row

import numpy as np

def upgma(D, names):
    D = np.array(D, float)
    clusters = [(str(x), 0.0, 1) for x in names]
    while len(clusters) > 1:
        M = D + np.diag(np.full(len(D), np.inf))
        i, j = divmod(int(np.argmin(M)), len(D))
        (a, ha, na), (b, hb, nb) = clusters[i], clusters[j]
        h = D[i, j] / 2
        text = f"({a}:{max(h - ha, 0):.6f},{b}:{max(h - hb, 0):.6f})"
        keep = [k for k in range(len(D)) if k not in (i, j)]
        row = (na * D[i, keep] + nb * D[j, keep]) / (na + nb)
        D = np.block([[D[np.ix_(keep, keep)], row[:, None]],
                      [row[None, :], np.zeros((1, 1))]])
        clusters = [clusters[k] for k in keep] + [(text, h, na + nb)]
    return clusters[0][0] + ";"
