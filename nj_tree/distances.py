# Functions for computing pairwise evolutionary distance matrices from sequence data
# Ensure all sequences in the alignment share the exact same length
# Skip gap characters (-) or ambiguous bases when counting pairwise differences

import numpy as np

MAX_DIST = 5.0
AMINO = "ACDEFGHIKLMNPQRSTVWY"

def distances(names, seqs, model=None):
    letters = set("".join(seqs)) - set("-.?NX")
    dna = letters <= set("ACGTURYSWKMBDHV")
    model = model or ("jc" if dna else "poisson")
    if model not in (("p", "jc") if dna else ("p", "poisson", "kimura")):
        raise ValueError(f"model {model} does not fit this sequence type")
    if dna:
        seqs = [s.replace("U", "T") for s in seqs]
    X = np.array([list(s) for s in seqs])
    ok = np.isin(X, list("ACGT" if dna else AMINO))
    n = len(names)
    D, capped = np.zeros((n, n)), []
    for i in range(n):
        for j in range(i + 1, n):
            both = ok[i] & ok[j]
            p = np.mean(X[i, both] != X[j, both]) if both.any() else np.nan
            arg = {"p": 1.0, "jc": 1 - 4 * p / 3, "poisson": 1 - p,
                   "kimura": 1 - p - 0.2 * p * p}[model]
            if np.isnan(p) or arg <= 0:
                d = np.inf
            elif model == "p":
                d = p
            else:
                d = -(0.75 if model == "jc" else 1.0) * np.log(arg)
            if d > MAX_DIST:
                capped.append((names[i], names[j]))
                d = MAX_DIST
            D[i, j] = D[j, i] = d + 0.0
    return D, capped
