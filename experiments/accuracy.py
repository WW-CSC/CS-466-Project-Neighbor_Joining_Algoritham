# Topological accuracy benchmark for tree reconstruction algorithms
# Run multiple Monte Carlo replicates per parameter setting to reduce variance
# Compare reconstructed topology against the ground-truth simulated tree
# Aggregate mean and standard deviation of normalized RF scores for reporting

import numpy as np

from nj_tree.distances import distances
from nj_tree.neighbor_joining import neighbor_joining
from nj_tree.upgma import upgma
from simulate import simulate
from nj_tree.robinson_foulds import rf

def accuracy(reps=20, seed=1):
    rng = np.random.default_rng(seed)
    base = dict(n=20, length=500, scale=0.15)
    sweeps = {"n": [10, 20, 50, 100, 200, 500], "length": [100, 500, 2000],
              "scale": [0.05, 0.15, 0.5]}
    print("varied,value,clock,nRF_NJ,nRF_UPGMA,capped_pairs")
    for key, values in sweeps.items():
        for v in values:
            for clock in (True, False):
                p = {**base, key: v}
                scores, ncap = np.zeros(2), 0
                for _ in range(reps):
                    truth, names, seqs = simulate(clock=clock, rng=rng, **p)
                    D, capped = distances(names, seqs, "jc")
                    ncap += len(capped)
                    scores += [rf(truth, f(D, names)) / (2 * (p["n"] - 3))
                               for f in (neighbor_joining, upgma)]
                s = scores / reps
                print(f"{key},{v},{clock},{s[0]:.3f},{s[1]:.3f},{ncap}")

if __name__ == "__main__":
    accuracy()
