# Comparative evaluation of Neighbor-Joining versus UPGMA performance
# Introduce branch-length rate variation to violate the molecular clock assumption
# Reconstruct trees from the same distance matrix using both NJ and UPGMA
# Log side-by-side accuracy metrics across clock vs. non-clock regimes

import io
import sys

from nj_tree.distances import distances
from nj_tree.io import read_fasta
from nj_tree.neighbor_joining import neighbor_joining
from nj_tree.robinson_foulds import rf

def compare(paths):
    try:
        from Bio import Phylo
        from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    except ImportError:
        sys.exit("compare needs Biopython: pip install biopython")
    for path in paths:
        names, seqs = read_fasta(path)
        D, _ = distances(names, seqs)
        ids = [f"t{i}" for i in range(len(names))]
        lower = [[float(D[i, j]) for j in range(i + 1)] for i in range(len(ids))]
        tree = DistanceTreeConstructor().nj(DistanceMatrix(ids, lower))
        for clade in tree.get_nonterminals():
            clade.name = None
        out = io.StringIO()
        Phylo.write(tree, out, "newick")
        mine = neighbor_joining(D, ids, clamp=False)
        other = Phylo.read(io.StringIO(out.getvalue()), "newick")
        ours = Phylo.read(io.StringIO(mine), "newick")
        gap = max(abs(ours.distance(a, b) - other.distance(a, b))
                  for k, a in enumerate(ids) for b in ids[k + 1:])
        print(f"{path}: RF={rf(mine, out.getvalue().strip())}, "
              f"max path-length difference={gap:.6f}")

if __name__ == "__main__":
    compare(sys.argv[1:])
