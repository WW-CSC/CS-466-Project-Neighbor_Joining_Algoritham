# Command-line interface for running tree reconstruction and evaluation tools

import argparse
import sys

from nj_tree.distances import distances
from nj_tree.io import read_fasta, read_matrix
from nj_tree.neighbor_joining import neighbor_joining
from nj_tree.upgma import upgma

def main():
    ap = argparse.ArgumentParser(description="Build NJ or UPGMA trees")
    ap.add_argument("command", choices=["tree"])
    ap.add_argument("file")
    ap.add_argument("--method", choices=["nj", "upgma"], default="nj")
    ap.add_argument("--model", choices=["p", "jc", "poisson", "kimura"])
    ap.add_argument("--matrix", action="store_true")
    ap.add_argument("--no-clamp", action="store_true", help="keep negative NJ branches")
    a = ap.parse_args()
    if a.matrix:
        names, D = read_matrix(a.file)
    else:
        names, seqs = read_fasta(a.file)
        D, capped = distances(names, seqs, a.model)
        if capped:
            print("capped pairs:", capped, file=sys.stderr)
    if a.method == "nj":
        print(neighbor_joining(D, names, clamp=not a.no_clamp))
    else:
        print(upgma(D, names))
