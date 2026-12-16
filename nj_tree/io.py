# Input/output utilities for phylogenetic sequence data and tree serialization
# Strip whitespace and accumulate multi-line sequence records under each header
# Recursively traverse internal nodes to format subtrees and branch lengths
# Append trailing semicolon required by standard Newick tree parsers

import numpy as np

def read_fasta(path):
    names, seqs = [], []
    with open(path) as f:
        for line in map(str.strip, f):
            if line.startswith(">"):
                names.append(line[1:].split()[0])
                seqs.append("")
            elif line:
                if not names:
                    raise ValueError("sequence found before the first header")
                seqs[-1] += line.upper()
    if len(names) < 2 or len(set(names)) != len(names):
        raise ValueError("need at least 2 sequences with unique names")
    if len({len(s) for s in seqs}) != 1:
        raise ValueError("sequences must be aligned (equal length)")
    return names, seqs

def read_matrix(path):
    with open(path) as f:
        rows = [line.split() for line in f if line.strip()]
    if rows and len(rows[0]) == 1:      
        rows = rows[1:]
    return [r[0] for r in rows], np.array([r[1:] for r in rows], float)
