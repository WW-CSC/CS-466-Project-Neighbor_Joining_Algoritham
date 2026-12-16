# Robinson-Foulds (RF) distance metric for comparing phylogenetic tree topologies
# Extract all non-trivial bipartitions (splits) induced by internal edges
# Normalize split representations so complementary leaf sets match identically
# Compute symmetric difference: splits unique to tree 1 plus splits unique to tree 2

def splits(newick):
    """Non-trivial unrooted splits of a Newick tree (names without ():, )."""
    stack, clades, leaves, prev = [[]], [], set(), ""
    token = ""
    for ch in newick:
        if ch not in "(),;":
            token += ch
            continue
        name = token.split(":")[0].strip()
        if name and prev != ")":
            stack[-1].append(name)
            leaves.add(name)
        token = ""
        if ch == "(":
            stack.append([])
        elif ch == ")":
            clade = stack.pop()
            clades.append(frozenset(clade))
            stack[-1].extend(clade)
        prev = ch
    anchor = min(leaves)
    sides = (frozenset(leaves) - c if anchor in c else c for c in clades)
    return {s for s in sides if 1 < len(s) < len(leaves) - 1}

def rf(t1, t2):
    return len(splits(t1) ^ splits(t2))
