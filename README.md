# CS 466 Project: Neighbor-Joining Algorithm

## Install

    pip install -e ".[test]"

## Use

    njtree tree aligned.fasta
    njtree tree aligned.fasta --method upgma
    njtree tree distances.txt --matrix --no-clamp

FASTA input must be aligned. A matrix file has one row per taxon: the name, then its distances.
Negative NJ branch lengths are set to zero unless `--no-clamp` is given.
Distances above 5.0, or outside a correction's valid range, are capped at 5.0 and reported.

## Test and reproduce results

    python -m pytest
    python experiments/accuracy.py
    python experiments/runtime.py
    python experiments/compare.py aligned.fasta

# Current testing 

    Test Results from my running are in the results folder
    https://www.drive5.com/bench/
    was used to do testing on the bali tree
