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

    only prelimnary test done
    completed report will come tommorrow after all test are done and report is written
    this was late being pushed due to finals prep
