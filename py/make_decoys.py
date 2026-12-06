#!/usr/bin/env python3
"""Write searchdb plus decoys: a reversed and a shuffled copy of every sequence.

Decoy labels are rev_<label> and shuf_<label>. Shuffling uses a fixed seed.
"""

import random
import sys

import ks_fasta


def main():
    in_path = sys.argv[1]
    out_path = sys.argv[2]
    rng = random.Random(1)
    records = ks_fasta.read_fasta(in_path)
    out = list(records)
    for label, seq in records:
        out.append(("rev_" + label, seq[::-1]))
        letters = list(seq)
        rng.shuffle(letters)
        out.append(("shuf_" + label, "".join(letters)))
    ks_fasta.write_fasta(out_path, out)


if __name__ == "__main__":
    main()
