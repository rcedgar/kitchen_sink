"""FASTA reading, writing and sequence normalisation for kitchen_sink."""

import sys

AMINO_LETTERS = "ACDEFGHIKLMNPQRSTVWYBJOUXZ"
NUCLEOTIDE_LETTERS = "ACGTUN"


def read_fasta(path):
    """Return a list of (label, sequence) pairs, in file order.

    The label is the first whitespace-delimited word of the defline.
    Sequence lines are concatenated with whitespace removed.
    """
    records = []
    label = None
    parts = []
    f = open(path)
    for line in f:
        line = line.rstrip("\n\r")
        if line.startswith(">"):
            if label is not None:
                records.append((label, "".join(parts)))
            words = line[1:].split()
            if len(words) == 0:
                fatal("Empty FASTA label in " + path)
            label = words[0]
            parts = []
        else:
            if label is None:
                if line.strip() == "":
                    continue
                fatal("FASTA file does not start with '>': " + path)
            parts.append("".join(line.split()))
    if label is not None:
        records.append((label, "".join(parts)))
    f.close()
    return records


def write_fasta(path, records, line_width=80):
    """Write (label, sequence) pairs to path. Sequences are wrapped."""
    f = open(path, "w")
    for label, seq in records:
        f.write(">" + label + "\n")
        if line_width <= 0:
            f.write(seq + "\n")
            continue
        for i in range(0, len(seq), line_width):
            f.write(seq[i:i + line_width] + "\n")
    f.close()


def fatal(message):
    sys.stderr.write("\nkitchen_sink ERROR: " + message + "\n\n")
    sys.exit(1)


def normalise_seq(seq, aligned=False):
    """Uppercase, remove trailing '*', internal '*' and unknown letters -> X.

    If aligned is True, gap characters '-' and '.' are kept as '-'
    (a '*' at the end becomes a gap so columns are preserved).
    If aligned is False, gap characters are removed.
    """
    seq = seq.upper()
    if aligned:
        # A trailing '*' (possibly followed by gaps) becomes a gap.
        stripped = seq.rstrip("-.")
        if stripped.endswith("*"):
            n_tail = len(seq) - len(stripped)
            seq = stripped[:-1] + "-" + seq[len(seq) - n_tail:]
    else:
        seq = seq.replace("-", "").replace(".", "")
        while seq.endswith("*"):
            seq = seq[:-1]
    out = []
    for c in seq:
        if c in AMINO_LETTERS:
            out.append(c)
        elif aligned and (c == "-" or c == "."):
            out.append("-")
        else:
            out.append("X")
    return "".join(out)


def check_not_nucleotide(records, path):
    """Fatal error if the residues in records look like nucleotides."""
    total = 0
    nt = 0
    for label, seq in records:
        for c in seq.upper():
            if c == "-" or c == ".":
                continue
            total += 1
            if c in NUCLEOTIDE_LETTERS:
                nt += 1
    if total > 0 and nt > 0.9 * total:
        fatal(path + " looks like nucleotide sequence, amino acid is required")


def count_non_x(seq):
    """Number of letters in seq which are not X (used to pick representatives)."""
    n = 0
    for c in seq:
        if c != "X" and c != "-":
            n += 1
    return n


def extract_region(seq, env_from, env_to, flank):
    """Return seq[env_from-flank .. env_to+flank], 1-based inclusive, clipped."""
    start = env_from - flank
    end = env_to + flank
    if start < 1:
        start = 1
    if end > len(seq):
        end = len(seq)
    return seq[start - 1:end]


def records_to_dict(records):
    d = {}
    for label, seq in records:
        d[label] = seq
    return d
