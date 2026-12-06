#!/usr/bin/env python3
"""Find accessory domains in an hmmalign A2M alignment.

An accessory domain is a region present in a subgroup of the sequences
(at least --min-subgroup-seqs, at most --max-subgroup-pct of all rows)
and absent (gapped) in the rest.

Two kinds of region are found:
  insert  an insert slot (lowercase residues between two match columns, or
          before the first / after the last match column) where the subgroup
          rows each have >= --min-accessory-columns inserted residues.
  match   a run of >= --min-accessory-columns consecutive match columns which
          are occupied by the subgroup and gapped in the other rows.

Positions are described on an "extended" axis: insert slot before match
column 0 is position 0, match column j is position 2j+1, the insert slot
after match column j is position 2j+2.

For each region, the ungapped residues of each subgroup row are written to
PREFIX.<i>.faa. A summary TSV is printed to stdout.
"""

import argparse
import sys

import ks_fasta


def parse_a2m_row(aligned):
    """Split an A2M row into match residues and insert residues.

    Returns (match, inserts) where match is a list with one character per
    match column ('-' for a gap) and inserts is a list with one string per
    insert slot (len(match) + 1 slots).
    """
    match = []
    inserts = [""]
    for c in aligned:
        if c == ".":
            continue
        if c == "-" or c.isupper():
            match.append(c)
            inserts.append("")
        else:
            inserts[-1] += c.upper()
    return match, inserts


def residues_at(row, pos):
    """Residues of a parsed row at extended position pos ('' if gap)."""
    match, inserts = row
    if pos % 2 == 0:
        return inserts[pos // 2]
    c = match[(pos - 1) // 2]
    if c == "-":
        return ""
    return c


def find_insert_regions(rows, min_seqs, max_seqs, min_cols):
    regions = []
    n_slots = len(rows[0][1])
    for slot in range(n_slots):
        subgroup = []
        for i in range(len(rows)):
            if len(rows[i][1][slot]) >= min_cols:
                subgroup.append(i)
        if min_seqs <= len(subgroup) <= max_seqs:
            pos = 2 * slot
            regions.append(["insert", pos, pos, subgroup])
    return regions


def find_match_regions(rows, min_seqs, max_seqs, min_cols, max_gap_pct):
    """Runs of match columns occupied by a subgroup and gapped elsewhere."""
    n_rows = len(rows)
    n_cols = len(rows[0][0])
    occupied = []
    for j in range(n_cols):
        count = 0
        for i in range(n_rows):
            if rows[i][0][j] != "-":
                count += 1
        occupied.append(count)

    # Candidate columns: some rows occupied, but no more than max_seqs.
    regions = []
    j = 0
    while j < n_cols:
        if not (0 < occupied[j] <= max_seqs):
            j += 1
            continue
        start = j
        while j < n_cols and 0 < occupied[j] <= max_seqs:
            j += 1
        end = j - 1
        if end - start + 1 < min_cols:
            continue
        regions.extend(split_run(rows, start, end, min_seqs, max_seqs, min_cols, max_gap_pct))
    return regions


def split_run(rows, start, end, min_seqs, max_seqs, min_cols, max_gap_pct):
    """Given a candidate run of match columns, find its subgroup and sub-runs."""
    n_rows = len(rows)
    run_len = end - start + 1

    # Subgroup: rows occupied in >= 50% of the run's columns.
    subgroup = []
    for i in range(n_rows):
        n = 0
        for j in range(start, end + 1):
            if rows[i][0][j] != "-":
                n += 1
        if 2 * n >= run_len:
            subgroup.append(i)
    if not (min_seqs <= len(subgroup) <= max_seqs):
        return []
    in_subgroup = set(subgroup)

    # Columns where gap % within the subgroup is below max_gap_pct.
    good = []
    for j in range(start, end + 1):
        gaps = 0
        for i in subgroup:
            if rows[i][0][j] == "-":
                gaps += 1
        good.append(100.0 * gaps / len(subgroup) < max_gap_pct)

    regions = []
    k = 0
    while k < run_len:
        if not good[k]:
            k += 1
            continue
        sub_start = k
        while k < run_len and good[k]:
            k += 1
        sub_end = k - 1
        if sub_end - sub_start + 1 < min_cols:
            continue
        col_from = start + sub_start
        col_to = start + sub_end
        # Rows outside the subgroup must be >= 90% gaps across the sub-run.
        outside_cells = 0
        outside_residues = 0
        for i in range(n_rows):
            if i in in_subgroup:
                continue
            for j in range(col_from, col_to + 1):
                outside_cells += 1
                if rows[i][0][j] != "-":
                    outside_residues += 1
        if outside_cells > 0 and outside_residues > 0.1 * outside_cells:
            continue
        regions.append(["match", 2 * col_from + 1, 2 * col_to + 1, subgroup])
    return regions


def merge_regions(regions):
    """Merge regions with identical subgroups which overlap or touch."""
    regions = sorted(regions, key=lambda r: (r[1], r[2]))
    merged = []
    for r in regions:
        done = False
        for m in merged:
            if m[3] == r[3] and r[1] <= m[2] + 1 and m[1] <= r[2] + 1:
                if r[1] < m[1]:
                    m[1] = r[1]
                if r[2] > m[2]:
                    m[2] = r[2]
                if m[0] != r[0]:
                    m[0] = "mixed"
                done = True
                break
        if not done:
            merged.append(list(r))
    return merged


def find_accessory_domains(labels, aligned_seqs, min_seqs=5, max_pct=50.0,
                           min_cols=20, max_gap_pct=50.0, insert_pct_check=True):
    """Return list of (type, pos_from, pos_to, [(label, segment), ...]).

    If insert_pct_check is False, insert slots are reported even when more than
    max_pct of the rows have a long insert there, with type "insert_all".
    The caller is expected to split such a set by content (different domains
    can occupy the same slot, e.g. SH2 vs. an RTK ectodomain N-terminal to a
    kinase domain).
    """
    rows = []
    for seq in aligned_seqs:
        rows.append(parse_a2m_row(seq))
    if len(rows) == 0:
        return []
    n_match = len(rows[0][0])
    for r in rows:
        if len(r[0]) != n_match:
            ks_fasta.fatal("A2M rows have different numbers of match columns")
    max_seqs = int(max_pct * len(rows) / 100.0)

    regions = find_insert_regions(rows, min_seqs, max_seqs, min_cols)
    if not insert_pct_check:
        reported = set()
        for r in regions:
            reported.add(r[1])
        for r in find_insert_regions(rows, min_seqs, len(rows), min_cols):
            if r[1] not in reported:
                r[0] = "insert_all"
                regions.append(r)
    regions += find_match_regions(rows, min_seqs, max_seqs, min_cols, max_gap_pct)
    regions = merge_regions(regions)

    results = []
    for kind, pos_from, pos_to, subgroup in regions:
        segments = []
        for i in subgroup:
            seg = ""
            for pos in range(pos_from, pos_to + 1):
                seg += residues_at(rows[i], pos)
            if seg != "":
                segments.append((labels[i], seg))
        if len(segments) >= min_seqs:
            results.append((kind, pos_from, pos_to, segments))
    return results


def main():
    p = argparse.ArgumentParser(description="Find accessory domains in an A2M alignment")
    p.add_argument("--a2m", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--min-subgroup-seqs", type=int, default=5)
    p.add_argument("--max-subgroup-pct", type=float, default=50.0)
    p.add_argument("--min-accessory-columns", type=int, default=20)
    p.add_argument("--max-accessory-gap-pct", type=float, default=50.0)
    args = p.parse_args()

    records = ks_fasta.read_fasta(args.a2m)
    labels = []
    seqs = []
    for label, seq in records:
        labels.append(label)
        seqs.append(seq)
    results = find_accessory_domains(labels, seqs, args.min_subgroup_seqs,
                                     args.max_subgroup_pct, args.min_accessory_columns,
                                     args.max_accessory_gap_pct)
    sys.stdout.write("i\ttype\tpos_from\tpos_to\tnseqs\n")
    for i in range(len(results)):
        kind, pos_from, pos_to, segments = results[i]
        ks_fasta.write_fasta("%s.%d.faa" % (args.out_prefix, i), segments)
        sys.stdout.write("%d\t%s\t%d\t%d\t%d\n" % (i, kind, pos_from, pos_to, len(segments)))


if __name__ == "__main__":
    main()
