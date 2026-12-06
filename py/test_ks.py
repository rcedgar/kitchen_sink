"""Unit tests for kitchen_sink parsers and helpers.

Run from the py/ directory:  python3 -m unittest test_ks
"""

import os
import unittest

import find_accessory_domains
import ks_fasta
import ks_parse
import ks_phases

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_data")


class TestFasta(unittest.TestCase):
    def test_normalise(self):
        self.assertEqual(ks_fasta.normalise_seq("ac-d.e*"), "ACDE")
        self.assertEqual(ks_fasta.normalise_seq("AC*DE"), "ACXDE")
        self.assertEqual(ks_fasta.normalise_seq("AC1DE"), "ACXDE")
        self.assertEqual(ks_fasta.normalise_seq("ac-de*--", aligned=True), "AC-DE---")
        self.assertEqual(ks_fasta.normalise_seq("A.C", aligned=True), "A-C")

    def test_extract_region(self):
        seq = "ABCDEFGHIJ"
        self.assertEqual(ks_fasta.extract_region(seq, 4, 6, 0), "DEF")
        self.assertEqual(ks_fasta.extract_region(seq, 4, 6, 2), "BCDEFGH")
        self.assertEqual(ks_fasta.extract_region(seq, 2, 9, 5), "ABCDEFGHIJ")


class TestParse(unittest.TestCase):
    def test_uc(self):
        clusters = ks_parse.read_uc(os.path.join(DATA, "tiny.uc"))
        self.assertEqual(clusters, [["a", "b", "d"], ["c"]])

    def test_domtbl_summary(self):
        rows = ks_parse.read_domtbl(os.path.join(DATA, "tiny.domtbl"))
        self.assertEqual(len(rows), 4)
        hits = ks_parse.summarise_hits(rows, 1e-3)
        # Second seqA/hmmX domain has i-Evalue 0.1, excluded from envelope.
        self.assertEqual(hits["seqA"]["hmmX"]["env_from"], 5)
        self.assertEqual(hits["seqA"]["hmmX"]["env_to"], 65)
        hits = ks_parse.summarise_hits(rows, 1.0)
        self.assertEqual(hits["seqA"]["hmmX"]["env_to"], 260)
        # No domain of seqB passes 1e-9: best domain is used.
        hits = ks_parse.summarise_hits(rows, 1e-9)
        self.assertEqual(hits["seqB"]["hmmX"]["env_from"], 25)
        name, hit = ks_parse.best_hmm(hits["seqA"])
        self.assertEqual(name, "hmmY")
        name, hit = ks_parse.best_hmm(hits["seqA"], lambda n: n != "hmmY")
        self.assertEqual(name, "hmmX")


class TestNames(unittest.TestCase):
    def test_priority(self):
        names = ["acc0", "jack3", "round10", "mcl2", "round2", "round0", "hmm_X", "msa_Y"]
        names.sort(key=ks_phases.hmm_priority)
        self.assertEqual(names, ["msa_Y", "hmm_X", "round0", "round2", "round10",
                                 "mcl2", "jack3", "acc0"])
        self.assertTrue(ks_phases.is_accessory("acc12"))
        self.assertFalse(ks_phases.is_accessory("accX"))


class TestAccessory(unittest.TestCase):
    def test_parse_row(self):
        match, inserts = find_accessory_domains.parse_a2m_row("mmACDEqqF-")
        self.assertEqual("".join(match), "ACDEF-")
        self.assertEqual(inserts[0], "MM")
        self.assertEqual(inserts[4], "QQ")

    def test_insert_region(self):
        labels = []
        seqs = []
        core = "ACDEFGHIKLMNPQRSTVWY"
        for i in range(12):
            labels.append("s%d" % i)
            if i < 5:
                seqs.append("w" * 25 + core)
            else:
                seqs.append(core)
        results = find_accessory_domains.find_accessory_domains(labels, seqs, 5, 50.0, 20, 50.0)
        self.assertEqual(len(results), 1)
        kind, pos_from, pos_to, segments = results[0]
        self.assertEqual(kind, "insert")
        self.assertEqual(pos_from, 0)
        self.assertEqual(len(segments), 5)
        self.assertEqual(segments[0][1], "W" * 25)

    def test_insert_all(self):
        # Every row has a long N-terminal insert, so the slot is not a subgroup
        # by presence; it is reported as insert_all only if the pct check is off.
        labels = []
        seqs = []
        core = "ACDEFGHIKLMNPQRSTVWY"
        for i in range(10):
            labels.append("s%d" % i)
            if i < 4:
                seqs.append("w" * 25 + core)
            else:
                seqs.append("y" * 30 + core)
        results = find_accessory_domains.find_accessory_domains(labels, seqs, 4, 50.0, 20, 50.0)
        self.assertEqual(results, [])
        results = find_accessory_domains.find_accessory_domains(labels, seqs, 4, 50.0, 20, 50.0,
                                                                insert_pct_check=False)
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0][0], "insert_all")
        self.assertEqual(len(results[0][3]), 10)

    def test_match_region(self):
        labels = []
        seqs = []
        core = "ACDEFGHIKL"
        extra = "MNPQRSTVWYACDEFGHIKLMNPQ"
        for i in range(10):
            labels.append("s%d" % i)
            if i < 4:
                seqs.append(core + extra + core)
            else:
                seqs.append(core + "-" * len(extra) + core)
        results = find_accessory_domains.find_accessory_domains(labels, seqs, 4, 50.0, 20, 50.0)
        self.assertEqual(len(results), 1)
        kind, pos_from, pos_to, segments = results[0]
        self.assertEqual(kind, "match")
        self.assertEqual(len(segments), 4)
        self.assertEqual(segments[0][1], extra)

    def test_nothing(self):
        rows = ks_fasta.read_fasta(os.path.join(DATA, "tiny.a2m"))
        labels = [r[0] for r in rows]
        seqs = [r[1] for r in rows]
        self.assertEqual(find_accessory_domains.find_accessory_domains(labels, seqs), [])


if __name__ == "__main__":
    unittest.main()
