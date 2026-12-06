#!/usr/bin/env python3
"""Build accessory_test/ from UniProt (human, reviewed entries).

Shared domain: protein tyrosine kinase domain.
Classes (label suffix):
  tk_sh2     tyrosine kinases with SH2 (+SH3/PH...) N-terminal to the kinase
  tk_nosh2   tyrosine kinases without SH2 (RTKs, FAK)
  sh2_only   SH2-containing proteins with no kinase domain
  negative   unrelated proteins (no kinase, no SH2)

Writes:
  accessory_test/seed_seqs.fa   kinase domains only (from UniProt DOMAIN annotation)
  accessory_test/searchdb.fa    full-length sequences, label GENE.class
  accessory_test/truth.tsv      label, class, accession, length, UniProt domains

Needs network access; the output is checked in so the test itself does not.
"""

import os
import re
import sys
import urllib.parse
import urllib.request

import ks_fasta

GENES = {
    "tk_sh2": ["SRC", "YES1", "FYN", "LCK", "HCK", "LYN", "BLK", "FGR", "FRK",
               "ABL1", "ABL2", "BTK", "ITK", "TEC", "BMX", "TXK", "CSK", "MATK",
               "FES", "FER", "SYK", "ZAP70"],
    "tk_nosh2": ["EGFR", "ERBB2", "ERBB4", "INSR", "IGF1R", "INSRR", "FGFR1", "FGFR2",
                 "FGFR3", "FGFR4", "PDGFRA", "PDGFRB", "KIT", "CSF1R", "FLT3", "KDR",
                 "FLT1", "FLT4", "MET", "MST1R", "RET", "ALK", "LTK", "ROS1", "NTRK1",
                 "NTRK2", "NTRK3", "EPHA2", "EPHA4", "EPHB2", "EPHB4", "TIE1", "TEK",
                 "DDR1", "DDR2", "AXL", "MERTK", "TYRO3", "MUSK", "ROR1", "ROR2",
                 "PTK2", "PTK2B"],
    "sh2_only": ["GRB2", "GRB7", "GRB10", "NCK1", "NCK2", "CRK", "CRKL", "SHC1",
                 "PTPN11", "PTPN6", "PLCG1", "PLCG2", "STAT1", "STAT3", "STAT5A",
                 "VAV1", "SH2B1", "SH2D1A", "SOCS3", "PIK3R1", "RASA1", "BLNK",
                 "LCP2", "SLA"],
    "negative": ["ACTB", "GAPDH", "HBB", "ALB", "TUBB", "CALM1", "LYZ", "MB",
                 "ENO1", "PGK1", "TPI1", "CA2"],
}

# Seed kinase domains: a few from each TK class.
SEED_GENES = ["SRC", "ABL1", "BTK", "CSK", "EGFR", "INSR", "FGFR1", "KIT", "MET", "EPHA2"]

URL = "https://rest.uniprot.org/uniprotkb/stream"


def fetch(genes):
    """Return dict gene -> (accession, domains_text, sequence)."""
    terms = []
    for g in genes:
        terms.append("gene_exact:" + g)
    query = "(" + " OR ".join(terms) + ") AND organism_id:9606 AND reviewed:true"
    params = urllib.parse.urlencode({
        "query": query,
        "fields": "accession,gene_primary,ft_domain,sequence",
        "format": "tsv",
    })
    text = urllib.request.urlopen(URL + "?" + params, timeout=60).read().decode()
    result = {}
    lines = text.splitlines()
    for line in lines[1:]:
        fields = line.split("\t")
        acc, gene, domains, seq = fields[0], fields[1], fields[2], fields[3]
        if gene in genes and gene not in result:
            result[gene] = (acc, domains, seq)
    return result


def parse_domains(text):
    """'DOMAIN 84..145; /note="SH3"; ...' -> list of (start, end, name)."""
    out = []
    for m in re.finditer(r'DOMAIN (\d+)\.\.(\d+); /note="([^"]*)"', text):
        out.append((int(m.group(1)), int(m.group(2)), m.group(3)))
    return out


def main():
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out_dir = os.path.join(repo, "accessory_test")
    os.makedirs(out_dir, exist_ok=True)

    db = []
    truth = []
    seeds = []
    for cls in GENES:
        found = fetch(GENES[cls])
        for gene in GENES[cls]:
            if gene not in found:
                sys.stderr.write("WARNING: %s not found\n" % gene)
                continue
            acc, dom_text, seq = found[gene]
            domains = parse_domains(dom_text)
            names = []
            for start, end, name in domains:
                names.append("%s:%d-%d" % (name, start, end))
            label = gene + "." + cls
            db.append((label, seq))
            truth.append((label, cls, acc, len(seq), ",".join(names)))
            if gene in SEED_GENES:
                kinase = None
                for start, end, name in domains:
                    if name == "Protein kinase" and kinase is None:
                        kinase = (start, end)
                if kinase is None:
                    sys.stderr.write("WARNING: no kinase domain for seed %s\n" % gene)
                else:
                    seeds.append((gene + ".kinase_domain", seq[kinase[0] - 1:kinase[1]]))

    ks_fasta.write_fasta(os.path.join(out_dir, "searchdb.fa"), db)
    ks_fasta.write_fasta(os.path.join(out_dir, "seed_seqs.fa"), seeds)
    f = open(os.path.join(out_dir, "truth.tsv"), "w")
    f.write("label\tclass\taccession\tlength\tuniprot_domains\n")
    for row in truth:
        f.write("%s\t%s\t%s\t%d\t%s\n" % row)
    f.close()
    sys.stderr.write("%d searchdb sequences, %d seeds\n" % (len(db), len(seeds)))


if __name__ == "__main__":
    main()
