#!/usr/bin/env python3
"""Draw a pattern-stratified sample of PubChem (Title, SMILES) pairs for name2struct.

Usage:
    zcat CID-Title-SMILES.tsv.gz | python3 -I name2struct/tools/pubchem_sample.py \
        [--every 10] [--per 600] [--seed 1] [--iupac smiles2iupac_iupacname_failures.tsv] > sample.tsv

Input on stdin: PubChem's "CID<TAB>Title<TAB>SMILES" dump (header line allowed).
Every --every'th line is looked at; its title is put in the first pattern bucket
whose regex matches, and each bucket keeps a seeded reservoir of --per rows.
--iupac adds PubChem's own computed IUPAC names (column PubChem_IUPACName) as the
bucket "pubchem_iupac".

Output: "bucket<TAB>cid<TAB>name<TAB>smiles", sorted by bucket then CID, so the
same input and seed always give the same file. No OPSIN output is involved:
the reference structure is PubChem's own SMILES.
"""
import argparse
import random
import re
import sys

# Order matters: the first match wins, so the more specific patterns go first.
BUCKETS = [
    ("isotope", re.compile(r"\((?:2H|3H|1[1-4]C|1[3-5]N|1[7-8]O|18F|\d{2,3}(?:I|S|P|Cl|Br|Se))\d*\)|deuterio|tritio")),
    ("lambda", re.compile(r"λ|lambda")),
    ("cas_inverted", re.compile(r"^[A-Z][a-z]+(?:[a-z\d\[\],-]*)?, [\w(),'\[\]-]+-(?:,|$)")),
    ("multi_component", re.compile(r";|\b(?:hydrochloride|hydrobromide|hydrate|salt|compound with)\b", re.I)),
    ("vonbaeyer", re.compile(r"cyclo\[\d+\.\d+\.\d+")),
    ("spiro", re.compile(r"spiro\[")),
    ("ring_assembly", re.compile(r"\d+,\d+'-(?:bi|ter|quater)|\bbi(?:phenyl|pyridin|naphthalen|thiophen)", re.I)),
    ("fused", re.compile(r"\[\d+(?:,\d+)*-[a-z]\]|\[[a-z](?:,[a-z])+\]|\[\d+(?:,\d+)*'?:[\d,]+-[a-z]\]")),
    ("stereo", re.compile(r"\((?:\d+[a-z]?'*[RSEZ]\*?,?)+\)|\((?:[RSEZ],?)+\)|\b(?:cis|trans|rel|rac)-|\([+-]\)")),
    ("charged", re.compile(r"(?:ium|uide|olate)\b|(?:chlor|brom|iod|fluor|sulf|hydrox|ox|az|cyan)ide$", re.I)),
    ("hydro", re.compile(r"hydro")),
    ("acid", re.compile(r"\bacid\b", re.I)),
    ("ester_salt_word", re.compile(r"^[\w(),'\[\]-]+ [\w(),'\[\]-]+ate$")),
    ("class_word", re.compile(r" (?:ether|ketone|sulfide|sulfone|sulfoxide|oxide|anhydride|cyanide|halide|chloride|bromide|alcohol)\b", re.I)),
    ("prefix_locant", re.compile(r"^\d+(?:,\d+)*-[A-Za-z]+(?:ane|ene|yne|ol|one)$", re.I)),
    ("ring_ys", re.compile(r"(?:pyri|pyrimi|imida|pyra|thia|oxa|tria|tetra)z|furan|thiophen|indol|quinolin|morpholin|piperid|piperazin")),
    ("simple_systematic", re.compile(r"\d-|yl|ane\b|ene\b|ol\b|one\b|amine|amide|nitrile|al\b")),
    ("trivial", re.compile(r"^[A-Z][a-z]+(?: [a-z]+)?$")),
]
SKIP = re.compile(r"^(?:CID \d+|SCHEMBL|Schembl|ZINC|CHEMBL|AKOS|MFCD|DTXSID|NSC\b|BRN\b|EINECS|UNII)|^[A-Z0-9-]+$")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--every", type=int, default=10)
    ap.add_argument("--per", type=int, default=600)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--iupac")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    res = {b: [] for b, _ in BUCKETS}
    seen = {b: 0 for b, _ in BUCKETS}
    for i, line in enumerate(sys.stdin):
        if i % a.every:
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 3 or not parts[0].isdigit():
            continue
        cid, title, smi = parts
        if not smi or SKIP.search(title) or len(title) > 160:
            continue
        for b, rx in BUCKETS:
            if rx.search(title):
                seen[b] += 1
                r = res[b]
                if len(r) < a.per:
                    r.append((int(cid), title, smi))
                else:
                    j = rng.randrange(seen[b])
                    if j < a.per:
                        r[j] = (int(cid), title, smi)
                break
    out = sys.stdout
    for b, _ in BUCKETS:
        for cid, t, s in sorted(res[b]):
            out.write(f"{b}\t{cid}\t{t}\t{s}\n")
    if a.iupac:
        rows = []
        with open(a.iupac, encoding="utf-8") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            ci, ni, si = hdr.index("CID"), hdr.index("PubChem_IUPACName"), hdr.index("SMILES")
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) > max(ci, ni, si) and p[ni] and p[si]:
                    rows.append((int(p[ci]), p[ni], p[si]))
        rng.shuffle(rows)
        for cid, t, s in sorted(rows[: a.per * 2]):
            out.write(f"pubchem_iupac\t{cid}\t{t}\t{s}\n")
    print("seen per bucket: " + ", ".join(f"{b}={n}" for b, n in seen.items()), file=sys.stderr)


if __name__ == "__main__":
    main()
