#!/usr/bin/env python3
"""Collect MHC binders and consensus linear B-cell regions."""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "results" / "raw"
OUT = ROOT / "results"
FASTA = ROOT / "data" / "mokola_proteins.fasta"

PROTEIN = {
    "YP_142350.1": "N",
    "YP_142351.1": "P",
    "YP_142352.1": "M",
    "YP_142353.1": "G",
    "YP_142354.1": "L",
}


def read_fasta(path):
    records = {}
    name = None
    seq = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name:
                records[name] = "".join(seq)
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line.strip())
    if name:
        records[name] = "".join(seq)
    return records


def best_mhc(path, rank_key, cutoff):
    best = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rank = float(row[rank_key])
            if rank > cutoff:
                continue
            pep = row["peptide"]
            prev = best.get(pep)
            if prev is None or rank < prev["rank"]:
                best[pep] = {
                    "peptide": pep,
                    "rank": rank,
                    "allele": row["allele"],
                    "start": row["start"],
                    "end": row["end"],
                    "score": row["score"],
                }
    return sorted(best.values(), key=lambda r: (r["rank"], r["peptide"]))


def residue_calls(path, n, positive=None, score_cutoff=None, position_base=0):
    calls = [False] * n
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            idx = int(row["Position"]) - position_base
            if idx < 0 or idx >= n:
                continue
            if score_cutoff is None:
                calls[idx] = row["Assignment"].strip() in positive
            else:
                calls[idx] = float(row["Score"]) >= score_cutoff
    return calls


def b_regions(acc, seq):
    n = len(seq)
    bepi2 = residue_calls(RAW / f"{acc}_Bepipred-2_0.tsv", n, {"E"}, position_base=0)
    bepi1 = residue_calls(RAW / f"{acc}_Bepipred.tsv", n, {"E"}, position_base=1)
    kol = residue_calls(
        RAW / f"{acc}_Kolaskar-Tongaonkar.tsv", n, score_cutoff=1.0, position_base=1
    )
    n = len(seq)
    votes = []
    for i in range(n):
        votes.append(sum((bepi2[i], bepi1[i], kol[i])))
    regions = []
    i = 0
    while i < n:
        if votes[i] >= 2:
            j = i
            while j < n and votes[j] >= 2:
                j += 1
            if j - i >= 8:
                regions.append((i + 1, j, seq[i:j], sum(votes[i:j]) / (j - i)))
            i = j
        else:
            i += 1
    regions.sort(key=lambda r: (-r[3], -(r[1] - r[0] + 1)))
    return regions


def write_tsv(path, rows, fields):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    seqs = read_fasta(FASTA)
    ctl = []
    htl = []
    bcell = []
    for acc, seq in seqs.items():
        for row in best_mhc(RAW / f"{acc}_mhci.tsv", "percentile_rank", 0.5):
            ctl.append({"protein": PROTEIN[acc], "accession": acc, **row})
        for row in best_mhc(RAW / f"{acc}_mhcii.tsv", "rank", 2.0):
            htl.append({"protein": PROTEIN[acc], "accession": acc, **row})
        for start, end, pep, mean_votes in b_regions(acc, seq):
            bcell.append(
                {
                    "protein": PROTEIN[acc],
                    "accession": acc,
                    "start": start,
                    "end": end,
                    "peptide": pep,
                    "length": len(pep),
                    "mean_votes": f"{mean_votes:.2f}",
                }
            )
    ctl.sort(key=lambda r: (r["rank"], r["protein"], r["peptide"]))
    htl.sort(key=lambda r: (r["rank"], r["protein"], r["peptide"]))
    write_tsv(
        OUT / "ctl_binders.tsv",
        ctl,
        ["protein", "accession", "peptide", "start", "end", "allele", "rank", "score"],
    )
    write_tsv(
        OUT / "htl_binders.tsv",
        htl,
        ["protein", "accession", "peptide", "start", "end", "allele", "rank", "score"],
    )
    write_tsv(
        OUT / "bcell_regions.tsv",
        bcell,
        ["protein", "accession", "start", "end", "length", "mean_votes", "peptide"],
    )
    print(f"CTL {len(ctl)} HTL {len(htl)} B regions {len(bcell)}")


if __name__ == "__main__":
    main()
