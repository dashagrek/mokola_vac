#!/usr/bin/env python3
"""Optimize the vaccine coding sequence for human codon usage."""

from collections import defaultdict
from math import exp, log
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"

# Kazusa Homo sapiens, frequencies per thousand. https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=9606
FREQ = {
    "TTT": 17.6, "TTC": 20.3, "TTA": 7.7, "TTG": 12.9,
    "CTT": 13.2, "CTC": 19.6, "CTA": 7.2, "CTG": 39.6,
    "ATT": 16.0, "ATC": 20.8, "ATA": 7.5, "ATG": 22.0,
    "GTT": 11.0, "GTC": 14.5, "GTA": 7.1, "GTG": 28.1,
    "TCT": 15.2, "TCC": 17.7, "TCA": 12.2, "TCG": 4.4, "AGT": 12.1, "AGC": 19.5,
    "CCT": 17.5, "CCC": 19.8, "CCA": 16.9, "CCG": 6.9,
    "ACT": 13.1, "ACC": 18.9, "ACA": 15.1, "ACG": 6.1,
    "GCT": 18.4, "GCC": 27.7, "GCA": 15.8, "GCG": 7.4,
    "TAT": 12.2, "TAC": 15.3, "TAA": 1.0, "TAG": 0.8, "TGA": 1.6,
    "CAT": 10.9, "CAC": 15.1, "CAA": 12.3, "CAG": 34.2,
    "AAT": 17.0, "AAC": 19.1, "AAA": 24.4, "AAG": 31.9,
    "GAT": 21.8, "GAC": 25.1, "GAA": 29.0, "GAG": 39.6,
    "TGT": 10.6, "TGC": 12.6, "TGG": 13.2,
    "CGT": 4.5, "CGC": 10.4, "CGA": 6.2, "CGG": 11.4, "AGA": 12.2, "AGG": 12.0,
    "GGT": 10.8, "GGC": 22.2, "GGA": 16.5, "GGG": 16.5,
}

CODON = {
    "A": "GCC", "C": "TGC", "D": "GAC", "E": "GAG", "F": "TTC",
    "G": "GGC", "H": "CAC", "I": "ATC", "K": "AAG", "L": "CTG",
    "M": "ATG", "N": "AAC", "P": "CCC", "Q": "CAG", "R": "AGA",
    "S": "AGC", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAC",
}

AA = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "AGT": "S", "AGC": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate(dna):
    return "".join(AA[dna[i:i + 3]] for i in range(0, len(dna) - 3, 3))


def cai(dna):
    by_aa = defaultdict(list)
    for codon, freq in FREQ.items():
        if codon in AA:
            by_aa[AA[codon]].append(freq)
    weights = []
    for i in range(0, len(dna) - 3, 3):
        codon = dna[i:i + 3]
        aa = AA[codon]
        if aa in ("M", "W"):
            continue
        weights.append(FREQ[codon] / max(by_aa[aa]))
    return exp(sum(log(w) for w in weights) / len(weights))


def gc_percent(dna):
    return 100.0 * (dna.count("G") + dna.count("C")) / len(dna)


def synonymous(aa):
    codons = [codon for codon, coded in AA.items() if coded == aa]
    best = max(FREQ[codon] for codon in codons)
    return sorted(codons, key=lambda codon: FREQ[codon], reverse=True), best


def optimize(protein):
    codons = [CODON[aa] for aa in protein]
    # Most frequent codons give CAI 1, but GC is high. Lower GC toward 60%
    # by swapping to the next frequent codon while relative adaptiveness stays >= 0.6.
    changed = True
    while changed and gc_percent("".join(codons) + "TAA") > 60:
        changed = False
        best_swap = None
        for i, aa in enumerate(protein):
            options, best = synonymous(aa)
            current = codons[i]
            current_gc = current.count("G") + current.count("C")
            for codon in options:
                if codon == current:
                    continue
                if FREQ[codon] / best < 0.6:
                    continue
                new_gc = codon.count("G") + codon.count("C")
                if new_gc >= current_gc:
                    continue
                trial = codons[:]
                trial[i] = codon
                trial_gc = gc_percent("".join(trial) + "TAA")
                trial_cai = cai("".join(trial) + "TAA")
                score = (trial_gc, -trial_cai)
                if best_swap is None or score < best_swap[0]:
                    best_swap = (score, i, codon)
        if best_swap and best_swap[0][0] < gc_percent("".join(codons) + "TAA"):
            _, i, codon = best_swap
            codons[i] = codon
            changed = True
    return "".join(codons) + "TAA"


def main():
    protein = (RES / "construct.fasta").read_text().splitlines()[1].strip()
    cds = optimize(protein)
    if translate(cds) != protein:
        raise SystemExit("обратная трансляция не совпала с белком")
    (RES / "construct_cds.fasta").write_text(
        ">Mokola_mRNA_vaccine_CDS\n" + cds + "\n"
    )
    lines = [
        "Codon optimization",
        "Host: Homo sapiens",
        "Table: Kazusa, species 9606, frequencies per thousand",
        "Method: most frequent codon, then synonymous swaps that lower GC toward 60%",
        "Swap kept only if codon frequency is at least 0.6 of the best codon for that amino acid",
        "Stop codon: TAA",
        "Input: results/construct.fasta",
        f"Protein length: {len(protein)}",
        f"CDS length including stop: {len(cds)}",
        f"CAI: {cai(cds):.3f}",
        f"GC: {gc_percent(cds):.2f}%",
        "Translation matches results/construct.fasta",
    ]
    (RES / "codon_optimization.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
