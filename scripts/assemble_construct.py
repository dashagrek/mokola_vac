#!/usr/bin/env python3
"""Select non-overlapping epitopes and assemble the mRNA vaccine protein."""

import csv
from pathlib import Path

from Bio.SeqUtils.ProtParam import ProteinAnalysis

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"

# UniProt P00750 signal peptide, residues 1-22.
TPA_SIGNAL = "MDAMKRGLCCVLLLCGAVFVSP"
# UniProt P60022 mature beta-defensin 1, residues 33-68.
HBD1 = "DHYNCVSSGGQCLYSACPIFTKIQGTCYRGKAKCCK"
# Kreiter et al., J Immunol 2008, MITD.
MITD = "IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA"


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def overlaps(a, b, slack=0):
    if a["accession"] != b["accession"]:
        return False
    return not (int(a["end"]) + slack < int(b["start"]) or int(b["end"]) + slack < int(a["start"]))


def pick(rows, kind, n, cuts, blocked):
    chosen = []
    pool = [r for r in rows if r["kind"] == kind]
    reverse = kind == "B"

    def sort_key(row):
        rank = float(row["rank"])
        return (cuts[row["id"]], -rank if reverse else rank)

    pool.sort(key=sort_key)

    def free(row):
        if any(overlaps(row, prev) for prev in chosen):
            return False
        return not any(overlaps(row, prev) for prev in blocked)

    # First pass: one epitope per protein, fewest internal NetChop cuts, then rank.
    used_proteins = set()
    for row in pool:
        if row["protein"] in used_proteins:
            continue
        if not free(row):
            continue
        chosen.append(row)
        used_proteins.add(row["protein"])
        if len(chosen) == n:
            return chosen
    for row in pool:
        if row in chosen:
            continue
        if not free(row):
            continue
        chosen.append(row)
        if len(chosen) == n:
            break
    return chosen


def main():
    rows = read_tsv(RES / "safety_screen.tsv")
    passed = [
        r
        for r in rows
        if r["toxicity"] == "Non-Toxin" and r["allergenicity"] == "Non-Allergen"
    ]
    cut_rows = read_tsv(RES / "netchop_candidates.tsv")
    cuts = {row["id"]: int(row["internal_cuts_ge_0.5"]) for row in cut_rows}
    missing = [row["id"] for row in passed if row["id"] not in cuts]
    if missing:
        raise SystemExit("нет NetChop для: " + ", ".join(missing))
    htl = pick(passed, "HTL", 5, cuts, [])
    bcell = pick(passed, "B", 5, cuts, htl)
    ctl = pick(passed, "CTL", 5, cuts, htl + bcell)
    if min(len(ctl), len(htl), len(bcell)) < 5:
        raise SystemExit(f"not enough epitopes: CTL {len(ctl)} HTL {len(htl)} B {len(bcell)}")
    # Order chosen after checking all 120 CTL permutations: no TYLAAYYSF,
    # and 12 junction 9-mers with MHC I rank <= 0.5 instead of 14.
    ctl_order = ["SRSSGIFLW", "YSFKILRHI", "FRSIKMTYL", "RRLSHFRKL", "SYLAAAMHLF"]
    by_peptide = {row["peptide"]: row for row in ctl}
    if set(by_peptide) != set(ctl_order):
        raise SystemExit("выбранный набор CTL не совпал с порядком для стыков")
    ctl = [by_peptide[peptide] for peptide in ctl_order]

    selected = []
    for group in (ctl, htl, bcell):
        selected.extend(group)
    with (RES / "selected_epitopes.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(selected[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(selected)

    parts = [TPA_SIGNAL, HBD1, "EAAAK"]
    for i, row in enumerate(htl):
        parts.append(row["peptide"])
        if i < len(htl) - 1:
            parts.append("GPGPG")
    parts.append("KK")
    for i, row in enumerate(bcell):
        parts.append(row["peptide"])
        if i < len(bcell) - 1:
            parts.append("GPGPG")
    parts.append("KK")
    for i, row in enumerate(ctl):
        parts.append(row["peptide"])
        parts.append("AAY")
    parts.append(MITD)
    construct = "".join(parts)
    (RES / "construct.fasta").write_text(
        ">Mokola_mRNA_vaccine_protein\n" + construct + "\n"
    )
    (RES / "construct_parts.txt").write_text(
        "\n".join(
            [
                f"tPA_signal\t{TPA_SIGNAL}",
                f"HBD1\t{HBD1}",
                "linker\tEAAAK",
                *[f"HTL\t{r['protein']}\t{r['peptide']}" for r in htl],
                "linker\tKK",
                *[f"B\t{r['protein']}\t{r['peptide']}" for r in bcell],
                "linker\tKK",
                *[f"CTL\t{r['protein']}\t{r['peptide']}" for r in ctl],
                f"MITD\t{MITD}",
                f"length\t{len(construct)}",
            ]
        )
        + "\n"
    )

    analysis = ProteinAnalysis(construct)
    helix, turn, sheet = analysis.secondary_structure_fraction()
    props = {
        "length": len(construct),
        "molecular_weight": round(analysis.molecular_weight(), 2),
        "aromaticity": round(analysis.aromaticity(), 4),
        "instability_index": round(analysis.instability_index(), 2),
        "isoelectric_point": round(analysis.isoelectric_point(), 2),
        "gravy": round(analysis.gravy(), 3),
        "helix_fraction": round(helix, 3),
        "turn_fraction": round(turn, 3),
        "sheet_fraction": round(sheet, 3),
    }
    with (RES / "protparam.tsv").open("w") as handle:
        handle.write("property\tvalue\n")
        for key, value in props.items():
            handle.write(f"{key}\t{value}\n")
    print(construct)
    print(props)
    print("CTL", [r["peptide"] for r in ctl])
    print("HTL", [r["peptide"] for r in htl])
    print("B", [r["peptide"] for r in bcell])


if __name__ == "__main__":
    main()
