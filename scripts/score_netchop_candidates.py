#!/usr/bin/env python3
"""Score safe epitopes with NetChop 3.1 C-term 3.0, using the construct linkers as flanks."""

import csv
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
RAW = RES / "raw"
FLANK = {"CTL": "AAY", "HTL": "GPGPG", "B": "GPGPG"}


def curl(args):
    return subprocess.run(
        ["curl", "-sS", "-L", "-A", "Mozilla/5.0", *args],
        check=True,
        capture_output=True,
        text=True,
    ).stdout


def main():
    rows = list(csv.DictReader((RES / "safety_screen.tsv").open(), delimiter="\t"))
    safe = [
        row
        for row in rows
        if row["toxicity"] == "Non-Toxin" and row["allergenicity"] == "Non-Allergen"
    ]
    fasta = RAW / "netchop_candidates.fasta"
    fasta.write_text(
        "".join(
            f">{row['id']}\n{FLANK[row['kind']]}{row['peptide']}{FLANK[row['kind']]}\n"
            for row in safe
        )
    )
    submit = subprocess.run(
        [
            "curl",
            "-sS",
            "-L",
            "-A",
            "Mozilla/5.0",
            "-D",
            "-",
            "-F",
            "configfile=/var/www/services/services/NetChop-3.1/webface.cf",
            "-F",
            "SEQPASTE=",
            "-F",
            f"SEQSUB=@{fasta};type=text/plain",
            "-F",
            "method=0",
            "-F",
            "thresh=0.5",
            "https://services.healthtech.dtu.dk/cgi-bin/webface2.cgi",
        ],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    job = re.search(r"jobid=([0-9A-Fa-f]+)", submit)
    if not job:
        raise SystemExit("NetChop не вернул номер задания для кандидатов")
    jobid = job.group(1)
    text = ""
    for _ in range(40):
        text = curl(
            [
                f"https://services.healthtech.dtu.dk/cgi-bin/webface2.cgi?jobid={jobid}&wait=20"
            ]
        )
        if "Failed run" in text:
            raise SystemExit("NetChop завершился ошибкой на кандидатах")
        if "Protein name" in text and text.count("Protein name") >= len(safe):
            break
        time.sleep(5)
    else:
        raise SystemExit("NetChop не отдал таблицу кандидатов")

    scores = defaultdict(list)
    for line in text.splitlines():
        match = re.match(r"^\s*(\d+)\s+([A-Z])\s+([S.])\s+([0-9.]+)\s+(\S+)", line)
        if match:
            pos, aa, call, score, ident = match.groups()
            scores[ident].append((int(pos), aa, call, float(score)))

    RAW.mkdir(parents=True, exist_ok=True)
    (RAW / "netchop_candidates_flanked.txt").write_text(text)
    out = RES / "netchop_candidates.tsv"
    with out.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "id",
                "kind",
                "protein",
                "start",
                "end",
                "peptide",
                "allele",
                "rank",
                "flanks",
                "internal_cuts_ge_0.5",
                "max_internal_score",
                "min_internal_score",
                "cterm_score",
                "internal_sites",
            ]
        )
        for row in safe:
            flank = FLANK[row["kind"]]
            scored = scores[row["id"]]
            peptide = row["peptide"]
            start = len(flank) + 1
            end = len(flank) + len(peptide)
            observed = "".join(aa for _, aa, _, _ in scored[start - 1 : end])
            if observed != peptide:
                raise SystemExit(f"NetChop вернул другую последовательность для {row['id']}")
            internal = scored[start - 1 : end - 1]
            cuts = [
                (pos - len(flank), aa, score)
                for pos, aa, call, score in internal
                if score >= 0.5
            ]
            sites = ",".join(f"{aa}{pos}:{score:.3f}" for pos, aa, score in cuts) or "-"
            writer.writerow(
                [
                    row["id"],
                    row["kind"],
                    row["protein"],
                    row["start"],
                    row["end"],
                    peptide,
                    row["allele"],
                    row["rank"],
                    f"{flank}-{flank}",
                    len(cuts),
                    f"{max(score for _, _, _, score in internal):.3f}",
                    f"{min(score for _, _, _, score in internal):.3f}",
                    f"{scored[end - 1][3]:.3f}",
                    sites,
                ]
            )
    print(f"NetChop candidates job {jobid}: {len(safe)} peptides")


if __name__ == "__main__":
    main()
