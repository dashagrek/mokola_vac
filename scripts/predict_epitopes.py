#!/usr/bin/env python3
"""Predict MHC-I, MHC-II and linear B-cell epitopes with the IEDB API."""

import csv
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FASTA = ROOT / "data" / "mokola_proteins.fasta"
PANEL = ROOT / "data" / "hla_panel.tsv"
OUT = ROOT / "results" / "raw"
OUT.mkdir(parents=True, exist_ok=True)

MHCI = "https://tools-cluster-interface.iedb.org/tools_api/mhci/"
MHCII = "https://tools-cluster-interface.iedb.org/tools_api/mhcii/"
BCELL = "https://tools-cluster-interface.iedb.org/tools_api/bcell/"


def read_fasta(path):
    records = []
    name = None
    seq = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name:
                records.append((name, "".join(seq)))
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line.strip())
    if name:
        records.append((name, "".join(seq)))
    return records


def post(url, data, timeout=600):
    cmd = ["curl", "-sS", "--max-time", str(timeout), "-X", "POST", url]
    for key, value in data.items():
        cmd.extend(["--data-urlencode", f"{key}={value}"])
    for attempt in range(4):
        try:
            proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
            text = proc.stdout
            if text.startswith("allele") or text.startswith("Position"):
                return text
            raise RuntimeError(text[:400])
        except Exception as exc:
            if attempt == 3:
                raise
            print(f"retry {attempt + 1}: {exc}")
            time.sleep(8 * (attempt + 1))
    raise RuntimeError("unreachable")


def panel():
    rows = list(csv.DictReader(PANEL.open(), delimiter="\t"))
    class_i = [r["iedb_name"] for r in rows if r["class"] == "I"]
    class_ii = [r["iedb_name"] for r in rows if r["class"] == "II"]
    return class_i, class_ii


def main():
    class_i, class_ii = panel()
    proteins = read_fasta(FASTA)
    for acc, seq in proteins:
        print(f"MHC-I {acc} {len(seq)}", flush=True)
        alleles = []
        lengths = []
        for allele in class_i:
            for length in (9, 10):
                alleles.append(allele)
                lengths.append(str(length))
        text = post(
            MHCI,
            {
                "method": "netmhcpan_el-4.1",
                "sequence_text": seq,
                "allele": ",".join(alleles),
                "length": ",".join(lengths),
            },
        )
        (OUT / f"{acc}_mhci.tsv").write_text(text)

        print(f"MHC-II {acc}", flush=True)
        text = post(
            MHCII,
            {
                "method": "netmhciipan_el-4.3",
                "sequence_text": seq,
                "allele": ",".join(class_ii),
                "length": "15",
            },
        )
        (OUT / f"{acc}_mhcii.tsv").write_text(text)

        for method in ("Bepipred-2.0", "Bepipred", "Kolaskar-Tongaonkar"):
            print(f"B-cell {method} {acc}", flush=True)
            text = post(BCELL, {"method": method, "sequence_text": seq})
            safe = method.replace(".", "_")
            (OUT / f"{acc}_{safe}.tsv").write_text(text)
    print("done")


if __name__ == "__main__":
    main()
