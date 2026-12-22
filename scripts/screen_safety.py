#!/usr/bin/env python3
"""Shortlist epitope candidates and screen allergenicity and toxicity."""

import csv
import re
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
SHORT = RES / "shortlist.tsv"
SAFE = RES / "safety_screen.tsv"


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def shortlist():
    rows = []
    seen = set()

    def add(kind, row, peptide, start, end):
        if peptide in seen or not peptide:
            return
        seen.add(peptide)
        rows.append(
            {
                "id": f"{kind}_{len(rows)+1:03d}",
                "kind": kind,
                "protein": row["protein"],
                "accession": row["accession"],
                "start": start,
                "end": end,
                "peptide": peptide,
                "allele": row.get("allele", ""),
                "rank": row.get("rank", row.get("mean_votes", "")),
            }
        )

    ctl = read_tsv(RES / "ctl_binders.tsv")
    htl = read_tsv(RES / "htl_binders.tsv")
    for protein in "NPMGL":
        taken = 0
        for row in ctl:
            if row["protein"] != protein:
                continue
            add("CTL", row, row["peptide"], row["start"], row["end"])
            taken += 1
            if taken == 8:
                break
        taken = 0
        for row in htl:
            if row["protein"] != protein:
                continue
            add("HTL", row, row["peptide"], row["start"], row["end"])
            taken += 1
            if taken == 6:
                break

    for row in read_tsv(RES / "bcell_regions.tsv"):
        pep = row["peptide"]
        start = int(row["start"])
        if len(pep) > 16:
            pep = pep[:16]
            end = start + 15
        else:
            end = int(row["end"])
        if len(pep) < 8:
            continue
        add("B", row, pep, start, end)

    with SHORT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["id", "kind", "protein", "accession", "start", "end", "peptide", "allele", "rank"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)
    return rows


def curl_form(url, fields, cookie=None):
    cmd = ["curl", "-sS", "-L", "-A", "Mozilla/5.0", "--max-time", "120"]
    if cookie:
        cmd.extend(["-b", str(cookie), "-c", str(cookie)])
    for key, value in fields:
        cmd.extend(["-F", f"{key}={value}"])
    cmd.append(url)
    proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return proc.stdout


def toxinpred(rows):
    fasta = "\n".join(f">{r['id']}\n{r['peptide']}" for r in rows)
    cookie = Path("/tmp/mokola_toxin.ck")
    html = curl_form(
        "https://webs.iiitd.edu.in/raghava/toxinpred/multiple_test.php",
        [("seq", fasta), ("method", "1"), ("eval", "10"), ("thval", "0.0")],
        cookie,
    )
    match = re.search(r"ran=(\d+)", html)
    if not match:
        raise RuntimeError("ToxinPred did not return a result id")
    time.sleep(1)
    result = subprocess.run(
        [
            "curl",
            "-sS",
            "-A",
            "Mozilla/5.0",
            "-b",
            str(cookie),
            f"https://webs.iiitd.edu.in/raghava/toxinpred/multi_submitfreq_S.php?ran={match.group(1)}",
        ],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    (RES / "raw" / "toxinpred.html").write_text(result)
    calls = {}
    for sid, peptide, score, call in re.findall(
        r"<td align=center>([^<]+)</td><td align=center><a [^>]+>([A-Z]+)</a></td><td align=center>([^<]+)</td><td align=center>([^<]+)</td>",
        result,
    ):
        calls[sid] = {"toxin_score": score, "toxicity": call, "peptide": peptide}
    return calls


def algpred(rows):
    fasta = "\n".join(f">{r['id']}\n{r['peptide']}" for r in rows)
    html = curl_form(
        "https://webs.iiitd.edu.in/raghava/algpred2/batch_action.php",
        [("seq", fasta), ("terminus", "4"), ("svm_th", "0.3"), ("submit", "Submit")],
    )
    (RES / "raw" / "algpred2.html").write_text(html)
    calls = {}
    for sid, ml, merci, blast, hybrid, call in re.findall(
        r"<tr><td>([^<]+)</td><td>([^<]+)</td><td>([^<]+)</td><td>([^<]+)</td><td>([^<]+)</td><td>([^<]+)",
        html,
    ):
        calls[sid] = {
            "algpred_ml": ml,
            "algpred_hybrid": hybrid,
            "allergenicity": call.strip(),
        }
    return calls


def main():
    rows = shortlist()
    print(f"shortlist {len(rows)}", flush=True)
    tox = toxinpred(rows)
    print(f"toxin calls {len(tox)}", flush=True)
    alg = algpred(rows)
    print(f"algpred calls {len(alg)}", flush=True)
    out = []
    for row in rows:
        item = dict(row)
        item.update(tox.get(row["id"], {"toxin_score": "", "toxicity": "missing"}))
        item.update(
            alg.get(
                row["id"],
                {"algpred_ml": "", "algpred_hybrid": "", "allergenicity": "missing"},
            )
        )
        out.append(item)
    fields = [
        "id",
        "kind",
        "protein",
        "accession",
        "start",
        "end",
        "peptide",
        "allele",
        "rank",
        "toxin_score",
        "toxicity",
        "algpred_ml",
        "algpred_hybrid",
        "allergenicity",
    ]
    with SAFE.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(out)
    passed = [
        r
        for r in out
        if r["toxicity"] == "Non-Toxin" and r["allergenicity"] == "Non-Allergen"
    ]
    print(f"passed safety {len(passed)}")


if __name__ == "__main__":
    main()
