#!/usr/bin/env bash
# Сборка белковой последовательности вакцины и кодирующей ДНК.
# Запуск из корня проекта:
#   bash scripts/construct.sh
#
# Белки NCBI, панель HLA, IEDB, ToxinPred, AlgPred 2.0, NetChop кандидатов,
# сборка results/construct.fasta, проверка стыков и NetChop цепи,
# оптимизация results/construct_cds.fasta.

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
PYTHON="${PYTHON:-python3}"

need() {
  command -v "$1" >/dev/null 2>&1 || {
    echo "Нужна программа: $1" >&2
    exit 1
  }
}

need curl
need "$PYTHON"

"$PYTHON" - << 'PY'
import importlib.util
import subprocess
import sys

def ensure(module, pip_name, extra=None):
    if importlib.util.find_spec(module) is not None:
        return
    cmd = [sys.executable, "-m", "pip", "install", "--user"]
    if extra:
        cmd.extend(extra)
    cmd.append(pip_name)
    print("Ставлю", pip_name, flush=True)
    subprocess.check_call(cmd)

ensure("Bio", "biopython")
PY

mkdir -p data results/raw structures
run_sequence() {
  echo "== Последовательности NCBI =="
  curl -fsSL \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=YP_142350.1,YP_142351.1,YP_142352.1,YP_142353.1,YP_142354.1&rettype=fasta&retmode=text" \
    -o data/mokola_proteins.fasta

  echo "== Частоты AFND =="
  curl -fsSL -o data/afnd.tsv \
    "https://raw.githubusercontent.com/slowkow/allelefrequencies/master/afnd.tsv"

  echo "== Панель HLA =="
  "$PYTHON" - << 'PY'
import csv
from collections import defaultdict
from pathlib import Path

genes_i = ["A", "B", "C"]
genes_ii = ["DRB1", "DQB1", "DPB1"]
data = defaultdict(lambda: defaultdict(dict))
pop_n = {}
with open("data/afnd.tsv") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["group"] != "hla":
            continue
        gene = row["gene"]
        if gene not in set(genes_i + genes_ii):
            continue
        allele = row["allele"]
        if "*" not in allele or allele.count(":") != 1:
            continue
        parts = allele.split("*", 1)[1].split(":")
        if len(parts) != 2 or not parts[0].isdigit() or not parts[1].isdigit():
            continue
        try:
            freq = float(row["alleles_over_2n"])
            n = int(float(row["n"]))
        except ValueError:
            continue
        if n < 100 or not (0 <= freq <= 1):
            continue
        data[row["population"]][gene][allele] = freq
        pop_n[row["population"]] = max(pop_n.get(row["population"], 0), n)

def locus_freqs(genes):
    typed = {gene: [] for gene in genes}
    for pop, gmap in data.items():
        n = pop_n[pop]
        for gene in genes:
            if gene in gmap and sum(gmap[gene].values()) >= 0.5:
                typed[gene].append((n, gmap[gene]))
    freqs = {}
    locus_of = {}
    for gene, rows in typed.items():
        alleles = set()
        for n, amap in rows:
            alleles.update(amap)
        den = sum(n for n, _ in rows)
        for allele in alleles:
            num = sum(amap.get(allele, 0.0) * n for n, amap in rows)
            freqs[allele] = num / den
            locus_of[allele] = gene
    return freqs, locus_of

def phenotype(freq):
    freq = min(max(freq, 0.0), 1.0)
    return 1 - (1 - freq) ** 2

def coverage(selected, freqs, locus_of, genes):
    uncovered = 1.0
    for gene in genes:
        freq = sum(freqs[allele] for allele in selected if locus_of[allele] == gene)
        uncovered *= 1 - phenotype(freq)
    return 1 - uncovered

def greedy(genes, k=10):
    freqs, locus_of = locus_freqs(genes)
    selected = []
    rows = []
    for _ in range(k):
        best = None
        best_cov = -1
        for allele in freqs:
            if allele in selected:
                continue
            cov = coverage(selected + [allele], freqs, locus_of, genes)
            if cov > best_cov:
                best_cov = cov
                best = allele
        selected.append(best)
        rows.append((best, locus_of[best], freqs[best], best_cov))
    return rows

dq_pair = {
    "DQB1*03:01": "HLA-DQA1*05:01/DQB1*03:01",
    "DQB1*03:02": "HLA-DQA1*03:01/DQB1*03:02",
}

def iedb_name(allele, locus):
    if locus in {"A", "B", "C"}:
        return f"HLA-{allele}"
    if locus == "DQB1":
        if allele not in dq_pair:
            raise SystemExit(f"Нет пары DQA1 для {allele}")
        return dq_pair[allele]
    if locus == "DPB1":
        return f"HLA-DPA1*01:03/{allele}"
    raise SystemExit(f"Неожиданный локус {locus} для {allele}")

def locus_label(locus):
    return {"DQB1": "DQ", "DPB1": "DP"}.get(locus, locus)

out = Path("data/hla_panel.tsv")
with out.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "class", "rank", "allele", "iedb_name", "locus",
        "allele_frequency", "cumulative_coverage",
    ])
    for klass, genes in (("I", genes_i), ("II", genes_ii)):
        for rank, (allele, locus, freq, cov) in enumerate(greedy(genes), 1):
            writer.writerow([
                klass, rank, allele, iedb_name(allele, locus), locus_label(locus),
                f"{freq:.4f}", f"{cov:.4f}",
            ])
print(out.read_text())
PY

  echo "== IEDB: MHC I, MHC II, B-клеточные методы =="
  "$PYTHON" scripts/predict_epitopes.py
  "$PYTHON" scripts/select_candidates.py

  echo "== ToxinPred и AlgPred 2.0, короткая выборка =="
  "$PYTHON" scripts/screen_safety.py

  echo "== Добор 40 HTL =="
  "$PYTHON" - << 'PY'
import csv, re, subprocess, time
from pathlib import Path

root = Path(".")
screened = {
    row["peptide"]
    for row in csv.DictReader((root / "results/safety_screen.tsv").open(), delimiter="\t")
}
htl = list(csv.DictReader((root / "results/htl_binders.tsv").open(), delimiter="\t"))
extra = []
seen = set()
for row in htl:
    peptide = row["peptide"]
    if peptide in screened or peptide in seen:
        continue
    seen.add(peptide)
    extra.append(row)
extra = extra[:40]
fasta = "\n".join(f">X{i:03d}\n{row['peptide']}" for i, row in enumerate(extra, 1))
cookie = Path("/tmp/mokola_toxin_extra.ck")
html = subprocess.run(
    [
        "curl", "-sS", "-L", "-A", "Mozilla/5.0",
        "-b", str(cookie), "-c", str(cookie),
        "-F", f"seq={fasta}", "-F", "method=1", "-F", "eval=10", "-F", "thval=0.0",
        "https://webs.iiitd.edu.in/raghava/toxinpred/multiple_test.php",
    ],
    check=True, capture_output=True, text=True,
).stdout
ran = re.search(r"ran=(\d+)", html)
if not ran:
    raise SystemExit("ToxinPred не вернул номер задания для добора HTL")
time.sleep(1)
toxin_html = subprocess.run(
    [
        "curl", "-sS", "-A", "Mozilla/5.0", "-b", str(cookie),
        f"https://webs.iiitd.edu.in/raghava/toxinpred/multi_submitfreq_S.php?ran={ran.group(1)}",
    ],
    check=True, capture_output=True, text=True,
).stdout
toxin = {}
for sid, peptide, score, call in re.findall(
    r"<td align=center>([^<]+)</td><td align=center><a [^>]+>([A-Z]+)</a></td><td align=center>([^<]+)</td><td align=center>([^<]+)</td>",
    toxin_html,
):
    toxin[sid] = (score, call)
alg_html = subprocess.run(
    [
        "curl", "-sS", "-A", "Mozilla/5.0",
        "-F", f"seq={fasta}", "-F", "terminus=4", "-F", "svm_th=0.3", "-F", "submit=Submit",
        "https://webs.iiitd.edu.in/raghava/algpred2/batch_action.php",
    ],
    check=True, capture_output=True, text=True,
).stdout
alg = {}
for sid, ml, merci, blast, hybrid, call in re.findall(
    r"<tr><td>([^<]+)</td><td>([^<]+)</td><td>([^<]+)</td><td>([^<]+)</td><td>([^<]+)</td><td>([^<]+)",
    alg_html,
):
    alg[sid] = (ml, hybrid, call.strip())

path = root / "results/safety_screen.tsv"
existing = list(csv.DictReader(path.open(), delimiter="\t"))
fields = list(existing[0].keys())
added = 0
with path.open("a", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    for i, row in enumerate(extra, 1):
        sid = f"X{i:03d}"
        if sid not in toxin or sid not in alg:
            continue
        writer.writerow({
            "id": f"HTL_X{i:03d}",
            "kind": "HTL",
            "protein": row["protein"],
            "accession": row["accession"],
            "start": row["start"],
            "end": row["end"],
            "peptide": row["peptide"],
            "allele": row["allele"],
            "rank": row["rank"],
            "toxin_score": toxin[sid][0],
            "toxicity": toxin[sid][1],
            "algpred_ml": alg[sid][0],
            "algpred_hybrid": alg[sid][1],
            "allergenicity": alg[sid][2],
        })
        added += 1
print(f"добавлено HTL: {added}")
if added != len(extra):
    raise SystemExit("Добор HTL разобран не полностью")
PY

  echo "== NetChop кандидатов =="
  "$PYTHON" scripts/score_netchop_candidates.py

  echo "== Сборка белковой цепи =="
  "$PYTHON" scripts/assemble_construct.py

  echo "== Стыки линкеров =="
  "$PYTHON" - << 'PY'
import csv, subprocess
from pathlib import Path

root = Path(".")
seq = (root / "results/construct.fasta").read_text().splitlines()[1]
linkers = ["EAAAK", "GPGPG", "KK", "AAY"]
junctions_9 = set()
junctions_15 = set()
for linker in linkers:
    start = 0
    while True:
        i = seq.find(linker, start)
        if i < 0:
            break
        left = max(0, i - 8)
        right = min(len(seq), i + len(linker) + 8)
        window = seq[left:right]
        for k in range(0, len(window) - 8):
            pep = window[k:k + 9]
            abs_start = left + k
            abs_end = abs_start + 9
            if abs_start < i + len(linker) and abs_end > i and (abs_start < i or abs_end > i + len(linker)):
                junctions_9.add(pep)
        left15 = max(0, i - 14)
        right15 = min(len(seq), i + len(linker) + 14)
        window = seq[left15:right15]
        for k in range(0, max(0, len(window) - 14)):
            pep = window[k:k + 15]
            abs_start = left15 + k
            abs_end = abs_start + 15
            if abs_start < i + len(linker) and abs_end > i and (abs_start < i or abs_end > i + len(linker)):
                junctions_15.add(pep)
        start = i + 1

panel = list(csv.DictReader(open("data/hla_panel.tsv"), delimiter="\t"))
alleles_i = [row["iedb_name"] for row in panel if row["class"] == "I"]
alleles_ii = [row["iedb_name"] for row in panel if row["class"] == "II"]

def post(url, data):
    cmd = ["curl", "-sS", "--max-time", "300", "-X", "POST", url]
    for key, value in data.items():
        cmd.extend(["--data-urlencode", f"{key}={value}"])
    text = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    if not text.startswith("allele"):
        raise SystemExit(text[:400])
    return text

fasta9 = "\n".join(f">j{i}\n{pep}" for i, pep in enumerate(sorted(junctions_9)))
(root / "results/raw/junction_mhci.tsv").write_text(post(
    "https://tools-cluster-interface.iedb.org/tools_api/mhci/",
    {
        "method": "netmhcpan_el-4.1",
        "sequence_text": fasta9,
        "allele": ",".join(alleles_i),
        "length": ",".join(["9"] * len(alleles_i)),
    },
))
fasta15 = "\n".join(f">j{i}\n{pep}" for i, pep in enumerate(sorted(junctions_15)))
(root / "results/raw/junction_mhcii.tsv").write_text(post(
    "https://tools-cluster-interface.iedb.org/tools_api/mhcii/",
    {
        "method": "netmhciipan_el-4.3",
        "sequence_text": fasta15,
        "allele": ",".join(alleles_ii),
        "length": "15",
    },
))
mhci = list(csv.DictReader(open("results/raw/junction_mhci.tsv"), delimiter="\t"))
mhcii = list(csv.DictReader(open("results/raw/junction_mhcii.tsv"), delimiter="\t"))
print("junction MHC-I strong", sum(float(row["percentile_rank"]) <= 0.5 for row in mhci))
print("junction MHC-II strong", sum(float(row["rank"]) <= 2 for row in mhcii))
PY

  echo "== NetChop 3.1 цепи =="
  "$PYTHON" - << 'PY'
import csv, re, subprocess, time
from pathlib import Path

seq = Path("results/construct.fasta").read_text().splitlines()[1]
submit = subprocess.run(
    [
        "curl", "-sS", "-L", "-A", "Mozilla/5.0", "-D", "-",
        "--data-urlencode", "configfile=/var/www/services/services/NetChop-3.1/webface.cf",
        "--data-urlencode", f"SEQPASTE={seq}",
        "--data", "method=0",
        "--data", "thresh=0.5",
        "https://services.healthtech.dtu.dk/cgi-bin/webface2.cgi",
    ],
    check=True, capture_output=True, text=True,
).stdout
job = re.search(r"jobid=([0-9A-Fa-f]+)", submit)
if not job:
    raise SystemExit("NetChop не вернул номер задания")
jobid = job.group(1)
text = ""
for _ in range(40):
    text = subprocess.run(
        [
            "curl", "-sS", "-L", "-A", "Mozilla/5.0",
            f"https://services.healthtech.dtu.dk/cgi-bin/webface2.cgi?jobid={jobid}&wait=20",
        ],
        check=True, capture_output=True, text=True,
    ).stdout
    if "Failed run" in text:
        raise SystemExit("NetChop завершился ошибкой")
    if re.search(r"^\s*1\s+[A-Z]\s+", text, re.M):
        break
    time.sleep(5)
else:
    raise SystemExit("NetChop не отдал таблицу")

scores = {}
for pos, aa, call, score in re.findall(
    r"^\s*(\d+)\s+([A-Z])\s+([S.])\s+([0-9.]+)", text, re.M
):
    scores[int(pos)] = (aa, call, float(score))
if len(scores) != len(seq):
    raise SystemExit(f"NetChop вернул {len(scores)} остатков, в цепи {len(seq)}")

Path("results/raw/netchop_construct.txt").write_text(text)
selected = list(csv.DictReader(open("results/selected_epitopes.tsv"), delimiter="\t"))
lines = [
    "NetChop 3.1 C-term 3.0, threshold 0.5",
    f"Job: {jobid}",
    "Sequence: results/construct.fasta",
    f"Cleavage sites: {sum(call == 'S' for _, call, _ in scores.values())} of {len(seq)} residues",
    "",
    "Internal cuts inside selected epitopes, score >= 0.5. C-terminus is listed separately.",
]
for row in selected:
    peptide = row["peptide"]
    start = seq.find(peptide) + 1
    end = start + len(peptide) - 1
    cuts = []
    for pos in range(start, end):
        aa, call, score = scores[pos]
        if score >= 0.5:
            cuts.append(f"{aa}{pos}:{score:.3f}")
    aa, call, cterm = scores[end]
    status = "cleaved" if call == "S" else "NOT cleaved"
    lines.append(
        f"{row['kind']} {start}-{end} {peptide}  internal {len(cuts)} [{', '.join(cuts) or '-'}]; "
        f"C-term {aa}{end} {cterm:.3f} {status}"
    )
lines.append("")
lines.append("AAY tyrosines:")
start = 0
while True:
    i = seq.find("AAY", start)
    if i < 0:
        break
    pos = i + 3
    aa, call, score = scores[pos]
    lines.append(f"Y{pos} {score:.3f} {'cleaved' if call == 'S' else 'NOT cleaved'}")
    start = i + 1
Path("results/netchop.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
PY

  echo "== Оптимизация кодирующей последовательности =="
  "$PYTHON" scripts/optimize_cds.py
}

run_sequence
