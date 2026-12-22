#!/usr/bin/env bash
# Оценки собранной вакцины, структура и подготовка сравнения со статьёй.
# Запуск из корня проекта после scripts/construct.sh:
#   bash scripts/assessment.sh
#
# Сначала ESMFold2-Fast и ProCheck, затем FreeSASA, ProtParam,
# IEDB Processing и Protein-Sol.
# GalaxyRefine, ElliPro, C-ImmSim, NetCTL и SOPMA в этом скрипте не отправляются:
# их сохранённые результаты лежат в results/. Сравнение со статьёй записано в README.md.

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
if importlib.util.find_spec("freesasa") is None:
    subprocess.check_call([sys.executable, "-m", "pip", "install", "--user", "wheel", "cython"])
    subprocess.check_call([
        sys.executable, "-m", "pip", "install", "--user", "--no-build-isolation", "freesasa"
    ])
PY

mkdir -p data results/raw structures

run_assessment() {
  echo "== ESMFold2-Fast =="
  "$PYTHON" - << 'PY'
from pathlib import Path

construct = Path("results/construct.fasta").read_text().splitlines()[1]
pdb_path = Path("structures/esmfold2_fast.pdb")
if not pdb_path.exists():
    raise SystemExit("Нет structures/esmfold2_fast.pdb. Сначала получите модель ESMFold2-Fast.")

aa = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
regions = (
    [(i, "tPA") for i in range(1, 23)]
    + [(i, "HBD-1") for i in range(23, 59)]
    + [(i, "EAAAK") for i in range(59, 64)]
    + [(i, "HTL") for i in range(64, 159)]
    + [(i, "linker") for i in (159, 160, 240, 241, 300, 301, 302)]
    + [(i, "B") for i in range(161, 240)]
    + [(i, "CTL") for i in range(242, 300)]
    + [(i, "MITD") for i in range(303, 358)]
)
region_of = dict(regions)

seq = []
rows = ["residue\taa\tplddt\tregion"]
last = None
for line in pdb_path.read_text().splitlines():
    if not line.startswith("ATOM") or line[12:16].strip() != "CA":
        continue
    resnum = int(line[22:26])
    if resnum == last:
        continue
    last = resnum
    residue = aa.get(line[17:20].strip(), "X")
    plddt = float(line[60:66])
    seq.append(residue)
    rows.append(f"{resnum}\t{residue}\t{plddt:.2f}\t{region_of[resnum]}")

model = "".join(seq)
if model != construct:
    raise SystemExit("Последовательность ESMFold2-Fast не совпадает с results/construct.fasta")

Path("results/esmfold2_plddt.tsv").write_text("\n".join(rows) + "\n")
plddt = [float(row.split("\t")[2]) for row in rows[1:]]
print(
    "residues", len(plddt),
    "mean", round(sum(plddt) / len(plddt), 2),
    "min", min(plddt),
    "max", max(plddt),
)
PY

  echo "== ProCheck =="
  if [[ ! -f results/procheck_esmfold.txt ]]; then
    echo "Нет results/procheck_esmfold.txt. Сначала прогоните ProCheck на SAVES." >&2
    exit 1
  fi
  cat results/procheck_esmfold.txt

  echo "== FreeSASA =="
  "$PYTHON" - << 'PY'
from pathlib import Path
import freesasa

def heavy_atoms(src, dst):
    keep = []
    for line in Path(src).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            elem = line[76:78].strip() if len(line) >= 78 else ""
            name = line[12:16].strip()
            if elem == "H" or name.startswith("H") or (len(name) > 1 and name[0].isdigit() and "H" in name):
                continue
        keep.append(line)
    Path(dst).write_text("\n".join(keep) + "\n")

def region_area(areas, start, end):
    total = 0.0
    for residues in areas.values():
        for resnum, area in residues.items():
            if start <= int(resnum) <= end:
                total += area.total
    return total

jobs = [
    ("unrefined", "structures/esmfold2_fast.pdb", "results/sasa_esmfold_unrefined.tsv", False),
    ("refined", "structures/esmfold2_refined.pdb", "results/sasa_esmfold.tsv", True),
]
for label, pdb, out, strip_h in jobs:
    if not Path(pdb).exists():
        print("нет файла", pdb)
        continue
    src = pdb
    if strip_h:
        src = f"/tmp/{label}_noh.pdb"
        heavy_atoms(pdb, src)
    result = freesasa.calc(freesasa.Structure(src))
    areas = result.residueAreas()
    lines = ["chain\tresnum\tresname\ttotal\tpolar\tapolar\trelative_total"]
    for chain, residues in areas.items():
        for resnum, area in residues.items():
            rel = area.relativeTotal if area.relativeTotal == area.relativeTotal else 0.0
            lines.append(
                f"{chain}\t{resnum}\t{area.residueType}\t{area.total:.2f}\t"
                f"{area.polar:.2f}\t{area.apolar:.2f}\t{rel:.2f}"
            )
    header = [
        "# FreeSASA, Shrake-Rupley default",
        f"# input {pdb}",
        f"# total_area_A2\t{result.totalArea():.2f}",
        f"# B_epitopes_161_239_A2\t{region_area(areas, 161, 239):.2f}",
        f"# G_peptide_191_198_A2\t{region_area(areas, 191, 198):.2f}",
    ]
    Path(out).write_text("\n".join(header + lines) + "\n")
    print(label, "total", round(result.totalArea(), 2))
PY

  echo "== ProtParam =="
  "$PYTHON" - << 'PY'
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from pathlib import Path

seq = Path("results/construct.fasta").read_text().splitlines()[1]
analysis = ProteinAnalysis(seq)
counts = analysis.count_amino_acids()
n = len(seq)
aliphatic = (
    100 * counts["A"] / n
    + 2.9 * 100 * counts["V"] / n
    + 3.9 * (100 * counts["I"] / n + 100 * counts["L"] / n)
)
path = Path("results/protparam.tsv")
text = path.read_text()
if "aliphatic_index" not in text:
    path.write_text(text + f"aliphatic_index\t{aliphatic:.2f}\n")
print(f"aliphatic_index {aliphatic:.2f}")
PY

  echo "== IEDB Processing =="
  "$PYTHON" - << 'PY'
import csv, subprocess
from pathlib import Path

seq = Path("results/construct.fasta").read_text().splitlines()[1]
ctl = [
    row for row in csv.DictReader(open("results/selected_epitopes.tsv"), delimiter="\t")
    if row["kind"] == "CTL"
]
alleles = ",".join(row["allele"] for row in ctl)
lengths = ",".join(str(len(row["peptide"])) for row in ctl)
text = subprocess.run(
    [
        "curl", "-sS", "--max-time", "300",
        "--data-urlencode", "method=recommended",
        "--data-urlencode", f"sequence_text={seq}",
        "--data-urlencode", f"allele={alleles}",
        "--data-urlencode", f"length={lengths}",
        "--data-urlencode", "proteasome=immuno",
        "https://tools-cluster-interface.iedb.org/tools_api/processing/",
    ],
    check=True, capture_output=True, text=True,
).stdout
if not text.startswith("allele"):
    raise SystemExit(text[:400])
Path("results/raw/construct_processing.tsv").write_text(text)
print("processing rows", text.count("\n"))
PY

  echo "== Protein-Sol =="
  "$PYTHON" - << 'PY'
import re, subprocess, time
from pathlib import Path

seq = Path("results/construct.fasta").read_text().splitlines()[1]
html = subprocess.run(
    [
        "curl", "-sS", "-L", "-A", "Mozilla/5.0",
        "--data-urlencode", f"sequence-input=>Mokola_mRNA_vaccine_protein\n{seq}",
        "--data", "singleprediction=Submit",
        "https://protein-sol.manchester.ac.uk/cgi-bin/solubility/sequenceprediction.php",
    ],
    check=True, capture_output=True, text=True,
).stdout
job = re.search(r"run-([0-9a-f]+)", html) or re.search(r'Job id = ([0-9a-f]+)', html)
if not job:
    raise SystemExit("Protein-Sol не вернул номер задания")
url = f"https://protein-sol.manchester.ac.uk/results/solubility/run-{job.group(1)}/results.html"
page = ""
for _ in range(30):
    page = subprocess.run(
        ["curl", "-sS", "-L", "-A", "Mozilla/5.0", url],
        check=True, capture_output=True, text=True,
    ).stdout
    if "Predicted scaled solubility" in page:
        break
    time.sleep(3)
else:
    raise SystemExit("Protein-Sol не отдал результат")

text = re.sub(r"<[^>]+>", " ", page)
text = re.sub(r"\s+", " ", text)
sol = re.search(r"Predicted scaled solubility:\s*([0-9.]+)", text)
pi = re.search(r"pI:\s*([0-9.]+)", text)
if not sol or not pi:
    raise SystemExit("Не удалось прочитать растворимость Protein-Sol")
lines = [
    "Protein-Sol",
    f"URL: {url}",
    "Sequence: results/construct.fasta",
    f"Predicted scaled solubility: {sol.group(1)}",
    "Population average: 0.45",
    f"pI reported by Protein-Sol: {pi.group(1)}",
]
if "POSSIBLE TM REGION" in text or "transmembrane" in text.lower():
    hydro = re.search(r"hydropathy value of ([0-9.]+)", text)
    warn = "Warning: POSSIBLE TM REGION PREDICTED."
    if hydro:
        warn += f" Kyte-Doolittle hydropathy {hydro.group(1)}, threshold 1.6."
    lines.append(warn)
    lines.append("Protein-Sol states that the solubility prediction is invalid for membrane proteins.")
    lines.append("The construct contains the MITD transmembrane segment, so the scaled solubility should not be read as a firm solubility call for the full chain.")
Path("results/protein_sol.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
PY

  cat << 'EOF'
Веб-шаги, которые скрипт не отправляет повторно:
  GalaxyRefine: structures/esmfold2_fast.pdb, отчёт в results/galaxyrefine_esmfold.txt
  ElliPro: порог 0.5, расстояние 6, results/ellipro.txt
  C-ImmSim: results/construct.fasta, задание e3c6b354, results/cimm_sim/
  NetCTL 1.2: data/mokola_proteins.fasta, 12 супертипов, results/netctl/
  SOPMA: results/construct.fasta, results/sopma.txt
Сравнение со статьёй: README.md, раздел «Сравнение со статьёй».
EOF
}

if [[ ! -f results/construct.fasta ]]; then
  echo "Сначала выполните bash scripts/construct.sh" >&2
  exit 1
fi

run_assessment
