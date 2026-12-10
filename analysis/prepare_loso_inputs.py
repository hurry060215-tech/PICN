"""Download the three versioned public inputs for the LOSO workflow, verifying SHA256."""
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import tempfile
from urllib.request import Request, urlopen

from paths import DATA_ROOT

LOCATIONS = {
    "diff.merge.info": "picn_four_figure_run_20261209/level1/original_inputs",
    "diff.merge.gz": "picn_scop_manuscript_redesign_20261209/reference",
    "ligand_target_matrix_nsga2r_final.rds": "picn_nature_redesign_20261209/data",
}

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024**2), b""):
            h.update(block)
    return h.hexdigest()

def fetch(row):
    dest = DATA_ROOT / LOCATIONS[row["filename"]] / row["filename"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if digest(dest) != row["sha256"]:
            raise ValueError(f"Existing input has a different SHA256: {dest}")
        return dest
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        part = Path(tmp) / "download"
        with urlopen(Request(row["source"], headers={"User-Agent": "PICN-reproduction/0.1"}), timeout=120) as src, part.open("wb") as target:
            shutil.copyfileobj(src, target)
        if digest(part) != row["sha256"]:
            raise ValueError(f"Downloaded input failed SHA256 verification: {dest.name}")
        part.replace(dest)
    return dest

if __name__ == "__main__":
    folder = Path(__file__).resolve().parent
    with (folder / "public_inputs.tsv").open(encoding="utf8") as stream:
        paths = {row["filename"]: fetch(row) for row in csv.DictReader(stream, delimiter="\t")}
    rds = paths["ligand_target_matrix_nsga2r_final.rds"]
    out = rds.with_name("nichenet_v2_lt.tsv.gz")
    if not out.exists():
        with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
            table = Path(tmp) / out.name
            subprocess.run(["Rscript", "--vanilla", str(folder / "export_prior.R"), str(rds), str(table)], check=True)
            table.replace(out)
    print("Inputs ready:", DATA_ROOT)

