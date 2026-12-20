"""Compile and bundle the consolidated research manuscript and its observed figures."""

import json
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

from cosmic_anomaly_lab.provenance import digest, utcnow, write_json

ROOT = Path(__file__).resolve().parents[1]
STEM = "jwst_cosmic_anomaly_lab"
SOURCES = (f"paper/{STEM}.tex", "paper/multi_epoch_results.tex")


def main():
    engine = ROOT / ".tools/tectonic/tectonic.exe"
    version = subprocess.check_output([engine, "--version"], text=True).strip()
    combined = "\n".join((ROOT / source).read_text(encoding="utf-8") for source in SOURCES)
    figures = sorted({f"figures/{name}" for name in re.findall(r"\\fig\{([^{}]+)\}", combined)})
    paths = [*SOURCES, *figures, "paper/README.md"]
    out = ROOT / "output"
    pdf = out / "pdf" / f"{STEM}.pdf"
    archive = out / f"{STEM}_latex_source.zip"
    temp = ROOT / "tmp/pdfs"
    temp.mkdir(parents=True, exist_ok=True)
    pdf.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=temp) as directory:
        stage = Path(directory)
        for name in paths:
            target = stage / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / name, target)
        subprocess.run([engine, "--keep-logs", f"{STEM}.tex"], cwd=stage / "paper", check=True)
        log = (stage / "paper" / f"{STEM}.log").read_text(encoding="utf-8", errors="replace")
        if any(warning in log for warning in ("undefined references", "undefined citations", "Overfull \\hbox")):
            raise ValueError("Manuscript contains unresolved references or overfull text")
        shutil.copyfile(stage / "paper" / f"{STEM}.pdf", pdf)
        with ZipFile(archive, "w", ZIP_DEFLATED) as bundle:
            for name in paths:
                bundle.write(stage / name, name)
        write_json(ROOT / "paper/build_manifest.json", dict(
            built_utc=utcnow(), manuscript_date="2026-12-18",
            status="research manuscript for external review", author="Biswajit Jana",
            compiler=version, figure_count=len(figures),
            input_sha256={name: digest(stage / name) for name in paths},
            output_sha256={path.relative_to(ROOT).as_posix(): digest(path) for path in (pdf, archive)},
        ))
        print(json.dumps(dict(figures=len(figures), pdf=str(pdf), bundle=str(archive))))


if __name__ == "__main__":
    main()
