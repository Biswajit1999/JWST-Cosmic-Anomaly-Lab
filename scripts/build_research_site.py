"""Stage the public research site with its exact manuscript and observed figures."""

import argparse
import html
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = "https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab"
SITE = "https://biswajit1999.github.io/JWST-Cosmic-Anomaly-Lab/"
FIGURES = (
    "jwst_cross_detector/module_b_001_preprint_f200w.png",
    "jwst_cross_detector/module_b_001_joint_epoch_errors.png",
    "jwst_cross_detector/module_b_001_ztf_post_bright.png",
    "jwst_cross_detector/module_b_001_hst_ultraviolet.png",
    "jwst_cross_detector/module_b_001_chandra_source_blend.png",
    "balmer_profiles/profile_grid.png",
    "jades_cosmic_evolution_observed.png",
    "jades_reionization_58441_trace.png",
    "kepler_followup/k08223_event_audit.png",
    "jwst_cross_detector/module_b_001_ztf_october19_20.png",
    "jwst_cross_detector/module_b_001_euclid_3025.png",
    "jwst_cross_detector/module_b_001_spitzer_two_positions.png",
)


def report_index():
    entries = []
    for report in sorted((ROOT / "reports").glob("*.md")):
        title = next(
            (line[2:].strip() for line in report.read_text(encoding="utf-8").splitlines()
             if line.startswith("# ")),
            report.stem.replace("_", " "),
        )
        url = f"{REPO}/blob/main/reports/{report.name}"
        entries.append(f'<li><a href="{url}">{html.escape(title)}</a></li>')
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Research report index | Biswajit Jana | JWST Cosmic Anomaly Lab</title>
<meta name="description" content="Complete report catalogue for Biswajit Jana's JWST and multi-survey archive investigations.">
<link rel="canonical" href="{SITE}reports.html"><link rel="stylesheet" href="research.css"></head>
<body><header class="masthead"><nav class="nav wrap"><a class="brand" href="./">JWST Cosmic Anomaly Lab</a>
<div class="navlinks"><a href="manuscript.pdf">Manuscript</a><a href="{REPO}">Repository</a></div></nav></header>
<main class="wrap content-section"><p class="eyebrow">Research reports · Biswajit Jana</p>
<h1>Executed analyses</h1><p>The complete dated research report catalogue links to the observations, analysis and uncertainties for each investigation.</p>
<ul class="report-list">{''.join(entries)}</ul></main><footer class="wrap footer">© 2026 Biswajit Jana</footer></body></html>"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "tmp/research_site")
    output = parser.parse_args().output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    assets = output / "assets"
    assets.mkdir(exist_ok=True)
    for name in ("index.html", "research.css"):
        shutil.copyfile(ROOT / "docs" / name, output / name)
    for name in FIGURES:
        shutil.copyfile(ROOT / "figures" / name, assets / Path(name).name)
    shutil.copyfile(ROOT / "output/pdf/jwst_cosmic_anomaly_lab.pdf", output / "manuscript.pdf")
    shutil.copyfile(ROOT / "output/jwst_cosmic_anomaly_lab_latex_source.zip", output / "source.zip")
    (output / "reports.html").write_text(report_index(), encoding="utf-8")
    (output / ".nojekyll").touch()
    (output / "robots.txt").write_text(f"User-agent: *\nAllow: /\nSitemap: {SITE}sitemap.xml\n", encoding="utf-8")
    (output / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">'
        + "".join(f"<url><loc>{SITE}{name}</loc></url>" for name in ("", "reports.html", "manuscript.pdf"))
        + "</urlset>\n", encoding="utf-8",
    )
    print(f"Staged research website with {len(FIGURES)} observed figures in {output}")


if __name__ == "__main__":
    main()
