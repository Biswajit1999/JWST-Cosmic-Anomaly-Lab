# Consolidated research manuscript

**Biswajit Jana | Independent researcher | 18 December 2026 | Version 2.0**

The manuscript brings together the executed JWST spectral investigation,
early galaxy evolution and reionization studies, time-domain search and
multi-survey follow-up of JADES 103607, and the Kepler/TESS exoplanet
investigation. It is prepared for external scientific review.

- [Read the manuscript PDF](../output/pdf/jwst_cosmic_anomaly_lab.pdf)
- [Editable LaTeX manuscript](jwst_cosmic_anomaly_lab.tex) and [multi-epoch results](multi_epoch_results.tex)
- [Portable LaTeX source bundle](../output/jwst_cosmic_anomaly_lab_latex_source.zip)
- [Input and output checksums](build_manifest.json)
- [Target-specific research reports](../README.md#target-and-catalogue-id-index)

## Build

From the repository root with the virtual environment activated and Tectonic
installed in `.tools/tectonic/`:

```powershell
python scripts/build_jwst_manuscript.py
```

The script compiles the manuscript from a staging directory containing the
exact source and included figures, checks for undefined references and
overfull boxes, and archives the same input files. For the portable source,
extract the ZIP, enter `paper/`, and run
`tectonic --keep-logs jwst_cosmic_anomaly_lab.tex` or compile twice with
PDFLaTeX and standard TeX Live packages. Figures use the relative
`../figures/` paths. The build manifest identifies the compiler and checksums.
Tectonic's official distribution is available from
[its releases page](https://github.com/tectonic-typesetting/tectonic/releases).

## Scientific scope and citation

The principal result is the October-November 2026 near-infrared
transient candidate near JADES 103607. The report distinguishes
detector confirmation within JWST, separate observing coverage,
historical activity, and physical classification. The broader spectral,
cosmic evolution and planetary investigations retain their distinct
samples, empirical errors, and validation limits. The raw data belong to
the corresponding archive teams.

Version 2.0 extends the 16 November manuscript; previous versions remain
available in Git history. Cite Biswajit Jana and the relevant dated release
or exact version. The 12 December [citable JADES 103607 release](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/releases/tag/jades-103607-2026-12-12)
provides the original public event record.
