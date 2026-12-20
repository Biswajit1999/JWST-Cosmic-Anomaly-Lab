# JADES 103607 infrared transient candidate in JWST GOODS-S

**Biswajit Jana** · Independent research

Updated 20 December 2026 · DAWN JWST Archive mosaics, MAST calibrated exposures
and independent archives

[Citable research release](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/releases/tag/jades-103607-2026-12-12) ·
[BibTeX](../CITATION.bib) ·
[Technical brief for independent review](jades103607_review_brief.md).

## A rise and fade at JADES 103607

A compact near-infrared excess near JADES 103607 at
**RA 53.18866983°, Dec −27.81253940° (ICRS)** was bright on
9–10 October 2026 and had largely faded by 24 November. The October
excess is seen in five filters, in the individual NIRCam exposures,
and in two reductions. The November visit used a different NIRCam module, and the decline
appears on the individual calibrated detector frames in all four
reobserved filters. The positive October residual and the component
that subsequently faded agree in position to 9–21 milliarcseconds
in three filters. The public Transient Name Server snapshot
from 10 December has no entry within 5 arcsec of this position.
JADES 103607 was already catalogued. The event's physical cause and
secure host association remain open.
Archival Hubble imaging resolves a pre-existing optical core
within 0.04–0.05 arcsec of the JWST F200W excess after local
registration. Five registered Hubble epochs from 2002–2003 show
no significant optical variation at the position.
Measured archival observations at the position now reach back to
a Harvard photographic plate from October 1902. The early plates test
for bright optical activity during individual exposures. The J-band aperture
change from 27 October to 26 December 2002 is 1.6 times the local
control scatter. The October
near-infrared excess is still awaiting confirmation by a separate
observatory.
[November mosaics and FITS receipts](../results/jwst_cross_detector/module_b_001_november_photometry.json) ·
[Native November measurements](../results/jwst_cross_detector/module_b_001_native_november_fade.json) ·
[26 November priority check](../results/jwst_cross_detector/module_b_001_priority_20261126.json) ·
[Cross-survey timeline](../figures/jwst_cross_detector/module_b_001_cross_survey_timeline.png).

## Search

We compared the two public GOODS-S pointings from programmes 8060 and
12577, in October 2025 and October 2026. This search used the four
short-wavelength Module B detectors in F200W and the separate NRCBLONG
detector in F356W and F444W. Each association combines three
exposures. The science and inverse-variance images come from the same
DAWN release and tangent-plane grid.
[NIRCam detector layout](https://jwst-docs.stsci.edu/jwst-near-infrared-camera/nircam-instrumentation/nircam-detector-overview) ·
[Programme 8060](https://www.stsci.edu/jwst-program-info/program/?program=8060) ·
[Programme 12577](https://www.stsci.edu/jwst-program-info/program/?program=12577) ·
[Product receipts](../results/jwst_cross_detector/module_b_products.json).

The search fits a relative scale, background, two spatial derivatives
and a Laplacian before ranking signed aperture residuals against local
scatter. We pair same-sign F200W and F444W positions within 0.14″. The
aperture criteria require a change of at least 18% of the brighter
0.24″ aperture flux in both filters and a ranking score of at least 6
in one of the two. The three-filter shortlist additionally requires a
matching F356W residual and aperture change with the same sign.
[Search thresholds and coverage](../results/jwst_cross_detector/module_b_search.json).

| Pointing | Summed F200W–F444W overlap (arcmin²) | Ranked peaks | Cross-detector pairs | Two-filter aperture gate | Three-filter gate |
| --- | ---: | ---: | ---: | ---: | ---: |
| 001 | 3.849 | 1,809 | 163 | 1 | 1 |
| 002 | 3.796 | 1,951 | 205 | 5 | 1 |

The sum of the per-detector intersections is 7.645 arcmin². This is a
coverage sum across pointings. There are 342 positive and 26 negative
pairs before the aperture gate. Registration, PSF differences and source
blending can create coincident residuals. The local scores rank peaks
without calibrating a search-wide false-alarm rate.
[All ranked peaks](../results/jwst_cross_detector/module_b_peaks.csv) ·
[All matched positions](../results/jwst_cross_detector/module_b_matches.csv).

As a spatial control, we shifted all F200W locations by 3″, 6″ and 9″
in eight directions each, keeping the two long-wavelength lists fixed.
None of the 48 shifted pointing trials passed the three-filter gate.
This checks incidental positional alignments. Shared residuals
at the same sky position and the exact footprint boundary can affect
the actual search.
[Shifted controls](../results/jwst_cross_detector/module_b_coincidences.json).

## Forced measurements at the two positions

We centered all three filters at the respective F200W search position.
The quoted scatter comes from nearby apertures with the same geometry.
The values use an aperture radius of 0.24″ and a 0.30–0.48″ sky annulus.
The measurements include the persistent underlying source.

| Position (ICRS) | Filter | October 2025 (nJy) | October 2026 (nJy) |
| --- | --- | ---: | ---: |
| 53.188670°, −27.812539° | F200W | 66.9 ± 3.6 | 107.2 ± 3.8 |
| | F356W | 69.0 ± 3.4 | 92.2 ± 3.5 |
| | F444W | 59.7 ± 3.1 | 82.7 ± 4.1 |
| 53.147252°, −27.790612° | F200W | 47.7 ± 3.7 | 17.6 ± 4.1 |
| | F356W | 28.1 ± 3.3 | 7.7 ± 3.3 |
| | F444W | 24.8 ± 3.6 | 8.0 ± 3.8 |

The sign of each change persists across aperture radii of 0.12″,
0.18″ and 0.24″. Centroids of the brighter-minus-fainter pixels lie
within 0.035″ of the first position and 0.052″ of the second position.
These are image diagnostics and include local morphology and PSF
effects.

### Brightening at 53.188670°, −27.812539°

F200W measured 70.4 ± 2.7 nJy in October 2022, 69.0 ± 2.6 nJy in
October 2023, 66.9 ± 3.6 nJy in October 2025, and 66.3 ± 7.9 nJy in
February 2026. The October 2026 measurement rises to 107.2 ± 3.8 nJy.
The February observation used NRCA2 and the October search pair used
NRCB4. F356W also shows an excess in October 2026 relative to 2023
and 2025.

All three bright-epoch F200W and all three F444W frames show clean peak
pixels. The peak positions span 8.06 and 3.61 detector pixels,
respectively, compared with predicted sky tracks of 8.52 and 4.11 pixels.
The clean light centroids stay within 0.045″ of the search position
across the six registered native exposures. The observed changes support
real variability at a persistent source. The time of maximum light and
the physical origin remain open.
[Native exposure images](../figures/jwst_cross_detector/module_b_001_native.png) ·
[Observed light curve](../figures/jwst_cross_detector/module_b_001_lightcurve.png).

![Observed JWST images and difference images for the October 2026 brightening](../figures/jwst_cross_detector/module_b_001_mosaics.png)

The brightening is 0.049″ from JADES source 103607, whose catalogue
photometric redshift is 2.47. The closest DAWN NIRSpec extraction is
1.559″ away at source 103483, a separate catalogue position. The JADES
transient tables and the full TNS snapshot below have no match at the
brightening position. The change is a candidate for previously
unreported variability in the public records searched. Discovery
priority beyond those records remains open.
[JADES catalogue](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=V%2F159%2Fgssample) ·
[Position measurements](../results/jwst_cross_detector/module_b_spectra.json) ·
[Positional and native exposure checks](../results/jwst_cross_detector/module_b_vetting.json).

#### Three filters held out of the search

We measured F115W, F150W and F277W at the fixed F200W position using
14 additional science and weight mosaic pairs. The older and newer
visits are from October 2025 and October 2026 respectively. F150W and
F277W show a brightening at all three aperture radii. F115W has a compact
positive residual, but the signal declines as the aperture expands.
The F115W measurement in the 0.24″ aperture is consistent with zero.

| Filter | 2025 aperture (nJy) | 2026 aperture (nJy) | Difference-image aperture (nJy) | Nearby-source median flux ratio |
| --- | ---: | ---: | ---: | ---: |
| F115W | 52.7 ± 5.0 | 58.0 ± 4.9 | +4.3 ± 5.7 | 1.001 |
| F150W | 71.4 ± 4.3 | 101.4 ± 4.2 | +30.1 ± 4.6 | 0.999 |
| F200W | 66.9 ± 3.6 | 107.2 ± 3.8 | +40.5 ± 4.3 | 1.005 |
| F277W | 59.8 ± 3.1 | 92.2 ± 3.7 | +32.6 ± 3.8 | 1.007 |
| F356W | 69.0 ± 3.4 | 92.2 ± 3.5 | +25.5 ± 3.8 | 1.007 |
| F444W | 59.7 ± 3.1 | 82.7 ± 4.1 | +23.3 ± 4.5 | 1.008 |

The table uses a 0.24″ aperture radius. Each image and difference image
has its own local sky annulus estimate and nearby-aperture scatter.
The difference values therefore need not equal the subtraction of the
two individual entries. We checked the relative photometric scale with
9–20 nearby sources per filter. Their median newer-to-older ratios differ
from unity by less than 0.9%. Applying those ratios changes each
difference aperture by less than 0.5 nJy. The measured F150W and F277W
brightening is also above the 2022 and 2023 baselines and above an
independent February 2026 GO 5324 visit on Module A. The October 2026
measurements all share the GO 12577 visit. The images have no
point-spread-function matching or total-flux correction. The
aperture-dependent F115W signal leaves a spectral break unverified.
[Six-filter signed photometry and product checksums](../results/jwst_cross_detector/module_b_001_six_filter_change.json).

![Observed JWST difference images and signed aperture flux for all six filters](../figures/jwst_cross_detector/module_b_001_six_filter_change.png)

#### Position of the extra light

F150W, F200W and F277W each have 2022, 2023 and 2025 baseline images.
For each pairing with October 2026, we use 16–20 bright local sources
to estimate a relative translation and the difference in Gaussian core
width. The Gaussian convolution approximates an epoch-dependent
change in core width. We then fit the quiescent-light and residual
centroids separately within radii of 0.18–0.23″. All nine comparisons
place the extra light northwest of the quiescent image centroid.

| Filter | West offset (mas) | North offset (mas) | Projected separation (mas) |
| --- | ---: | ---: | ---: |
| F150W | 26–28 | 13–26 | 30–38 |
| F200W | 27–33 | 20–27 | 35–41 |
| F277W | 30–35 | 17–30 | 36–43 |

Ranges include the fits repeated after an additional common Gaussian
smoothing of 0.030″ standard deviation. The leave-one-out alignment
control yields 68th-percentile positional residuals of 3–6 mas.
Recovery of synthetic Gaussian sources injected into observed
difference-image patches gives 95th-percentile radial errors of 2–9 mas.
Those trials measure position recovery under local noise. We also
subtracted successive pairs of 2022, 2023 and 2025 images at the actual
galaxy position. The 0.24″ difference fluxes span −3.8 to +0.7 nJy
in these six quiescent comparisons. Inserting a Gaussian brightening
at the quiescent light centroid, with peak and width varied by
±20%, gives apparent offsets of at most 6.2 mas across 54 injections.
The measured northwest displacement therefore exceeds the errors
found in both synthetic tests. The fitted quiescent centroid traces
light, and the position of the galaxy's dynamical nucleus is unknown.
The repeated fits use the same bright visit, and chromatic and spatial
PSF effects remain unmodelled.
[FITS receipts, source controls, and positional measurements](../results/jwst_cross_detector/module_b_001_excess_position.json).

![Observed quiescent JWST images, October excess images, and fitted offsets across three baselines](../figures/jwst_cross_detector/module_b_001_excess_position.png)

#### Independent STScI reduction

The official STScI stage-3 mosaics independently reproduce the
five-filter brightening and the northwest displacement. We measured
the published images for both October visits in all six bands. The
FITS headers report pipeline 3.0.0 with CRDS context
`jwst_1584.pmap`. We read the necessary science and weight stripes
from the twelve public FITS files. Each downloaded range has its own
SHA-256 checksum and upstream object ETag. Sampled header and
image-stripe bytes also match the separate MAST download endpoint
for all twelve products.

| Band | STScI matched difference, 0.24″ aperture (nJy) | West, north offset (mas) |
| --- | ---: | ---: |
| F115W | +3.0 ± 6.3 | — |
| F150W | +30.3 ± 5.3 | 25.6, 12.7 |
| F200W | +35.9 ± 4.3 | 28.2, 25.0 |
| F277W | +27.8 ± 3.6 | 32.9, 27.7 |
| F356W | +24.4 ± 3.5 | — |
| F444W | +22.6 ± 3.9 | — |

The three STScI position vectors lie within 4 mas of the corresponding
DAWN vectors for the same visits. The listed flux changes use local
registration and core-width matching on the STScI images. The
two reductions share the underlying exposures and the positional
fitting method. The comparison tests reduction sensitivity, so
the flux errors and position fits should be treated as correlated.
[STScI pipeline stages](https://jwst-docs.stsci.edu/jwst-science-calibration-pipeline/stages-of-jwst-data-processing) ·
[MAST product and measurement receipts](../results/jwst_cross_detector/module_b_001_mast_comparison.json).

![STScI images and comparison of six-filter flux changes with DAWN](../figures/jwst_cross_detector/module_b_001_mast_comparison.png)

#### Photometry on the detector grid

We measured 36 calibrated native images, comprising three dithers
per visit in each of six filters. All report JWST pipeline 3.0.0
and CRDS context `jwst_1584.pmap`. Old-epoch DAWN references anchor
the local astrometric translations. We split the aperture boundary
pixels into an 8×8 subpixel grid for the integration weights and
leave the science image pixels on their original detector grid.
Relative gains use the largest reference aperture with at least
five matched field sources in each exposure. The fallback is the
archive pipeline's flux calibration. We retain the pipeline-calibrated
measurements for comparison. A visit median requires at least two
usable candidate exposures. Its comparison scatter comes from the
same sky apertures in both visits.

The aperture analysis retains calibrated pixels with either zero
flags or only `JUMP_DET`. Ramp fitting estimates a slope from
valid readout segments around a jump. We require 95% usable aperture
area and an unmasked central 0.07″. We retain missing measurements
when these gates fail. A separate check fits the source core on
pixels with zero data-quality flags and repeats the fit after
discarding each exposure's brightest usable pixel.
[JWST ramp fitting](https://jwst-docs.stsci.edu/jwst-science-calibration-pipeline/stages-of-jwst-data-processing/calwebb_detector1).

| Filter | Change in 0.18″ aperture (nJy) | Change in 0.24″ aperture (nJy) |
| --- | ---: | ---: |
| F115W | +10.3 ± 5.3 | +4.3 ± 7.1 |
| F150W | +28.2 ± 3.9 | +26.9 ± 5.7 |
| F200W | +30.6 ± 3.7 | +32.8 ± 5.5 |
| F277W | +25.7 ± 2.5 | — |
| F356W | +19.3 ± 2.8 | +21.2 ± 4.0 |
| F444W | +17.5 ± 3.0 | — |

Every eligible 0.18″ dither pair shows an increase in the five
filters from F150W to F444W. The pairs reuse exposures. F277W
and F444W each have only one usable older exposure at 0.24″.
The F356W and F444W measurements use the pipeline's flux scale
because the reference apertures did not have enough usable sources
in every exposure. F115W again has a weak, aperture-dependent change.

In F150W, F200W and F277W, each of the three 2026 exposures has a
higher fitted core amplitude than every 2025 exposure when using
only zero-flag pixels. The ordering holds when dropping the
brightest pixel in every fit and varying the assumed Gaussian
width by ±15%. The direct measurements show the brightening
before mosaic resampling. They use the same visits as the two
image reductions.
[Native FITS receipts, signed photometry and core fits](../results/jwst_cross_detector/module_b_001_native_epoch_flux.json).

![Signed flux differences and native NIRCam detector images of eighteen dithers, with flagged pixels shown in purple](../figures/jwst_cross_detector/module_b_001_native_epoch_flux.png)

#### Earlier records of variability and active nuclei

The current public GO 8060 and 12577 APT files contain four identical
embedded input catalogues, verified by their CSV hashes. The three
science planning catalogues include JADES 103607 just 0.052″ from the
brightening. It is a catalogue source with ordinary weight 3 and no
assigned configuration in the corresponding plans. The two labelled
science catalogues list class `JADES` at this position, and neither
has a row labelled `trans` within 1″. The same audit finds two
previously recognized events at their respective coordinates.
[GO 8060 public APT](https://www.stsci.edu/jwst-program-info/download/jwst/apt/8060/) ·
[GO 12577 public APT](https://www.stsci.edu/jwst-program-info/download/jwst/apt/12577/) ·
[Coordinate matches and configuration assignments](../results/jwst_cross_detector/goods_s_prior_records.json).

The brightening is over 29″ from the nearest entry in each of the
three historical HST variability catalogues examined. It lies 29.70″
from the nearest SMILES MIRI AGN catalogue entry and 13.05″ from the
nearest 7 Ms Chandra entry. These are catalogue checks with different
selection functions and observing epochs. They leave an active nucleus,
a supernova and other physical explanations open.
[Villforth et al.](https://vizier.idia.ac.za/viz-bin/VizieR-3?-source=J%2FApJ%2F723%2F737) ·
[Sarajedini et al.](https://vizier.idia.ac.za/viz-bin/VizieR-3?-source=J%2FApJ%2F731%2F97) ·
[Pouliasis et al.](https://doi.org/10.1093/mnras/stz1483) ·
[Lyu et al.](https://arxiv.org/abs/2310.12330) ·
[Luo et al.](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J%2FApJS%2F228%2F2).

The SIMBAD cone contains 31 entries within 10″. Two are within 1″
and have redshift values. The original tables show that both values
come from photometry. ZFOURGE CDFS 14409 is 0.399″ away and its
redshift probability distribution peaks at 2.4858. The linked
HDUV/3D-HST source GOODS-S 21067 is 0.222″ from the brightening and
its photometric redshift peaks at 2.263. Both spectroscopic fields
are missing. The nearest of 2,221 MUSE HUDF DR2 entries is 34.65″
away. These positions and redshift estimates are kept separate
from the JADES detection and leave the host's spectroscopic
redshift unmeasured.
[ZFOURGE catalogue](https://doi.org/10.3847/0004-637X/830/1/51) ·
[HDUV catalogue](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/ApJS/237/12) ·
[ESO MUSE HUDF DR2](https://www.eso.org/qi/catalog/show/409) ·
[Redshift provenance receipts](../results/jwst_cross_detector/module_b_001_redshift_context.json).

We located 18 archival NIRCam GRISMR exposures whose direct-image
footprints contain the position. Eight are F444W observations from
FRESCO (GO 1895), and ten are F356W exposures from GTO 4549.
All precede the October 2026 brightening. No entry among the 1,800
first-order positions in the corresponding public STScI X1D products
lies within 0.20″. The nearest is 4.07″ away. The search concerns
catalogued extraction centers. The detector geometry and targeted
measurements are described below.
[FRESCO archive](https://archive.stsci.edu/hlsp/fresco) ·
[GO 4549 programme](https://www.stsci.edu/jwst-program-info/program/?program=4549) ·
[Slitless extraction receipts](../results/jwst_cross_detector/module_b_001_archived_grism.json).

#### Optical host spectroscopy

##### Historical Hubble grism and ESO catalogue coverage

The 3D-HST geometry places the transient coordinate 16.19 arcsec
inside GOODS-S pointing 08 and 5.96 arcsec outside pointing 27.
Both resolved optical components, HLF 90752 and 90713, fall in
pointing 08. The native measurements below check the dispersed
trace separately from these direct-image polygons.

The CLEAR GOODS-S spectroscopic catalogue and published CLEAR 1D
file list contain no entry for 3D-HST source 21067. Among 2,577
GOODS-S catalogue rows, the nearest extraction is source 21199,
4.185 arcsec from the transient. Within 15 arcsec, Morris et al.
list two HST G141 redshifts. The closest is 4.278 arcsec away.
The Balestra et al. VIMOS catalogue lists a target 2.733 arcsec
away without a measured redshift. Its nearest reported redshift
is 4.055 arcsec away and carries flag C. These catalogue distances
also exclude direct matches to either HLF optical centroid.

The published MUSE HUDF DR2 median exposure map places the JWST
position 34.15 arcsec from its nearest exposed pixel centre.
It also excludes both HLF positions. The shallower MUSE-Wide
observations discussed below provide the optical spectra at the
transient position.
[3D-HST release](https://archive.stsci.edu/hlsp/3dhst) ·
[CLEAR release](https://doi.org/10.17909/9cjs-wy94) ·
[Morris et al.](https://doi.org/10.1088/0004-6256/149/6/178) ·
[Balestra et al.](https://arxiv.org/abs/1001.1115) ·
[MUSE HUDF DR2 exposure map](https://amused.univ-lyon1.fr/project/UDF/download) ·
[Cross-matches and product checksums](../results/jwst_cross_detector/module_b_001_legacy_spectra.json).

![Published MUSE HUDF exposure map and 3D-HST WFC3 field footprints around the JWST position.](../figures/jwst_cross_detector/module_b_001_legacy_spectra.png)

##### Native HST G141 spectra from 2011

The archived 3D-HST input lists identify four G141 exposures
and four paired F140W images for each pointing. All four grism
exposures from **13 October 2011** (pointing 08, 4,711.74 s)
cover the candidate in first order from **1.100 to 1.685 µm**
on a 25 Å grid at or above 30% of the peak response. Science,
uncertainty and data-quality pixels qualify 229–233 of the 235
wavelength samples using the grism WCS, and 229–235 using the
paired direct-image WCS. For **4 April 2011** (pointing 27),
both header mappings place all three first-order traces outside
the detector in all four exposures.

In the October data, HLF 90752 is about **0.55 detector rows**
from the candidate's trace. The extraction blends their light.
The predicted trace of HLF 90713 is about six rows away.
We fit a pixel-integrated point-source profile with a local
continuum and background, mask flagged detector pixels, and
estimate one-scatter errors from 20 offset control fits. Each
tested line rate combines all four exposures. At trial
**z = 2.244**, the [O II] blend gives **+0.290 ± 0.189 e⁻/s**
with the grism WCS and **+0.295 ± 0.200 e⁻/s** with the direct
WCS. The largest positive feature across the tested lines is
[Ne III] at the same trial redshift, **+0.497 ± 0.257 e⁻/s**
using the direct WCS and **+0.016 ± 0.242 e⁻/s** using the grism
WCS. No tested line exceeds twice the control scatter under
either mapping. The fits are at fixed trial redshifts and omit
wavelength-dependent flat-fielding and global modelling of
overlapping spectra. The residuals carry instrumental count
rates, and the host redshift remains unresolved.
[STScI G141 calibration](https://www.stsci.edu/hst/instrumentation/wfc3/documentation/grism-resources/wfc3-g141-calibrations) ·
[Exposure membership and byte-range checksums](../results/jwst_cross_detector/module_b_001_hst_g141_products.json) ·
[Detector coverage and signed line fits](../results/jwst_cross_detector/module_b_001_hst_g141_trace.json).

![Observed Hubble grism detector cutouts and fixed-wavelength measurements with empirical error bars.](../figures/jwst_cross_detector/module_b_001_hst_g141_trace.png)

##### Nearby spectra and line recovery in the 2011 data

We projected the first orders of the Gaia-aligned HLF catalogue
sources within 35 arcsec. The search returned 535 sources.
The overlap screen uses entries with catalogue F140W fluxes of at
least 50 nJy. **HLF 90214**, a galaxy 5.23 arcsec from the JWST
position with catalogue F140W flux of 991 nJy, projects about two
detector rows from the candidate trace at the nominal [O II] and
[Ne III] wavelengths for z = 2.244. Those detector columns
correspond to **1.391 and 1.437 µm** in the galaxy's own dispersed
spectrum, respectively. Under the grism WCS, the candidate
extraction picks up about **27–29%** of the rate of an artificial
compact line inserted at either projected position. The
fraction describes a detector response. The strength of any line
in the neighbouring source at those wavelengths remains unknown.
For HLF 90752, the nearest optical light, the analogous response
exceeds 89% at the three tested wavelengths.

The observed bright trace about 8.45 rows below the candidate
agrees with the predicted first order of HLF 90135. At the
published CLEAR redshift of the positional match to HLF 90214,
its predicted [O II] line falls at **1.5066 µm**. It projects to
the column corresponding to **1.3252 µm** for the candidate.
The grism-WCS rate at the neighbour is **−0.074 ± 0.353 e⁻/s**.
The positional matches and the observed traces delimit plausible
contamination. They leave the weak candidate features unassigned.

The recovery experiment adds artificial signals to the four
archived science images and carries the same detector flags and
extraction across all four exposures. Detection requires a
signed amplitude at least five times the local control scatter.
For compact signals injected and fitted with the same detector
coordinates, at least 90% of the 20 spatial trials are recovered at the
first tested rates of **1.25–1.50 e⁻/s**, depending on line and
coordinate mapping. Using the other image's header for the
injection while keeping the extraction fixed raises this to
**3–5 e⁻/s** across the compact and broader test profiles.
These are sampled instrumental sensitivity levels with partially
overlapping controls. The tests do not convert rates to absolute
flux or constrain when the source brightened in 2026.
[HLF photometry and astrometry](https://arxiv.org/abs/1908.05682) ·
[Overlap geometry and recovery trials](../results/jwst_cross_detector/module_b_001_hst_g141_blends.json).

![Observed registered Hubble detector rates, predicted neighbour traces and artificial-line recovery curves.](../figures/jwst_cross_detector/module_b_001_hst_g141_blends.png)

##### MUSE-Wide optical spectra

A MUSE-Wide DR1 pointing covers the sky position. Its archived
TDOSE spectrum for CANDELS 10658, 0.209″ from the brightening,
comes from October 2015 observations. The extraction precedes
the event and the seeing was about 1.3″. The 3D-HST master table
also records GOODS-S 21067, 0.221″ away, with best redshift
2.2459 from photometry and no usable grism redshift.
[3D-HST master catalogue](https://doi.org/10.3847/0067-0049/225/2/27) ·
[MUSE-Wide observing log](https://musewide.aip.de/dr1/candels-cdfs-26/quality_control/) ·
[Released CANDELS 10658 spectrum](https://doi.org/10.17876/musewide/dr.1/10658).

The released MUSE-Wide cube also covers the exact JWST transient
position. The native 0.20″ spaxel at the position contains finite data
from four exposures in all 3,680 released wavelength layers of the
cutout. The line measurements below use the published TDOSE extraction.
[MUSE-Wide DR1 field 26 cube and acknowledgements](https://doi.org/10.17876/musewide/dr.1/126) ·
[AIP cutout and archive checksum ledger](../data/manifests/downloads.json).

We fit signed model amplitudes for six ultraviolet line complexes
in the released spectrum. The fits use a local linear continuum,
a 3 Å observed FWHM for the screen, and the released uncertainties.
Expected wavelengths are converted from vacuum to air. None of
the 751 tested redshifts from 1.85 to 2.60 reaches both formal
S/N thresholds of 5 and 3.5 for two distinct complexes. The highest
single response is C III] at z = 1.918 with formal S/N 4.14.
At that redshift the second response is 0.70. Fixed fits at each of
the four catalogue photometric estimates give no line above S/N 2
for the nominal width. The survey's blind emission catalogue yielded
zero entries within 8″ of the transient position. These checks leave
the host redshift unresolved.
[MUSE-Wide extraction and calibration](https://doi.org/10.1051/0004-6361/201834656) ·
[Catalogue checks and signed fits](../results/jwst_cross_detector/module_b_001_optical_host.json).

![Released MUSE spectrum and line search around the candidate host photometric redshift](../figures/jwst_cross_detector/module_b_001_optical_host.png)

##### Exact-position MUSE spectra from 2015 and 2017

We extracted spectra directly from the MUSE-Wide cube at the JWST
coordinate and at the published NIRSpec position of JADES 103483,
1.559″ away. A joint fit uses a wavelength-dependent, pixel-integrated
Gaussian profile for each position and a tilted local background.
The fit uses the calibrated variance and spaxels with at least three
contributing exposures. Twelve shifted pairs of positions provide
local error checks. The closer CANDELS 10658 centroid, 0.209″ from
the transient, also has a separate single-position extraction.
The MUSE spatial resolution blends light at those two closest
positions. The median correlation between the transient position
and JADES 103483 amplitudes is −0.25 in the AIP cube.
[MUSE-Wide cube and credits](https://doi.org/10.17876/musewide/dr.1/126) ·
[Field PSF and observing log](https://musewide.aip.de/dr1/candels-cdfs-26/quality_control/) ·
[Exact-position fits](../results/jwst_cross_detector/module_b_001_muse_cube.json).

An independent ESO exact-position query returned four Phase 3
cube polygons. The 14 October 2015 and 22 September 2017 cubes
have usable pixels at both positions. Both 5 November 2015 cubes
have zero finite science pixels at the two coordinates, despite
their metadata polygons. We checked the observing dates and raw
exposure IDs against the FITS headers and DataLink. The AIP and
ESO October 2015 products share the original observations. The
2017 block comprises four separate exposures under 099.A-0060(A).
Its fitted spatial width is 1.04″ from the ESO combined-cube
quality measurements. We inflate the ESO errors with the local
control scatter before comparing the observations.
[ESO archive access and cutout service](https://archive.eso.org/cms/eso-data/programmatic-access.html) ·
[September 2017 ESO cube](https://archive.eso.org/dataset/ADP.2017-10-16T16:04:50.863) ·
[ESO query, raw IDs and FITS receipts](../results/jwst_cross_detector/module_b_001_muse_eso_products.json).

| Observing date and reduction | C III] at the transient position, trial z = 1.918 (10⁻¹⁸ erg cm⁻² s⁻¹) |
| --- | ---: |
| 14 Oct 2015 · AIP MUSE-Wide | +16.34 ± 5.37 |
| 14 Oct 2015 · ESO Phase 3 | +10.36 ± 5.00 |
| 22 Sep 2017 · ESO Phase 3 | +3.94 ± 2.52 |

The two reductions place the earlier feature at about 2.1–3.0 times
its local uncertainty. At the nearby JADES 103483 position the same
2015 fits give +1.66 ± 6.58 and −7.99 ± 10.39 in the table's
units. The 2017 transient-position fit is 1.56 times its uncertainty.
Excluding wavelengths within 3 Å of the 5577.34 Å airglow line
gives scores of 3.09, 1.84 and 1.54 in the order shown above.
The 2017 difference from the 2015 estimate is 1.15 times the combined
uncertainty using ESO for both dates and 2.09 using the AIP reference.
These results leave both the line identification and historical
variability unresolved. No trial redshift from 1.850 to 2.600
passes both formal thresholds of 5 and 3.5 for distinct complexes
in either usable ESO cube. The highest 2017 grid response is O III]
at z = 2.244. The fixed fit gives +5.36 ± 1.89 in the table's
units after the local line-specific error check. At the same
redshift, the 2015 fits give +2.36 ± 5.22 in the AIP cube and
−5.18 ± 5.39 in the ESO cube. This trial is selected from the
2017 data and has no corroborating line at the required strength.

In 2017 the point-source-equivalent nominal five-scatter upper
level for C III] at the catalogue trial z = 2.47 is
6.65 × 10⁻¹⁸ erg cm⁻² s⁻¹. Lyα at the neighboring galaxy's
reported NIRSpec redshift falls in the terrestrial oxygen A band.
The spectra sample optical emission around both positions in the
years before the 2026 event.
[ESO MUSE atmospheric bands](https://www.eso.org/sci/facilities/paranal/instruments/muse/doc/ESO-261650_MUSE_User_Manual_P116.pdf#page=106) ·
[Line fits, error estimates and independent comparisons](../results/jwst_cross_detector/module_b_001_muse_eso.json).

![Observed 2015 and 2017 MUSE line residuals, extracted spectra and signed line fluxes with error bars. The magenta plus marks the transient position and the teal cross denotes JADES 103483.](../figures/jwst_cross_detector/module_b_001_muse_eso.png)

#### Additional visits before the brightening

The DAWN native-exposure footprints show two more visits to this
position before February 2026. The same signed 0.24″ aperture
measurements from both visits are below the October 2026 values.
This extends the quiescent measurements to NRCA1 and NRCA3.

| Visit | F150W (nJy) | F200W (nJy) | F277W (nJy) | F356W (nJy) |
| --- | ---: | ---: | ---: | ---: |
| 18 Nov 2025 · GO 8060 | 65.0 ± 4.8 | 67.3 ± 3.2 | 67.4 ± 3.8 | 69.3 ± 3.2 |
| 8–9 Dec 2025 · GO 5324 | 76.1 ± 8.9 | 73.8 ± 8.6 | 61.5 ± 8.8 | 60.8 ± 6.8 |
| 9–10 Oct 2026 · GO 12577 | 101.4 ± 4.2 | 107.2 ± 3.8 | 92.2 ± 3.7 | 92.2 ± 3.5 |

At the 23 November 2026 check, the DAWN footprint service had no later
covering exposure than the October 2026 visit. The MAST programme query
returned six untimed entries at calibration level −1 for each of the
two planned 24 November visits. The position falls inside all six
planned field polygons for visit 004 but outside those for visit 003.
Exact coverage requires the observed detector footprints and usable
pixels. At that time a new light-curve point could not yet be measured.
[DAWN exposure search](https://dawn-cph.github.io/dja/general/api_summary/#exposure-metadata) ·
[STScI visit schedule](https://www.stsci.edu/jwst-program-info/visits/?program=12577) ·
[Footprint checks and epoch photometry](../results/jwst_cross_detector/module_b_001_followup_coverage.json).

After the scheduled window on 24 November, the public MAST query
still contained only untimed planning rows for visits 003 and 004.
The two public S3 prefixes for visit 004 had zero objects and DAWN
had no covering exposures after October. The public TNS snapshot
dated 24 November contains 213,742 entries, with zero within 5″
of JADES 103607's brightening. The closest remains AT 2022aewg,
33.75″ away. This establishes the archive and public registry
status at the time of the check.
[24 November archive and registry receipts](../results/jwst_cross_detector/module_b_001_release_20261124.json).

#### The 24 November follow-up

MAST released four public stage-3 NIRCam mosaics from GO 12577
observation 004. The adjacent observation 003 stage-3 polygons exclude
the target position. The archived 004 visit is a separate exposure set,
with a telescope orientation about 65° from October. We used verified
FITS byte ranges, required positive pixel weight, and registered and
matched the point-spread functions using nearby sources. The 2025 and
2026 images were measured at the same position in each filter. The
October-to-November baseline is **45.83 days** in F200W and F277W and
**45.78 days** in F150W and F356W, using stage-3 exposure start times.
[STScI visit status](https://www.stsci.edu/jwst-program-info/visits/?program=12577) ·
[MAST and public cloud holdings](../results/jwst_cross_detector/module_b_001_release_20261125.json) ·
[Orientation and foreground measurements](../results/jwst_cross_detector/module_b_001_orientations_and_gaia.json).

| Filter | Oct 2026 − Oct 2025 (nJy) | Nov 2026 − Oct 2025 (nJy) | Nov 2026 − Oct 2026 (nJy) |
| --- | ---: | ---: | ---: |
| F150W | +30.3 ± 5.3 | +11.0 ± 5.3 | −18.3 ± 6.1 |
| F200W | +35.9 ± 4.3 | +1.3 ± 4.0 | −33.1 ± 4.2 |
| F277W | +27.8 ± 3.6 | +4.1 ± 3.8 | −21.7 ± 3.7 |
| F356W | +24.4 ± 3.5 | +1.0 ± 3.7 | −24.5 ± 3.7 |

Values use a 0.24″ radius. Errors are the local aperture MAD scaled
to a Gaussian-equivalent scatter. The estimates share images and
matching references. November is within 1.1 local scatter of the
October 2025 baseline in three filters. F150W retains a marginal
positive residual. In F200W the November baseline excess is 1.3 nJy
compared with 35.9 nJy in October, with a direct decline of 33.1 nJy
between the two visits. The observing cadence leaves the dates of the
onset and peak unresolved.

The fitted centers of the compact October excess and the fading light
are separated by 9 mas in F150W, 11 mas in F200W and 21 mas in F277W.
These are point estimates and the fits share the bright October
epoch. Agreement at that scale and persistence across October
dithers support a single variable component. The 60″ Gaia DR3 cone
returned three sources. The nearest is about 26″ away, both at the
catalogue epoch and after propagating the available proper motions.
The JPL two-pass small-body search returned no matches within the
0.05° by 0.05° coordinate box at the F200W and F150W October
midpoints, using Webb's Earth-centered Horizons ephemeris and a
predicted visual magnitude cutoff of 28.5. Objects fainter than
these optical catalogue limits remain outside the checks.
[Gaia DR3 catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/355) ·
[JPL Small-Body Identification API](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html) ·
[Relative fits and signed photometry](../results/jwst_cross_detector/module_b_001_november_photometry.json).

![November JWST follow-up of JADES 103607 showing the observed fade and the compact negative residual](../figures/jwst_cross_detector/module_b_001_november_photometry.png)

The refreshed public TNS snapshot dated 25 November at 00:00 UTC contains 213,805
entries, with none within 5″. The public live cone search returned HTTP 403. GO 8060 and GO 12577 public APT downloads
still identify JADES 103607 as a galaxy entry and show no `trans` label
within 1″. The earlier JADES transient sample and the variability
catalogues above were also checked. Searches for the JADES ID and
event coordinates yielded no earlier public report of the October
2026 event. These observations support a previously unreported
photometric event in the records searched. They leave publication
priority beyond those records, the precise host association and the
event type open.
[25 November TNS and APT receipts](../results/jwst_cross_detector/module_b_001_release_20261125.json) ·
[Earlier JADES transient sample](https://arxiv.org/html/2406.05060v4).

#### Joint three-epoch uncertainty analysis

A preprint cross-check brings all three STScI epochs to the October 2025
grid and an approximately common point-spread function in each filter.
It uses 168–174 paired control apertures per filter to estimate local
scatter on the signed contrasts and retain their shared-epoch
covariance. The jointly registered F200W excess is +37.8 ± 3.8 nJy
in October and +1.8 ± 4.1 nJy in November relative to October 2025.
The F200W decline is 36.0 ± 3.7 nJy. The signed rise and fade persist
across six aperture and smoothing choices in each of the four filters.
The table above uses pair-specific rather than joint matching.
[Joint measurements and control samples](../results/jwst_cross_detector/module_b_001_joint_epoch_errors.json) ·
[Matched F200W images](../figures/jwst_cross_detector/module_b_001_preprint_f200w.png) ·
[Signed flux differences and scatter](../figures/jwst_cross_detector/module_b_001_joint_epoch_errors.png).

#### Native-pixel check of the fade

We measured 12 calibrated November detector exposures and the 24
corresponding October exposures, using the released FITS files and
the same reference positions and local sky apertures in each visit.
The October visits place the target on NRCB4 and NRCBLONG. In
November it falls on NRCA1 and NRCALONG. Photometry integrates the
original detector pixels at a fixed sky position. We used local
flux-scale references in F150W and F200W and the pipeline calibration
in both long-wavelength bands. The uncertainties below are robust
scatters of differences in matched sky apertures.
[Archive products and native-pixel fits](../results/jwst_cross_detector/module_b_001_native_november_fade.json).

| Filter | Nov 2026 − Oct 2026, 0.24″ (nJy) | Pairs with a decline / usable pairs |
| --- | ---: | ---: |
| F150W | −17.4 ± 6.4 | 6 / 6 |
| F200W | −29.2 ± 5.6 | 9 / 9 |
| F277W | −19.5 ± 5.0 | 4 / 4 |
| F356W | −20.7 ± 4.5 | 4 / 4 |

The decline has the same sign at all three tested aperture radii
in all four bands. A separate fit to the zero-flag detector pixels
in F150W, F200W and F277W puts every November core amplitude below
every October core amplitude. This ordering persists after excluding
the brightest pixel from each fit, and at all three tested fixed
core widths. The differences between pairs share exposures.
The stage-3 and native-pixel analyses share the November observation.
The photometry uses finite apertures and leaves cross-detector
point-spread-function differences as a source of calibration uncertainty.
In the 2025 F277W data, too few dither apertures passed the mask to
measure a baseline difference at 0.24″.

![Native F200W images from three epochs and four-band signed flux differences](../figures/jwst_cross_detector/module_b_001_native_november_fade.png)

#### Historical and post-fade JWST/MIRI imaging

The MIRAGE programme GO 10202 observed GOODS-S on 30 November
and 2 December 2026, after the NIRCam fade. The 30 November F1000W
mosaic's published outline encloses the source, but its central
weight is zero and the nearest usable pixel is 7.32″ away. The
target pixels in all 14 calibrated F1000W detector images carry
`DO_NOT_USE` and `NO_FLAT_FIELD`. The NIRCam grism from the same
visit misses the position in the archive geometry. The 30 November
data provide no target flux or upper limit.
[MIRAGE programme and visit status](https://www.stsci.edu/jwst-program-info/program/?program=10202) ·
[JWST pixel flags](https://jwst-pipeline.readthedocs.io/en/stable/jwst/references_general/references_general.html).

On 2 December, one public F770W detector exposure starting at
16:21:29.908 UTC reaches the target at the edge of the usable field.
It gives **+0.34 ± 0.11 µJy**, with a nominal five-scatter depth of
0.55 µJy. The aperture uses 98.4% of its area when pixels carrying
only the jump-detection flag are retained. Using zero-flag pixels
leaves 57.3% of the area, below the coverage requirement. The
single-frame result remains tentative. Any quiescent contribution
is unknown. The available F560W images yield no target aperture.

The public stage-3 F770W mosaic released by 3 December gives
**+0.196 ± 0.079 µJy** at the same position, with a nominal
five-scatter depth of **0.395 µJy**. Seven of 52 local control
apertures are at least as far from their median as the target.
The FITS context plane assigns every pixel touching the target
aperture to the same 16:21:29.908 UTC exposure, one of eight
association members. The mosaic and detector estimates share
that exposure. The resampled measurement keeps the post-fade
signal below three times the local scatter.
[JWST resampling context documentation](https://jwst-pipeline.readthedocs.io/en/stable/jwst/resample/main.html#context-image) ·
[Mosaic photometry and contributing input identifiers](../results/jwst_cross_detector/module_b_001_miri_stage3.json).

![Observed MIRI F770W mosaic, its per-pixel exposure count, and detector and mosaic flux estimates from the same exposure](../figures/jwst_cross_detector/module_b_001_miri_stage3.png)

The independent historical GO 5407 visits give valid F1000W
photometry on 19 November 2024 and 18 November 2025. A 0.506″
aperture and the recommended MIRI annulus and point-source correction
give **−0.24 ± 0.27 µJy** and **+0.67 ± 0.27 µJy** in the public
mosaics. The signed 2025 minus 2024 difference is **+0.87 ±
0.27 µJy** with 69 paired controls. Moving the newer apertures by
one nominal pixel in the four cardinal directions gives differences
of +0.65 to +0.95 µJy. The two usable detector exposures
per visit yield medians of **+0.54 ± 0.33 µJy** and **+0.64 ±
0.32 µJy**. The corresponding difference is **+0.18 ± 0.57 µJy**.
The two 2024 detector estimates span **−0.55 to +1.53 µJy**.
All quoted uncertainties are scaled median absolute deviations
from nearby control apertures.
The dependence on the reduction and the individual exposures leaves
earlier mid-infrared variability unverified. The late F770W exposure
samples a different band and a different date from the October event.
[MIRI aperture calibration](https://jwst-docs.stsci.edu/jwst-mid-infrared-instrument/miri-performance/miri-zero-magnitude-flux-densities-aperture-corrections-and-color-corrections) ·
[Image receipts and coverage query](../results/jwst_cross_detector/module_b_001_miri_followup_products.json) ·
[Signed fluxes, control apertures and detector checks](../results/jwst_cross_detector/module_b_001_miri_followup.json).

![Observed MIRI cutouts and signed photometry. The magenta circle marks the fixed JWST aperture and the teal cross marks JADES 103483. The late F1000W panel shows the coverage gap.](../figures/jwst_cross_detector/module_b_001_miri_followup.png)

#### Updated publication and registry search

The public TNS snapshot dated 26 November 2026 at 00:00 UTC
contains 213,849 entries. None lies within 5″ of the transient.
We also joined all 83 published JADES Transient Survey II names to
unique TNS positions. The nearest is AT 2022aewg at 33.75″.
The source ID, coordinates, date, and JWST programme searches found
no earlier public report of this October 2026 event. The published
survey covers earlier observations and supplies a positional
cross-check. The registry timestamp and search terms delimit the
priority assessment.
[JADES Transient Survey II](https://arxiv.org/abs/2607.12018) ·
[Transient Name Server](https://www.wis-tns.org/) ·
[Search terms, catalogue joins and receipts](../results/jwst_cross_detector/module_b_001_priority_20261126.json).

#### Additional host spectra and planned coverage

The 26 November position search found no published spectroscopic
entry within 1 arcsec of the transient in these five additional
catalogue checks. DAWN found four extractions of the same nearby
galaxy, JADES 103483. Its spectrum belongs to a source 1.559 arcsec
away. The closest ACES entry has no measured redshift.

| Catalogue | Rows checked | Nearest entry (arcsec) |
| --- | ---: | ---: |
| ACES, 60 arcsec cone | 38 | 4.195 |
| VUDS DR1, 60 arcsec cone | 9 | 9.454 |
| VANDELS DR4, 60 arcsec cone | 6 | 44.066 |
| SMILES DR2, full release | 166 | 38.196 |
| DAWN NIRSpec, local extraction query | 4 | 1.559 |

[ACES](https://doi.org/10.1111/j.1365-2966.2012.21524.x) ·
[VUDS DR1](https://doi.org/10.1051/0004-6361/201527963) ·
[VANDELS DR4](https://doi.org/10.1051/0004-6361/202040059) ·
[SMILES DR2](https://arxiv.org/abs/2508.12599) ·
[DAWN JWST Archive](https://dawn-cph.github.io/dja/) ·
[Catalogue and observing-plan checks](../results/jwst_cross_detector/module_b_001_followup_20261126.json).

The 13 December check of the JADES DR4 v1.2.1 catalogue searched
3,387 GOODS-S rows with sky coordinates. Three entries lie within 10″
and zero lie within 1″. The closest is JADES 103483 at 1.559″, with
catalogue redshift **z = 5.249704** and quality flag A. Its released
prism and G140M, G235M and G395M products from 2023 each give five
slitlet polygons. In every mode, the closest polygon edge is 0.961″
from the transient position. The four files match the catalogue
target ID, tier and sky position. The catalogue PID is 1180 and the
four FITS headers give PROPOSID 1286. The geometry check uses the
polygons in the FITS files. The redshift belongs to JADES 103483.
The 2026 transient still lacks a spectroscopic host redshift.
[JADES DR4 data](https://jades-survey.github.io/scientists/data.html#jades-data-release-4-the-full-spectroscopic-sample) ·
[DR4 spectroscopic catalogue paper](https://doi.org/10.1093/mnras/stag939) ·
[Slitlet coordinates and FITS receipts](../results/jwst_cross_detector/module_b_001_jades_dr4_slitlets.json).

![Observed NIRCam F150W archive image showing the 2026 transient position and the separate JADES 103483 prism slitlets](../figures/jwst_cross_detector/module_b_001_jades_dr4_slitlets.png)

The 26 November GO 12577 archive and DAWN inventory showed no
later covering exposure than the 24 November visit. The MIRAGE
observations above were obtained under a separate programme. The
current GO 12577 schedule lists 3 to 5 January 2027 for observations
005 and 006. The transient lies outside all twelve corresponding MAST
planning polygons. The nearest edges of the two pointings are 15.48
and 1.31 arcsec away, respectively. Observation 010 has a nominal
NIRSpec footprint encompassing the coordinates, with an inactive
status and no target slit in the checked planning file. These are
public planning snapshots and can change.
[STScI visit status](https://www.stsci.edu/jwst-program-info/visits/?program=12577) ·
[Previous slit-assignment check](../results/jwst_cross_detector/module_b_001_priority_20261126.json).

![JWST programme footprints and nearest spectroscopic catalogue entries](../figures/jwst_cross_detector/module_b_001_followup_20261126.png)

We propagated the transient and galaxy coordinates through the CRDS
distortion and dispersion models for 18 archived NIRCam grism exposures.
The generated dispersion agreed with the archived pipeline extractions
in the wavelength-coordinate check, whose per-exposure 95th-percentile
absolute residual was at most 0.00000023 microns. This comparison checks
the reconstruction of the same calibration model. At the catalogue
photometric estimate of z = 2.47, the 3.308 micron [S III] line, He I
at 3.759 microns and Paschen gamma at 3.797 microns fall on the science
detector in eight GTO 4549 F356W exposures. Paschen beta at 4.449 microns
falls on the science detector in eight FRESCO F444W exposures. All
exposures predate the event.
[GTO 4549](https://www.stsci.edu/jwst-program-info/program/?program=4549) ·
[FRESCO survey](https://doi.org/10.1093/mnras/stad2411) ·
[Per-exposure geometry and calibration receipts](../results/jwst_cross_detector/module_b_001_grism_host_coverage.json).

![First-order grism wavelength coverage at the transient position](../figures/jwst_cross_detector/module_b_001_grism_host_coverage.png)

#### Line measurements on the archived detector pixels

We measured 14 line and redshift combinations at the JADES 103607
catalogue position, using 16 pre-event grism exposures with trace
coverage. Each combined result uses five to eight exposures split
between two visits for F356W or two exposure sequences for F444W.
We divided each detector count-rate cutout by its pipeline flat,
masked flagged pixels except those carrying only the jump-detection
flag, and removed a local sky and continuum estimate. The uncertainty
shown is the scaled median absolute deviation of eight apertures
offset across the trace. It measures local scatter in instrumental
count rate.
[JWST ramp fitting](https://jwst-pipeline.readthedocs.io/en/1.20.2/jwst/ramp_fitting/description.html) ·
[Detector ranges, individual apertures and split measurements](../results/jwst_cross_detector/module_b_001_grism_host_lines.json).

| Line at trial z = 2.47 | Observed wavelength (microns) | Signed rate excess (mDN/s) | Exposures used |
| --- | ---: | ---: | ---: |
| [S III] 9531 | 3.3080 | +15.7 ± 42.1 | 6 |
| He I 10830 | 3.7592 | +8.5 ± 17.4 | 7 |
| Paschen gamma | 3.7966 | +0.2 ± 41.1 | 5 |
| Paschen beta | 4.4491 | −76.7 ± 35.9 | 8 |

No positive residual exceeds the local control scatter in the
combined apertures at any of the four trial redshifts. At the
Paschen beta wavelength for z = 2.47, the stacked detector image
shows a bright band parallel to the expected trace, displaced by
several cross-dispersion pixels. The line measurement is affected
by the structured local background. The Paschen gamma aperture at
z = 2.2459 also has a large negative residual. Neither supports
a secure host redshift. The calibrated injection test below measures
sensitivity in the presence of the observed background and overlapping
spectral traces.

![Measured spectral apertures with empirical error bars and native FRESCO detector pixels around the predicted Paschen beta wavelength](../figures/jwst_cross_detector/module_b_001_grism_host_lines.png)

#### Calibrated emission-line recovery before the transient

We inserted pixel-integrated Gaussian emission lines into the flat-fielded
detector data at the 2026 transient position, at the JADES 103607
catalogue position, and in eight apertures offset across each trace.
The compact profile uses Gaussian standard deviations of 1.15 pixels
along dispersion and 1.0 pixel across it. The broader profile uses
2.0 and 1.45 pixels. Each injection uses the archived first-order
CRDS photometric response for its filter and detector. The line integral
uses the narrow-line approximation and the nominal pixel area. That
area matches the value inferred from the archived flux density,
surface brightness and extraction pixel count in each exposure. The data are from
FRESCO in November 2022 and GO 4549 in September and October 2025.
[JWST pipeline photometric calibration](https://jwst-pipeline.readthedocs.io/en/3.0.0/jwst/photom/main.html) ·
[Response tables, aperture measurements and coverage gaps](../results/jwst_cross_detector/module_b_001_grism_recovery.json).

We required at least two usable exposures in each of two groups. An injected
line had to exceed three times the local scaled median absolute deviation in
the combined measurement and 1.5 times that scatter in each group. The
threshold below is the smallest tested injected flux that passes at the target
position and at seven or more of the eight offset apertures, with recovery
maintained at all larger tested fluxes. Each offset aperture was assessed
against the other seven. These correlated controls give conditional
sensitivity for the tested profiles and local backgrounds.

| Trial z = 2.47, transient position | Signed line excess ± local scatter | First stable recovery, compact | First stable recovery, broader |
| --- | ---: | ---: | ---: |
| He I 10830 | −0.22 ± 0.18 | 2.0 | 3.0 |
| Paschen beta | −0.44 ± 0.16 | 1.5 | 2.0 |
| Paschen gamma | +0.48 ± 0.34 | 3.0 | 3.0 |

Fluxes in the table are in units of 10⁻¹⁸ erg cm⁻² s⁻¹. None of the
27 line, redshift and position combinations with sufficient data passed
the detection rule at zero injected flux. At the galaxy position, [S III]
9531 at z = 2.47 first recovered at 3.0 in these units for both profiles.
The same line at the transient position had four usable exposures in
one group and one in the other, short of the two-per-group requirement.
The observed FRESCO image shows a bright
parallel band next to the predicted Paschen beta trace. Its contribution
is present in the real and injected measurements. The injections quantify
the sensitivity under these conditions without assigning a confidence
level or a redshift to the host.

![Observed FRESCO detector cutout at the expected Paschen beta trace and the measured recovery of Gaussian lines injected into the archived exposures](../figures/jwst_cross_detector/module_b_001_grism_recovery.png)

#### A dispersed source overlaps the historical Paschen beta aperture

We searched 4,032 JADES DR2 photometry entries within 70″ of the
transient for overlapping first-order FRESCO traces. Sixteen catalogued
sources project within eight cross-dispersion pixels of the expected
Paschen beta location at trial z = 2.47. The strongest match to the
bright band is **JADES 198839** at ICRS 53.1793442°, −27.8125939°,
29.695″ from the transient in direct imaging. Its predicted trace is
within one detector pixel of the measured band centre in all eight
exposures, with median absolute separation 0.50 pixels. The contaminant
falls near 3.986 microns in its own spectrum where it crosses the
transient's 4.449-micron line window. The next closest trace is within
one pixel in six exposures and belongs to a source with a catalogue
F444W flux of 6.8 nJy, compared with 11.65 µJy for JADES 198839.
[JADES DR2 photometry](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=V%2F159%2Fgskron) ·
[FRESCO survey](https://doi.org/10.1093/mnras/stad2411) ·
[Trace projections and frame-by-frame measurements](../results/jwst_cross_detector/module_b_001_fresco_overlap.json).

Assuming a flat flux density in frequency, the F444W catalogue flux
predicts a median 268 mDN/s per dispersion column when integrated
across the JADES 198839 trace. The measured cross-trace Gaussian fits
in the sidebands give a median 172 mDN/s per column, with individual
values from 92 to 465 mDN/s. The catalogue position and brightness
support JADES 198839 as the main contributor. The simplified continuum
estimate leaves the source colour, morphology and other projected light
unmodelled.

We separately fitted a compact line at the transient trace and a line
at the overlapping trace, allowing a smooth continuum for each.
With the contaminant centred on the predicted trace, the signed
transient Paβ flux was **−0.30 ± 0.24**. With the contaminant
centred on the measured sideband ridge, it was **−0.22 ± 0.16**.
Both values are in 10⁻¹⁸ erg cm⁻² s⁻¹ with errors from the scaled
median absolute deviation of eight shifted dispersion windows. The
two FRESCO sequences each give negative fitted amplitudes in both
models. The same data enter both fits. These measurements leave Paβ
undetected at the transient position and the transient's host redshift
open.

![Observed FRESCO spectral overlap, cross-dispersion sideband profiles, and the DAWN JWST F444W image of JADES 198839](../figures/jwst_cross_detector/module_b_001_fresco_overlap.png)

#### Historical cross-survey comparison

The aim is to test for activity at the transient position in observations
from years or decades before the JWST event. This requires three checks.

- Establish which images actually cover the position and record dates,
  bandpasses and local depth. A catalogue can miss a variable source
  that is faint in its combined image.
- Compare separate epochs within each band with matched control
  apertures and check the images for blends. Measure how much of a
  repeat flare the historical data could recover before using a
  nondetection to limit recurrence.
- Use contemporaneous observations for independent confirmation of the
  2026 event. Use older surveys to test recurrence and persistent
  emission, and require additional evidence to identify the source class.

**Harvard photographic plate inventory.** The DASCH Data Release 7
exposure query at the JWST coordinates returns 6,611 rows from 6,558
plates. Of these, 4,839 rows have imaging, a plate solution and an
exposure date. They span October 1889 to September 1989 with a gap
in the 1960s. The query
includes coverage inferred from observing logbooks and can return
multiple exposures for one plate. The archive reports a local APASS
B limiting magnitude for 1,321 dated imaging rows. Those limits
provide depth estimates for selection, and actual target measurements
require checking the extracted pixels.
[DASCH DR7 exposure metadata](https://dasch.cfa.harvard.edu/dr7/exposurelist-columns/) ·
[Archive inventory and cutout receipts](../results/jwst_cross_detector/module_b_001_dasch_products.json).

**Harvard plate image measurements.** We retrieved the earliest three
eligible exposures, one eligible exposure per decade ranked by the
archive's APASS B depth, and the exposure with the deepest ATLAS
estimate. We screened for a dated plate solution, at least five minutes
of exposure and a physical edge margin of 1.5 cm. We used the released
20′ DASCH cutouts, which the archive interpolates onto a common sky
projection. For each image we propagated Gaia DR3 positions to its
observation date and required at least five matched stellar peaks
to verify the local registration and image contrast.

We measure the signed scan contrast in a 7.2″ aperture against a
12–18″ local sky annulus. The uncertainty is the robust scatter of
nearby control apertures. We measure isolated Gaia stars with
(0.2 le G_{m BP}-G_{m RP}le 1.4) the same way. The fraction
reaching the five-scatter threshold is an empirical sensitivity
check for point sources with comparable colours. The response of the
plate is nonlinear, and the Gaia passband differs from the plate
emulsion. The measurements apply to the selected exposures and leave
fainter or short-lived activity between them unresolved.
[Gaia DR3 catalogue definitions](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_tables/ssec_dm_gaia_source.html) ·
[DASCH astrometric limitations](https://dasch.cfa.harvard.edu/dr7/ki/incorrect-astrometry/).

All 13 cutouts were retrieved. Nine passed the position and aperture
checks. The three 1889 plates and the 1895 plate had too few stellar
matches to verify target placement. The measured plates have 6–28
stellar matches, median position residuals of 0.42–1.86″, and 97–98
control apertures per measurement.

| Date | Harvard plate | Target contrast / local scatter | Recovered at Gaia BP 14–15 | Recovered at Gaia BP 16–17 |
| --- | --- | ---: | ---: | ---: |
| 1902-10-21 | b30945 | −0.07 | 2/3 | 0/6 |
| 1916-12-05 | b49323 | +1.71 | 1/3 | 0/6 |
| 1929-12-07 | a14400 | +2.32 | 3/3 | 3/6 |
| 1935-09-06 | b60176 | −0.47 | 3/3 | 2/6 |
| 1935-09-21 | mf21104 | +0.93 | 3/3 | 6/6 |
| 1944-09-24 | b69917 | +0.99 | 3/3 | 1/6 |
| 1951-01-30 | b75708 | +1.32 | 3/3 | 0/6 |
| 1972-11-09 | dsb00429 | +1.03 | 2/3 | 0/6 |
| 1981-10-19 | dsb00812 | +0.66 | 2/3 | 0/6 |

No measured exposure reaches the five-scatter threshold. The largest
signed target contrast was +2.32 times the local scatter in 1929,
or +2.46 with an 18–24″ background annulus. On the 21 September 1935
plate, all six colour-selected comparison stars at Gaia BP 16–17
were recovered. Its target stamp contains a dark streak nearby,
and the target measurement is +0.93 with the main annulus and +0.82
with the larger annulus. The star counts show the finite recovery
sample at each date. These data constrain bright optical activity
during the selected exposures. They leave a repeat at the faint scale
of the JWST event untested.
[Signed aperture contrasts, alternate annuli and individual stellar trials](../results/jwst_cross_detector/module_b_001_dasch.json).

![Observed Harvard photographic plate cutouts from 1902 to 1981 and signed aperture measurements with local scatter](../figures/jwst_cross_detector/module_b_001_dasch.png)

The Digital Access to a Sky Century @ Harvard project supplied these
plate scans. NSF grants AST-0407380, AST-0909073 and AST-1313370
supported DASCH. The Smithsonian American Women’s History Initiative
Pool supported Data Release 7.
[Grindlay et al. (2012)](https://doi.org/10.1017/S1743921312000166) ·
[DASCH acknowledgment guidance](https://dasch.cfa.harvard.edu/citing/).

**Palomar and UK Schmidt photographic plates, 1955–1999.**
Five distinct exposures have usable pixels at the target in the
Digitized Sky Survey (DSS). The Palomar O and E exposures share the
calendar date shown in their headers. The archive returns the same
1981 plate under both the DSS1 and southern blue selections. We count
that exposure once. We retain the raw FITS date strings and use only
the recorded calendar dates because the 1955 time strings are not
valid ISO times.

We align the 15′ FITS cutouts to nearby Pan-STARRS1 point sources.
Median astrometric residuals after a local translation are
0.43–0.78″. We measure the sum in a 4.5″ radius after subtracting
the median of an 8–12″ annulus and compare the result with 92 nearby
control apertures. No target measurement reaches the five-scatter
threshold. For a local sensitivity check, we apply the same threshold
at the catalogue positions of isolated Pan-STARRS1 stars with
(0.03 le g-r le 1.15) and (-0.15 le r-i le 0.65).

| Date | Plate | Exposure (min) | Target signal / local scatter | Example recovery in the nearest Pan-STARRS1 band |
| --- | --- | ---: | ---: | --- |
| 1955-12-16 | Palomar POSS-I O, OQ30 | 7 | +1.71 | 5/5 at g = 18.5–19.5 |
| 1955-12-16 | Palomar POSS-I E, ES30 | 40 | +0.78 | 6/6 at r = 17.0–18.5 |
| 1981-09-08 | UK Schmidt SERC-J, J7181 | 70 | +0.38 | 6/6 at g = 19.5–20.5 |
| 1997-01-02 | UK Schmidt AAO-SES, OR17388 | 60 | −0.83 | 4/4 at r = 19.0–20.0 |
| 1999-12-13 | UK Schmidt SERC-I, I18686 | 90 | +0.54 | 9/9 at i = 17.0–19.0 |

The denominators are the number of selected stars in each magnitude
interval. These small samples calibrate the visibility of bright
point sources with comparable colours during the individual exposures.
The photographic scans are nonlinear and the modern filters differ
from the plate emulsions. A faint or strongly reddened repeat like
the JWST event and activity between the exposure dates remain
unconstrained by these plates.
[MAST Digitized Sky Survey data use](https://archive.stsci.edu/dss/acknowledging.html) ·
[FITS receipts, aperture measurements and per-star recovery](../results/jwst_cross_detector/module_b_001_dss.json).

![Observed Palomar and UK Schmidt DSS images with target apertures and local stellar recovery curves](../figures/jwst_cross_detector/module_b_001_dss.png)

The Space Telescope Science Institute produced the scans with support
from NASA grant NAG W-2166. The National Geographic Society and
Caltech produced the Palomar survey. The UK Schmidt plates were
taken by the Royal Observatory Edinburgh and Anglo-Australian
Observatory. The individual Palomar headers credit STScI/AURA and
the UK Schmidt headers credit AAO/ROE.

**ROSAT PSPC, 1991 and 1997.** Photon events in the RASS field
RS932209N00 and three February 1997 pointings have exposure across
the 120-arcsec aperture. The selected events have PI channels 11–240
and standard status zero. We estimate the background with a
180–300-arcsec annulus weighted by the merged exposure map. Two
additional 1997 pointings were screened out because part of the source
aperture has zero exposure. The dates in the table describe the local
events. The RASS date uses the nominal spacecraft clock at day precision.

| Sequence | Local date | Mean exposure (s) | Counts | Expected background | 99.87% upper count rate (s⁻¹) |
| --- | --- | ---: | ---: | ---: | ---: |
| RS932209N00 | 1991-01-25 | 40.5 | 1 | 0.27 | 0.221 |
| RP190075N00 | 1997-02-07 | 1,768 | 30 | 29.35 | 0.0285 |
| RP190479N00 | 1997-02-07 | 2,321 | 33 | 38.47 | 0.0234 |
| RP190477N00 | 1997-02-17 | 1,266 | 20 | 19.00 | 0.0296 |

The conditional on/off probabilities range from 0.38 to 0.81. The
one-sided Poisson bounds assign all aperture counts to the target and
use the mean aperture exposure. They omit point-spread and
spectral-response corrections.
[NASA RASS products](https://heasarc.gsfc.nasa.gov/docs/rosat/rass.html) ·
[NASA ROSAT archive schema](https://heasarc.gsfc.nasa.gov/W3Browse/rosat/rosmaster.html) ·
[ROSAT spacecraft clock calibration](https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/abc.html).

**SRG/eROSITA, 2020 and the three-scan coadd.** The DR1 event tables
embedded in the two released count images reproduce the 40-arcsec
aperture totals exactly. Events within 3 arcmin fall on 31 January
and 1 February 2020. The soft image contains one aperture photon
against 1.60 background counts over 217 s of corrected exposure.
The hard image contains zero against 0.67 over 162 s. The separate
eRODat point-source limits use the archive's 75% encircled-energy
apertures and an absorbed power law with photon index 2 and
hydrogen column 3 × 10²⁰ cm⁻².

| Release | 0.2–2.3 keV upper flux (erg cm⁻² s⁻¹) | 2.3–5.0 keV upper flux (erg cm⁻² s⁻¹) |
| --- | ---: | ---: |
| DR1, first scan | 3.80 × 10⁻¹⁴ | 4.77 × 10⁻¹³ |
| DR2, first three scans | 2.19 × 10⁻¹⁴ | 2.85 × 10⁻¹³ |

The table uses the smooth-background 99.87% upper bounds. Both
releases' main and hard catalogues return no match within 3 arcmin.
DR2 includes the DR1 photons and its public products give
an aggregate limit across the three scans. The individual visits
have no sensitivity estimate in this analysis. The Chandra source
about 13 arcsec away lies inside both missions' apertures. These
observations constrain historical X-ray emission at the position and
leave short flares between sampled times and the 2026 event untested.
[DR1 product definitions](https://erosita.mpe.mpg.de/dr1/eSASS4DR1/eSASS4DR1_ProductsDescription/products_description_dr1.html) ·
[Tubín-Arenas et al. 2024](https://www.aanda.org/articles/aa/pdf/2024/02/aa46773-23.pdf) ·
[Ramos-Ceja et al. 2026](https://arxiv.org/abs/2607.27772) ·
[DR2 flux-limit definitions](https://erosita.mpe.mpg.de/dr2/AllSkySurveyData_dr2/UpperLimitServer_dr2/) ·
[Archive receipts](../results/jwst_cross_detector/module_b_001_xray_surveys_products.json) ·
[Aperture measurements](../results/jwst_cross_detector/module_b_001_xray_surveys.json).

![Observed soft and hard eROSITA count images and ROSAT event maps, with the JWST apertures and nearest Chandra source marked](../figures/jwst_cross_detector/module_b_001_xray_surveys.png)

**WISE and NEOWISE, January 2010 to January 2024.** The IRSA
position query returns 825 W1/W2 products from 417 distinct
Level 1b scan frames. A gap longer than 10 days separates 24
observing windows. The first frame dates to 23 January 2010
and the last to 10 January 2024. The metadata report frame
quality 5 or 10 for 392 W1 and 401 W2 products.

We measured the released original WISE and extended unWISE
neo11 stacks. The target lies on tile 0523m273 in both
releases. The neo11 headers use `EPOCH=-1` to identify a
full-depth coadd. We excluded that card when constructing
the celestial WCS because wcslib otherwise interprets it
as an old FK4 equinox. The target falls at the same pixel
coordinates in both releases after this correction. Each
measurement uses an 8.25″ aperture, a 17″–25″ background
annulus and 73 local control apertures.

| Stack | Band | Signed aperture excess (µJy) | 5 × aperture scatter (µJy) |
| --- | --- | ---: | ---: |
| Original WISE | W1, 3.4 µm | +2.27 ± 15.54 | 77.7 |
| Original WISE | W2, 4.6 µm | +8.98 ± 14.02 | 70.1 |
| WISE + NEOWISE-R, neo11 | W1, 3.4 µm | −4.09 ± 9.19 | 46.0 |
| WISE + NEOWISE-R, neo11 | W2, 4.6 µm | +6.05 ± 10.70 | 53.5 |

The adopted uncertainties account for the measured scatter
of control apertures. Both stacks show no significant aperture
excess. The deeper stack's aperture sensitivity is about
2,000 times the measured October JWST brightening in the
nearby F356W and F444W passbands. The fluxes use different
apertures and bandpasses. The stacks share observations and
blend nearby galaxies. They constrain the time-averaged
signal. The measurement of the 26–27 January 2011 visit is described
below with the VISTA comparison.
[WISE single-exposure inventory](https://irsa.ipac.caltech.edu/ibe/docs/wise/merge/merge_p1bm_frm/) ·
[Lang 2014](https://doi.org/10.1088/0004-6256/147/5/108) ·
[Meisner, Lang and Schlegel 2017](https://doi.org/10.3847/1538-3881/153/1/38) ·
[unWISE release and calibration references](https://irsa.ipac.caltech.edu/data/WISE/unWISE/overview.html) ·
[Visit dates, aperture measurements and archive receipts](../results/jwst_cross_detector/module_b_001_wise_history.json).

![Observed WISE W1 and W2 images at the transient position from the original and extended mission stacks](../figures/jwst_cross_detector/module_b_001_wise_history.png)

**SPHEREx, July 2025 to September 2026.** The public IRSA
Level 2 plane query returned 295 DR1 and 148 QR3 spectral images
whose published footprints cover the fixed JWST position. The
products group into three well-sampled periods and four later
detector images. We compared the TAP timestamps with the FITS
exposure times. At each position, the detector's spectral
calibration gives the local wavelength and bandwidth.

We subtract the archived zodiacal-light model and convert
surface brightness to flux per pixel with the released solid-angle
map. We sample the local effective PSF on the native detector
grid and fit its amplitude with a residual background plane.
The fit uses unflagged pixels and retains pixels flagged only
as a known source or fully sampled. Eight nearby control
positions and the fit residuals provide checks on the
uncertainties. Two-position fits quantify how strongly flux
at the JWST position covaries with the separate galaxy
JADES 103483, 1.54″ away.
[SPHEREx data release guide](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-releases/) ·
[SPHEREx calibration and cutout documentation](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-access/) ·
[IRSA effective PSF tutorial](https://caltech-ipac.github.io/irsa-tutorials/spherex-psf/).

All 443 spectral planes were retrieved. In 34, masking or insufficient
PSF coverage prevented a fit. Two more lack a calibrated wavelength at
the position. The remaining 407 yielded signed fluxes.

| UTC observation window | Planes | Usable fits | Channels | Median nominal 5σ channel depth (µJy) |
| --- | ---: | ---: | ---: | ---: |
| 21 Jul–15 Aug 2025 | 147 | 138 | 95 | 156 |
| 18 Jan–7 Feb 2026 | 148 | 128 | 89 | 144 |
| 21 Jul–5 Aug 2026 | 144 | 137 | 100 | 149 |
| 27 Aug–4 Sep 2026 | 4 | 4 | 4 | 201 |

The first three windows give unresolved fluxes of +32.1 ± 27.7,
+2.8 ± 22.3 and +5.8 ± 23.7 µJy in the nominal 3.570 µm channel.
The errors are 1σ. The corresponding nominal 5σ depths are
111–138 µJy, roughly 4,600–5,700 times the +24.4 ± 3.5 nJy
JWST F356W brightening. This sensitivity comparison uses nearby
wavelengths from different passbands. A repeat at the JWST
amplitude would fall below the SPHEREx sensitivity.

We compared channels populated by at least two exposures in each
window and sharing at least half of the narrower estimated passband.
Among 62 eligible differences, the largest was a decrease of
102 ± 58 µJy at 4.005 µm from January–February to July–August
2026, or 1.77σ. The sparse late-August to September window
contributed no qualifying pair. Across the 407 two-position fits,
the median amplitude correlation between the transient position
and JADES 103483 was −0.95. Fitting both raised the median
formal uncertainty at the transient position by a factor of 3.28.
The unresolved comparison therefore constrains only brighter
changes in the blended footprint. It provides no evidence of
earlier variability at the available sensitivity.
[Signed fluxes, channel comparisons and calibration receipts](../results/jwst_cross_detector/module_b_001_spherex_history.json).

![Signed SPHEREx fluxes with one-sigma error bars and observed detector cutouts near 3.56 microns. The magenta circle and plus mark the JWST position. The teal cross marks JADES 103483.](../figures/jwst_cross_detector/module_b_001_spherex_history.png)

**Pre-existing optical light in HST F606W and F814W.** The Gaia-corrected
HLF v2.1 positions put optical components 90752 and 90713 at 0.083 and
0.744 arcsec from the pinned JWST coordinate. The earlier comparison used
the original catalogue columns without the Gaia correction. In the
archival Hubble mosaics, the brighter optical core lies 0.039 arcsec
(F606W) and 0.045 arcsec (F814W) from the October 2026 F200W difference
core after a local cross-band shift. Five surrounding galaxy cores give
a 68th-percentile registration residual of about 0.013 arcsec in both
bands. Differences in galaxy structure between bands also affect
centroids. The F606W aperture at the JWST position contains
32.22 ± 0.93 nJy within a radius of 0.12 arcsec, with uncertainty from
587 local apertures. These multi-epoch optical mosaics identify light
that predates the brightening. The measured proximity leaves the host
redshift and the possibility of superposed sources open.
[HLF catalogue and Gaia correction](https://arxiv.org/html/1908.05682) ·
[Hubble image products and measurements](../results/jwst_cross_detector/module_b_001_hst_optical_scene.json).

![Observed archival Hubble optical images, the 2025 JWST F200W image and the October 2026 F200W excess at the same position.](../figures/jwst_cross_detector/module_b_001_hst_optical_scene.png)

##### Hubble ultraviolet visits in 2015

Four Hubble Deep Ultraviolet Legacy Survey (HDUV) visits from
programme 13872 cover the pinned coordinate. We measured the
public WFC3/UVIS single-visit drizzled images in F275W and F336W
in February and November 2015. The science and weight images
give valid-pixel coverage at the target. We converted the count
rates using each image's inverse sensitivity and pivot wavelength.
The local background comes from a 0.55–0.87 arcsec annulus.
The visit-to-visit comparison differences the same sky apertures
in each filter and estimates its uncertainty from those paired
control differences. All four visits have 132 usable local
control apertures at radius 0.18 arcsec.
[HDUV observations](https://doi.org/10.5270/esa-l58iizo) ·
[STScI Hubble image calibration](https://hst-docs.stsci.edu/hstdhb/4-hst-data-analysis/4-6-analyzing-hst-images).

| HST visit | Filter | Signed flux in 0.18″ (nJy) |
| --- | --- | ---: |
| 17 February 2015 | F275W | −9.0 ± 9.0 |
| 20 February 2015 | F336W | +5.9 ± 8.1 |
| 14 November 2015 | F275W | −18.2 ± 11.0 |
| 16 November 2015 | F336W | +1.3 ± 6.9 |

November minus February is **−9.9 ± 15.3 nJy in F275W** and
**−5.3 ± 12.4 nJy in F336W**. The five-scatter sensitivities
to a change are **76.6 nJy** and **62.0 nJy**, respectively.
The signed differences stay within one local scatter at all four
tested radii from 0.12 to 0.36 arcsec. Moving the target aperture
by up to 0.10 arcsec per sky axis gives no positive visit flux
larger than 1.4 times its nominal scatter. The offsets test
sensitivity to modest registration errors around the archive
astrometry. There is no total-flux aperture correction.

The DAWN JWST Archive F336W stack combines the same eight
Hubble exposures in a separate reduction. It gives
**+1.2 ± 3.0 nJy** inside 0.12 arcsec, where the older
F606W mosaic gives **+32.2 ± 0.9 nJy**. These noncontemporaneous
measurements constrain a persistent ultraviolet counterpart
at the pinned coordinate. The four visits sample only their
2015 observing windows and leave the timing and physical cause
of the 2026 infrared event open.
[Signed fluxes, paired controls and FITS byte-range receipts](../results/jwst_cross_detector/module_b_001_hst_ultraviolet.json).

![Observed 2015 Hubble ultraviolet visit images with the JWST coordinate marked and signed aperture photometry with error bars](../figures/jwst_cross_detector/module_b_001_hst_ultraviolet.png)

**HST F850LP, August 2002 to February 2003.** Five public GOODS-S
ACS epoch tiles cover the transient position. We paired science and
weight arrays at native pixel indices, then measured 0.25–0.33 arcsec
shifts from surrounding cores to align the science images to the F814W
scene. The RMS residual offsets across the matched cores range from
0.023 to 0.050 arcsec. Differences use a 0.20-arcsec aperture and a
median reference formed from the other four epochs.

The largest positive residual was +38.4 ± 24.4 nJy on 22 September 2002.
All five differences are within 1.6 times the local control scatter.
Injected point sources with Gaussian FWHM of 0.09 or 0.13 arcsec
reached 90% recovery at the tested flux of 120 nJy on 20 December and
180 nJy in the four other epochs. The trials sample the registered
difference images. The epochs have unmatched PSFs and constrain optical
variation at the sampled times, with a different passband from the
near-infrared brightening.
[MAST GOODS v0.5 tiles](https://archive.stsci.edu/pub/hlsp/goods/v05/) ·
[Registered ACS measurements, recovery and file receipts](../results/jwst_cross_detector/module_b_001_hst_acs_f850lp_registered.json) ·
[Original ACS measurements before local registration](../results/jwst_cross_detector/module_b_001_hst_acs_goods_epochs.json).

![Five registered GOODS-S Hubble optical epochs and signed difference photometry with error bars.](../figures/jwst_cross_detector/module_b_001_hst_acs_f850lp_registered.png)

**HST F160W, October 2010 to February 2012.** The target has
positive central weight in ten of the 13 public CANDELS epoch mosaics
checked. The three wide mosaics have zero weight at this position.
We projected the observed pixels onto a common local sky grid using
the drizzled-image TAN coordinates and calibrated each mosaic using
its own FITS reference keywords. We measured a 0.24-arcsec aperture
relative to the median of the other covering epochs. The uncertainty
is the scaled median absolute deviation from 60 local difference
apertures per epoch. We also repeated the target measurement at
one-pixel offsets to gauge its dependence on the aperture center.

The largest positive difference is +20.9 ± 14.3 nJy in the February
2012 mosaic. All ten centered differences fall within 1.5 times their
local control scatter. That scatter ranges from 12.6 to 23.9 nJy,
so five times the scatter is 63 to 119 nJy. The October 2026 JWST
F150W aperture excess was +30.3 ± 5.3 nJy. Its scale is below this
historical F160W benchmark, and the filters and point-spread functions
differ. The HST data do not establish whether a similarly faint
episode recurred. The HST epochs share reference images, and their
PSF differences were left unmodelled.
[MAST CANDELS epoch mosaics](https://archive.stsci.edu/hlsp/candels/goods-s-images) ·
[HST measurements and FITS range receipts](../results/jwst_cross_detector/module_b_001_hst_f160w_history.json).

![Hubble F160W epoch photometry with empirical error bars and three observed CANDELS cutouts](../figures/jwst_cross_detector/module_b_001_hst_f160w_history.png)

**HST F125W and the paired-epoch check.** Ten CANDELS F125W
epochs cover the position, the same nominal epochs measured in
F160W. We measure each band against its own median reference,
excluding the tested epoch. The largest F125W positive residual
is +18.5 ± 16.5 nJy in January 2011. The February 2012 F160W
residual of +20.9 ± 14.3 nJy has an F125W measurement of
−2.8 ± 16.8 nJy.

For each paired epoch we take the smaller of the two signed
residuals in units of its band's scatter. The target's highest
paired score is 0.88 in January 2011. Across the same ten
epochs, 28 of 58 spatial controls reach or exceed that score.
This rank describes the observed neighbourhood with the same
shared references. The paired record supplies no convincing
earlier brightening in both bands.
[Observed F125W photometry and archive receipts](../results/jwst_cross_detector/module_b_001_hst_f125w_history.json).

![Observed Hubble F125W images and signed epoch photometry with local error bars](../figures/jwst_cross_detector/module_b_001_hst_f125w_history.png)

**Recovery at the scale of the JWST signal.** We use nine
archived WFC3 empirical PSFs per band and vary their orientation
and subpixel position. Each trial adds one artificial point
source to a single drizzled epoch difference. The observing
data, local background and leave-one-out reference come from
the public CANDELS images. A recovery must clear five times the
local scatter using the same fixed aperture measurement as the
observed search.

A 30 nJy model source clears the threshold in 0.59% of nearby
control trials in F125W and 0.32% in F160W. No 30 nJy placement
at the actual target reaches it. On the flux grid tested,
pooled recovery first exceeds 90% at 125 nJy in F125W and
200 nJy in F160W. These fluxes describe the injected models in
the HST bands. The tests omit source shot noise, injection
into native detector exposures and colour conversion to JWST.
Shared images and multiple placements limit the independence
of the fractions. The analysis leaves a repeat flare near
30 nJy largely unconstrained in these Hubble data.
[STScI WFC3 empirical PSFs](https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/psf) ·
[Artificial-source trials and paired-epoch scores](../results/jwst_cross_detector/module_b_001_hst_injection_recovery.json).

![Recovery of artificial sources in observed HST F125W and F160W differences](../figures/jwst_cross_detector/module_b_001_hst_injection_recovery.png)

**Spitzer IRAC, August 2004.** The GOODS-S epoch-2 exposure maps
place the target on both 3.6 and 4.5 micron images, with about 57.7
and 91.0 ks of coverage. In the 1.8-arcsec aperture, five times
the local spatial scatter is 694 nJy at 3.6 microns and 637 nJy
at 4.5 microns. These are blended-aperture benchmarks, with no
aperture correction or model for the nearby resolved emission.
The 3.6 micron benchmark is far above the +24.4 ± 3.5 nJy JWST
F356W excess. The checked Spitzer epoch cannot resolve comparable
variability at this position.
[IRSA GOODS-S epoch-2 documentation](https://irsa.ipac.caltech.edu/data/SPITZER/GOODS/docs/goods_dr2.html).

**Same-band Spitzer comparisons, 2004 to 2012.** The SIMPLE
exposure maps cover the position at 3.6 microns in August 2005
and at 4.5 microns in February 2006. Positive weights in the
S-CANDELS archive give 4.5-micron coverage on 25 September 2011
and 3.6-micron coverage from 30 March to 1 April 2012. Each
S-CANDELS mosaic here combines three independently dated
observation requests ordered by start time and selected for
usable target coverage. We compared each observed epoch with the
August 2004 GOODS image in the same IRAC channel. The differential
measurements use a 1.8-arcsec radius and 75–78 adjacent control
apertures.

| IRAC channel | Later epoch | Signed difference from 2004 (nJy) |
| --- | --- | ---: |
| 3.6 microns | August 2005 | +50 ± 152 |
| 3.6 microns | March–April 2012 | +5 ± 194 |
| 4.5 microns | February 2006 | +516 ± 241 |
| 4.5 microns | September 2011 | −156 ± 165 |

The February 2006 residual is about 2.1 times its control scatter.
It overlaps structured difference light from a brighter neighbour
in the observed cutout, so it remains an ambiguous fluctuation.
The other differences are within the local scatter. The
comparisons share a 2004 reference within each channel. They
include the effects of crowding and use the released astrometry
and calibration without matching PSFs. The noise levels leave
repeat episodes comparable to the JWST excess unresolved.
[SIMPLE observing dates and calibration](https://arxiv.org/abs/1011.2764) ·
[S-CANDELS release](https://irsa.ipac.caltech.edu/data/SPITZER/S-CANDELS/overview.html) ·
[Archive query, coverage and forced photometry](../results/jwst_cross_detector/module_b_001_spitzer_epochs.json).

![Observed Spitzer images and same-band differences at the target from 2004 through 2012](../figures/jwst_cross_detector/module_b_001_spitzer_epochs.png)

**February 2006 Spitzer neighbour test.** We matched the 2004 and
2011 reference images separately to the February 2006 image in
the 4.5-micron channel, allowing small shifts and differences in
image width and background. With a 1.93-arcsec point-spread template
and a 7.2-arcsec region masked around the target during matching, the
residual amplitudes are +247 ± 163 nJy against 2004 and +391 ± 212 nJy
against 2011. Across all 12 settings the residual reaches at most
2.15 times the local scatter. It extends towards the brighter
neighbour, and both comparisons share the 2006 observations. The
residual remains ambiguous.

As a sensitivity check, we injected a 25 nJy Gaussian point source
into the resampled 2006 image and reran the measurement. Adding the
recovered increment to the observed local control measurements would
put fewer than 2% above a three-scatter threshold at the 1.93-arcsec
width. A 1,000 nJy injection would put 93–99% above that threshold.
These fractions use a fixed source shape and a spatial sample from
the same images. They estimate sensitivity in the Spitzer band.
[IRAC point-spread reference](https://irsa.ipac.caltech.edu/data/SPITZER/docs/irac/calibrationfiles/psfprf/) ·
[Image matching, controls and simulated injections](../results/jwst_cross_detector/module_b_001_spitzer_neighbor.json).

![Observed Spitzer 4.5-micron matched differences show residual light near the target and its neighbour](../figures/jwst_cross_detector/module_b_001_spitzer_neighbor.png)

**Individual Spitzer visits around the 2006 and 2011 residuals.**
An IRSA Spitzer Heritage Archive search paired the pipeline science
mosaics with their coverage maps for each observation request and
channel. We required positive coverage throughout the 1.8″ aperture
and its 2.4–4.2″ sky annulus. We matched the corresponding August 2004
GOODS image to each usable visit with a local linear model and fit a
1.93″ FWHM Gaussian at the JWST position. We estimated uncertainty
from the scaled median absolute deviation of nearby point-source fits.
Comparisons within each channel share the GOODS reference.
[IRSA image query specification](https://irsa.ipac.caltech.edu/ibe/sia.html) ·
[Spitzer Heritage Archive products](https://irsa.ipac.caltech.edu/onlinehelp/heritage/heritage/results.html).

Three of the 12 candidate visit-channel pairs had usable coverage in
February 2006. All three were at 4.5 microns.

| AOR | UTC date and start time | Difference from August 2004 (µJy) | Local controls |
| --- | --- | ---: | ---: |
| `15561728` | 10 February, 04:25 | +1.51 ± 1.44 | 73 |
| `15562752` | 10 February, 17:58 | +0.10 ± 0.24 | 108 |
| `15564032` | 11 February, 17:11 | +0.11 ± 0.28 | 108 |

The shallow first visit has the largest fitted difference, at 1.05
times its local scatter. The two deeper visits show differences below
half their respective scatter. In artificial-source tests, a 1 µJy
point source would put 87% and 69% of the control measurements above
the three-scatter threshold in those deeper visits. A 25 nJy injection
would put about 1% of their controls above that threshold. These visits
leave the earlier combined-image residual unconfirmed, and the
sensitivity leaves variability of the scale seen by JWST unresolved.
[Visit measurements, archive receipts and recovery tests](../results/jwst_cross_detector/module_b_001_spitzer_aors_2006.json).

![Observed 2006 Spitzer cutouts and individual 4.5-micron visit differences with uncertainties](../figures/jwst_cross_detector/module_b_001_spitzer_aors_2006.png)

**Separate positions in the February 2006 Spitzer differences.** We
fit separate signed point-source amplitudes at the JWST position
and JADES 103483, 1.56″ away, after aligning and matching the infrared
images. The fits use Gaussian and Moffat profiles and nearby paired
control positions. The two fitted fluxes in the combined-image
comparisons have modest negative correlations across the controls.

| 4.5-micron comparison | JWST position (nJy) | JADES 103483 (nJy) |
| --- | ---: | ---: |
| SIMPLE 2006 minus GOODS 2004 | +282 ± 165 | +143 ± 161 |
| SIMPLE 2006 minus S-CANDELS 2011 | +325 ± 195 | +24 ± 208 |
| Deeper individual visit on 11 February minus that on 10 February 2006 | +28 ± 279 | +350 ± 378 |

The first two rows share the 2006 mosaic. The last compares two
visits directly, with neither historical reference in the
difference. Across the tested two-source settings the JWST position
stays within 1.93 times the local scatter. We also fitted a third,
brighter IRAC peak located 4.40″ away in the August 2004 reference
image. In the direct visit difference that position has +1.05 ±
0.36 µJy in the Gaussian fit and +1.60 ± 0.53 µJy in the Moffat fit.
The corresponding JWST-position changes remain within their local
scatter. This spatial difference identifies a separate place where
the images disagree. It remains sensitive to matching and point
response in this crowded scene.

We reran image matching with artificial sources at each nominated
position and used the measured response to test assignment in 132
nearby control pairs. For an injected width of 1.93″, only 1–3
controls per source and reference correctly recovered 25 nJy.
At the JWST position, 1.0 µJy was the first tested input reaching
90% correct recovery against either reference. These are same-band
Spitzer sensitivity tests. The data leave the cause of the 2006
residual and recurrence at the JWST flux scale unresolved.
[SIMPLE survey](https://arxiv.org/abs/1011.2764) ·
[S-CANDELS data release](https://irsa.ipac.caltech.edu/data/SPITZER/S-CANDELS/overview.html) ·
[Signed fits, alignment variants and recovery records](../results/jwst_cross_detector/module_b_001_spitzer_two_positions.json).

![Observed February 2006 Spitzer image, matched differences, and separate flux uncertainties at the JWST position and JADES 103483.](../figures/jwst_cross_detector/module_b_001_spitzer_two_positions.png)

**Detector check at the brighter Spitzer peak.** We reconstructed
the 10 and 11 February 2006 visits from 18 and 12 individual
artifact-corrected IRAC exposures with matching masks. We kept
frames with at least 11″ of footprint margin at the brighter peak
and required at least three contributing exposures per stacked pixel.
The colour-coded markers distinguish the JWST transient position,
the Spitzer peak 4.40″ away and the nearby optical galaxy HLF 90135.
The galaxy's Gaia-aligned position lies 0.50″ from the Spitzer peak.
Hubble and JWST resolve extended light in this region.
[Spitzer Heritage Archive](https://irsa.ipac.caltech.edu/onlinehelp/heritage/heritage/results.html) ·
[Hubble Legacy Field catalogue](https://doi.org/10.3847/1538-4365/ab3853).

| Detector reconstruction, 11 February minus 10 February | Spitzer peak (µJy) | JWST transient position (µJy) |
| --- | ---: | ---: |
| All usable frames | +0.51 ± 0.37 | −0.06 ± 0.33 |
| Odd frames | +0.66 ± 0.52 | +0.16 ± 0.60 |
| Even frames | +1.40 ± 0.44 | −0.16 ± 0.44 |

The stronger difference is concentrated in the even-frame stack.
Leaving out any one detector frame from the full stack gives
Spitzer-peak fits between +0.35 and +0.75 µJy. Centering the fit on
HLF 90135 gives +0.56 ± 0.36 µJy using all frames. The exposures are
the inputs to the same two visits, so this tests whether the
published mosaic difference survives a separate reduction. The
result leaves variability of the off-target peak unresolved and
shows no corresponding historical change at the JWST position.
[Detector-frame checksums, disjoint subsets and omission tests](../results/jwst_cross_detector/module_b_001_spitzer_native_peak_2006.json).

![Observed Spitzer detector stacks and signed differences split by exposure. Teal marks the JWST transient, purple marks the Spitzer peak, and yellow marks HLF 90135.](../figures/jwst_cross_detector/module_b_001_spitzer_native_peak_2006.png)

In the 2025 and 2026 JWST mosaics, the 0.44″ F356W aperture on
HLF 90135 contains about 3.22 µJy. Its October-to-November 2026
change is −0.1 nJy, with 35 nJy scatter estimated from five
nearby galaxy controls after scaling the fractional scatter to
the target's flux. The F356W differences from separate image
registrations miss closure across the three epochs by 42 nJy at
HLF 90135. This measures the scale of reduction differences in
the bright, extended image. These modern observations contextualize
the neighbouring light, while the February 2006 variability test
comes from the Spitzer frames.
[Resolved images, aperture comparisons and closure checks](../results/jwst_cross_detector/module_b_001_spitzer_peak_jwst.json).

![Hubble and JWST views of the resolved galaxy beside the off-target Spitzer peak, with matched JWST differences.](../figures/jwst_cross_detector/module_b_001_spitzer_peak_jwst.png)

The 2011 IRAC queries returned zero products from 13 through
30 January. The earliest observation-request mosaics returned after
that interval start on 11 February. This leaves both the
27 January VISTA excess and the 6 February Hubble residual without
a contemporaneous 3.6- or 4.5-micron test in this archive search.

**VISTA and Spitzer on 11 February 2011.** Three VISTA H-band
pawprints began between 02:01 and 02:20 UTC. Their combined
difference from other nights is **+0.14 ± 1.40 µJy**.
Four Spitzer visits with valid 4.5-micron apertures began later
the same UTC date. The 3.6-micron coverage maps for those visits
gave incomplete coverage at the position.

| Spitzer AOR | Request start and end (UTC) | Difference from August 2004 (µJy) |
| --- | --- | ---: |
| `40859136` | 10:35–13:21 | +0.068 ± 0.135 |
| `40861440` | 13:22–16:07 | −0.033 ± 0.148 |
| `40862720` | 16:08–18:54 | −0.064 ± 0.138 |
| `40850944` | 18:55–21:41 | +0.028 ± 0.110 |

All four differences are within about half their local scatter.
The measurements use distinct passbands and observation times. They
constrain later activity roughly fifteen days after the VISTA excess
and five days after the Hubble residual. Nearby emission is blended
at Spitzer resolution. The deepest visit had a local scatter of
110 nJy and leaves variability at the scale of the October 2026
JWST excess unresolved.
[Visit timing, fluxes and archive receipts](../results/jwst_cross_detector/module_b_001_vista_spitzer_20110211.json) ·
[IRAC Ultradeep Field programme](https://irsa.ipac.caltech.edu/data/SPITZER/IUDF/overview.html).

![VISTA H-band and Spitzer 4.5-micron differences on 11 February 2011 and observed cutouts from the deepest Spitzer visit](../figures/jwst_cross_detector/module_b_001_vista_spitzer_20110211.png)

**Spitzer detector frames on 13 and 20 February 2011.** We reconstructed
the 4.5-micron images from individual artifact-corrected IRAC frames
after the pipeline mosaic downloads stalled. For 13 February
(AOR `40861696`), 42 of 73 archive frames qualified for download.
Twenty-two pairs failed to transfer and five had insufficient usable
pixels. Fifteen frames began between 12:31 and 14:56 UTC and passed
the pixel checks. The full stack gave **+0.24 ± 0.22 µJy** relative
to the August 2004 reference. The disjoint frame groups gave
**−0.20 ± 0.43 µJy** and **+0.22 ± 0.38 µJy**. An artificial
1 µJy source in the full stack moved 87% of local control measurements
above three times their local scatter. For a 25 nJy source the
fraction was 5%. [13 February signed measurements and image receipts](../results/jwst_cross_detector/module_b_001_spitzer_cbcd_40861696_ch2.json).

![Observed Spitzer detector-frame stacks and 4.5-micron differences for 13 February 2011](../figures/jwst_cross_detector/module_b_001_spitzer_cbcd_40861696_ch2.png)

For 20 February (AOR `40855552`), the metadata returned 75 detector frames.
Thirty-one had a matching mask and placed the target at least 45″
from a footprint edge. Ten pairs failed to transfer and five had
less than half the target neighbourhood usable after masking.
The 16 frames in the stack began between 05:47 and 08:12 UTC.
Thirteen contributed at the target pixel.

The fitted difference from the 2004 GOODS reference is
**−0.22 ± 0.27 µJy**. The two disjoint frame groups give
**−0.13 ± 0.42 µJy** and **−0.28 ± 0.42 µJy**, with
uncertainties from local point-source fits. All three differences
are within their local scatter. The tests used an unweighted
median stack with a minimum of five valid samples per pixel.
Artificial 25 nJy and 1 µJy sources in the full stack put
0% and 73% of local controls above the three-scatter threshold.
The two dates sample variability in the weeks after the VISTA excess.
Their reconstructions constrain brighter changes and leave JWST-scale
variability unresolved.
[IRAC manual on artifact-corrected frames and masks](https://irsa.ipac.caltech.edu/data/SPITZER/docs/irac/iracinstrumenthandbook/29/) ·
[Frame selection, signed measurements and recovery tests](../results/jwst_cross_detector/module_b_001_spitzer_cbcd_40855552_ch2.json).

![Observed Spitzer detector-frame stacks and 4.5-micron differences for 20 February 2011](../figures/jwst_cross_detector/module_b_001_spitzer_cbcd_40855552_ch2.png)

**Late-mission Spitzer coverage and the March 2016 campaign.** The
IRSA query from 1 January 2016 to 1 February 2020 returned 56
candidate 3.6- and 4.5-micron science mosaics with fields of view of
at least 0.09°. All are from GREATS, programme 11134. The last candidate
mosaic begins at 06:56:58 UTC on 31 March 2016. The mosaic search is
limited to the specified field sizes and geometric footprints.
[GREATS programme and release](https://doi.org/10.3847/1538-4365/ac2498).

The detector-level search from 20 March to 1 April lists 30 corrected
3.6-micron frames and 11 corrected 4.5-micron frames. We require a
matched image mask and a footprint margin of at least 5″ to screen for
coverage of the 4.2″ sky annulus. This retains 20 and 4 frames,
respectively. The 4.5-micron band falls short of the ten frames needed
for the split-stack test. For each usable exposure we require at least
75% unmasked interpolation weight per resampled pixel. Each median
stack pixel requires five valid samples. The point-source fit uses a
1.93″ FWHM template and empirical uncertainty from nearby apertures
after matching to the August 2004 Spitzer image.

The 3.6-micron stack uses 15 exposures from 13 observing requests
between 24 and 31 March. Four transfers failed and one frame had
insufficient unmasked pixels near the target.

| Stack | Usable frames | Local control positions | Difference from August 2004 (µJy) |
| --- | ---: | ---: | ---: |
| All frames | 15 | 100 | +0.160 ± 0.278 |
| Odd frames | 8 | 69 | +0.072 ± 0.284 |
| Even frames | 7 | 52 | +0.233 ± 0.403 |

All three measurements are consistent with the 2004 baseline within
the local scatter. The odd and even subsets use disjoint March frames
and share the 2004 reference. In the full stack, an injected 1 µJy
point source exceeded three times the control scatter at 73 of 100
control positions. An injected 25 nJy source exceeded that threshold
at none. The test measures sensitivity to added 3.6-micron light in
the campaign stack. Brief changes confined to individual visits and
changes on the scale of the JWST event remain unresolved.
[Archive receipts, signed fits and recovery tests](../results/jwst_cross_detector/module_b_001_spitzer_2016.json).

![Observed March 2016 Spitzer 3.6-micron stacks and signed differences from August 2004](../figures/jwst_cross_detector/module_b_001_spitzer_2016_ch1.png)

**CFHT WIRCam, 2007 to 2013.** The CADC footprint query returned
9,671 calibrated products for 4,844 distinct exposures. The detrended
and sky-subtracted versions of an exposure share the same observation
ID. The inventory includes 4,825 sky-subtracted observations in J, H,
Ks and the narrow H₂ band. The nearest Ks nights on either side of
the February 2011 Hubble residual were 28 September 2010 and
4 October 2012. The public footprint query returned zero WIRCam
products for October–November 2026. The all-sky archive control
also returned zero time-tagged WIRCam rows in that window, so
completeness for the 2026 visits remains unknown.
[CADC Table Access Protocol](https://www.cadc.hia.nrc-cnrc.gc.ca/en/doc/tap/) ·
[WIRCam survey context](https://doi.org/10.1088/0067-0049/203/2/23) ·
[Archive queries, nights and download receipts](../results/jwst_cross_detector/module_b_001_wircam_products.json).

We attempted 12 time-spaced observations on each of six selected
nights and retrieved 35 of the 72 individual cutouts. The cutouts
from both selected Ks nights and the second individual H night
timed out or lost their connection. We also measured the publicly
released WIRWolf H stack from 30 November to 2 December 2007.
Photometry used one-arcsecond apertures and nearby apertures for
empirical scatter. Individual WIRCam slices use the Iiwi zeropoints.
The WIRWolf stack uses its released AB zeropoint.
[CFHT Iiwi calibration](https://www.cfht.hawaii.edu/Instruments/Imaging/WIRCam/IiwiVersion2Doc.html) ·
[CADC WIRWolf calibration](https://www1.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/wirwolf/docs/desc.html) ·
[WIRCam Vega-to-AB offsets](https://www1.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/wirwolf/docs/filt.html).

| Image | Usable individual slices | Signed aperture flux (µJy) | 90% recovery for Gaussian / Moffat (µJy) |
| --- | ---: | ---: | ---: |
| WIRWolf H, 30 November–2 December 2007 | Released stack | +1.39 ± 1.48 | 12 / 18 |
| WIRCam H, 30 November 2007 | 36 | +3.08 ± 2.51 | Above 18 / above 18 |
| WIRCam J, 18 September 2008 | 24 | +0.62 ± 0.55 | 4.5 / 6.0 |
| WIRCam J, 15 December 2013 | 13 | +0.27 ± 1.07 | 12 / 18 |

The 2008 J stack passed local astrometric registration using five
nearby sources. The individual 2007 H and 2013 J stacks kept their
header astrometry after the local registration check, which prevented
a qualified same-band difference. Recovery tests add point sources to
the final images and require a five-scatter signal. The quoted flux
errors describe local background scatter. These results constrain
bright near-infrared activity on the sampled dates. The measured
recovery thresholds are above the tens-of-nJy October 2026 excess.
[Photometry, per-slice calibration and recovery trials](../results/jwst_cross_detector/module_b_001_wircam_history.json).

![Observed CFHT WIRCam and WIRWolf cutouts with a one-arcsecond aperture centered on the JWST position, and signed nightly photometry with error bars.](../figures/jwst_cross_detector/module_b_001_wircam_history.png)

**Magellan/FourStar ZFOURGE historical near-infrared mosaics.** We
measured the original v0.9.4 CDFS Hs and Ks mosaics and verified that
their paired weight maps share the same sky grids. The FITS reference
epochs are 2011.87494 and 2011.92396. The headers list 623 and 263
combined inputs and a March 2012 processing date. These coadds average
multiple observations. The start and end times of the exposures
contributing at this position remain undetermined.
[ZFOURGE data release](https://feniks.tamu.edu/data/) ·
[Straatman et al. 2016](https://doi.org/10.3847/0004-637X/830/1/51).

We used 10 Hs and 9 Ks isolated catalogue stars to place the original
mosaic pixels on the published flux scale. The robust scatter among
stellar scale estimates is 2.0% and 4.8%, respectively. Flux errors
below are the robust scatter of 554 local apertures at similar weight.
At the fixed JWST position, the Hs signal is 3.4 times that scatter.
Enlarging the aperture to 0.60″ gives +226 ± 84 nJy in Hs and
+198 ± 122 nJy in Ks.

| FourStar band | JWST-position flux within 0.45″ (nJy) | First tested flux reaching 90% recovery, Gaussian / Moffat (nJy) |
| --- | ---: | ---: |
| Hs | +193 ± 57 | 500 / 700 |
| Ks | +132 ± 83 | 700 / 900 |

ZFOURGE CDFS 14409 lies 0.384″ from the JWST excess after converting
its catalogue coordinates from FK5 J2000 to ICRS. That separation is
smaller than either mosaic's seeing FWHM. A fit with two fixed
point-spread functions gives +217 ± 71 nJy (Gaussian) or
+335 ± 108 nJy (Moffat) at the JWST position in Hs and amplitudes
consistent with zero at the catalogue position. In Ks the same fit gives
+27 ± 64 nJy (Gaussian) or +21 ± 97 nJy (Moffat) at the JWST position.
These fits reuse the mosaic pixels. They leave the source association
open because the fit assumes point-like light profiles at positions on
the released FITS astrometric grid.

This is evidence for faint historical Hs light near the candidate.
The coadds alone leave steady host light, blending and variability
unresolved. For both bands and both profile shapes, the archive
recovered zero of 48 control injections at 35.9 nJy, the measured JWST
F200W excess used here as a sensitivity benchmark. The passbands and
epochs differ. The FourStar coadds supply a historical baseline, with
sensitivity to substantially brighter emission than the October 2026
excess. The individual CFHT nights around the February 2011 optical
residual still lack usable cutouts.
[Signed measurements, source fits, injection results and archive receipts](../results/jwst_cross_detector/module_b_001_zfourge_history.json).

![Observed FourStar Hs and Ks mosaics at JADES 103607, signed fluxes with uncertainties and point-source recovery curves.](../figures/jwst_cross_detector/module_b_001_zfourge_history.png)

**Hubble morphology test on the FourStar Hs signal.** We reconstructed
the F160W scene from the ten public CANDELS epoch mosaics that cover
the position. A local translation of 0.05″ east and 0.05″ north, fit
using pixels outside the target region, aligns the smoothed Hubble
scene to the FourStar Hs image. We broadened the Hubble template to
the FourStar header seeing of 0.53″ and fitted its amplitude and a
local sky plane. With an additional point source allowed at the JWST
position, its fitted flux was **+134 ± 91 nJy**. The residual pixel
RMS changed from 7.32 to 7.24 nJy per pixel after adding that source.
The error comes from fitting the same model at 554 nearby control
positions.
[MAST CANDELS GOODS-S images](https://archive.stsci.edu/hlsp/candels/goods-s-images) ·
[ZFOURGE FourStar images](https://feniks.tamu.edu/data/).

Changing the alignment, smoothing width or fit radius, and repeating
the fit with separate five-epoch Hubble stacks, gave point-source
fluxes between +116 and +196 nJy. Each was within 2.1 times its
local scatter. These fits reuse the same FourStar pixels. The Hubble
galaxy morphology can account for part of the FourStar aperture signal.
An extra compact component remains unresolved, and wavelength-dependent
galaxy structure adds uncertainty to the comparison. The analysis
places no date on an earlier brightening.
[Reconstructed epochs, fit variants and uncertainties](../results/jwst_cross_detector/module_b_001_fourstar_hst_scene.json).

![Ten observed Hubble epochs combined for morphology, the observed FourStar Hs mosaic, and the residual with fixed-position point-source flux uncertainties.](../figures/jwst_cross_detector/module_b_001_fourstar_hst_scene.png)

**VISTA VIDEO, November 2010 to August 2018.** ESO publishes
568 individual pawprint images from 227 observing blocks with
footprints covering the position in Z, Y, J, H and Ks. In H alone,
103 pawprints come from 39 blocks. We measured three released
H-band cutouts from the first, middle and last blocks, using a
1.0-arcsec radius aperture and 80 local controls in each image.
The signed aperture fluxes are −0.77 ± 1.65 µJy on 18 December
2010, +1.55 ± 2.39 µJy on 14 January 2014 and −0.22 ± 1.23 µJy
on 10 September 2014. These errors describe local spatial scatter.
Five times that scatter ranges from 6.13 to 11.93 µJy, far above
the scale of the JWST near-infrared excess. The pilot uses finite
apertures without PSF matching or confidence-map weighting.
[ESO VIDEO DR5 calibration and reduction](https://www.eso.org/rm/api/v1/public/releaseDescriptions/189) ·
[Footprint inventory and H-band pilot](../results/jwst_cross_detector/module_b_001_vista_video_coverage.json).

![Three observed VISTA H-band cutouts centered on the transient position](../figures/jwst_cross_detector/module_b_001_vista_video_coverage.png)

The full H-band comparison uses the released science and confidence
cutouts. We require positive confidence on both native and
WCS-matched pixels, then use the header Vega zeropoints and the VIDEO
H-band conversion to AB. We reject overlapping raw progenitors and
match to an approximate 1.35″ Gaussian PSF, with a second reduction
at 1.60″. Each night is compared with a reference built from all other
measured nights. Uncertainties come from fixed local control apertures.
We use a 1″ radius and retain signed differences.

Of 103 pawprints with public science and confidence pixels, 97 pass
the target aperture and local control checks. All 43 nights between
December 2010 and September 2014 yield a measurement. The largest
absolute nightly residual is **+3.41 ± 1.39 µJy** on 27 January
2011 at 1.35″ and **+2.62 ± 1.07 µJy** at 1.60″. The two pawprints
give individual residuals of +3.63 ± 1.59 and +3.16 ± 2.09 µJy
against the same reference. Across the 43-night search, 35 of 68
complete control positions reach a residual at least as large in
units of local scatter. This gives no significant evidence of an
earlier flare. The four observing-season differences stay within
1.7 times the local scatter at 1.35″ and 2.1 times at 1.60″.

In the deepest nightly difference, the first tested fluxes with
at least 90% recovery are 3.0 µJy for Gaussian and 4.5 µJy for
Moffat point sources. They are far above the tens-of-nJy JWST
excess in the nearby F150W and F200W bands. The trials inject
sources into final images without additional shot noise. The
photometry uses header astrometry and the local scatter, with
no extra term for the absolute calibration uncertainty.
[Source and confidence image receipts](../results/jwst_cross_detector/module_b_001_video_h_products.json) ·
[Nightly and seasonal measurements and point-source recovery](../results/jwst_cross_detector/module_b_001_video_h_history.json).

![Observed VISTA H-band cutouts and nightly aperture differences with empirical uncertainties](../figures/jwst_cross_detector/module_b_001_video_h_history.png)

**Check using the published VIDEO H-band tiles.** The ESO tile for
27 January combines six pawprints, including both with direct coverage
of the target. We measured 44 such observing-block tiles grouped into
41 UTC nights. Each night was compared with a reference made from the
other 40 nights. The 27 January excess is **+3.54 ± 1.39 µJy** at
1.35″ matched FWHM and **+2.84 ± 1.24 µJy** at 1.60″. These
agree with the pawprint measurements and share their input exposures.
Across the tile series, 26 of 72 complete control positions produce
a residual at least as large in units of local scatter at 1.35″.
At 1.60″, 51 of 68 controls reach the target's peak score.
The excess survives the mosaicking, with little evidence against
chance fluctuations over the sampled nights.

An exact-position CADC ObsCore search returned no products for
27 January. The 20 January–3 February comparison interval returned
24 HST or Hubble Legacy Archive records, including alternate products
from the same observations. Archive footprint results depend on which
programmes and products have been ingested.
[ESO reduced images](https://support.eso.org/en-US/kb/articles/description-of-reduced-data-products-in-the-eso-science-archive) ·
[CADC TAP](https://www1.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/doc/tap/) ·
[Tile products and CADC query receipts](../results/jwst_cross_detector/module_b_001_video_h_tiles_products.json) ·
[Tile photometry and temporal controls](../results/jwst_cross_detector/module_b_001_video_h_tiles.json).

![Observed 27 January 2011 VISTA VIDEO H-band tile, other-night reference made from observed tiles, and signed pixel differences in the JWST aperture.](../figures/jwst_cross_detector/module_b_001_video_h_tiles.png)

**WISE coverage during the VISTA sequence.** A WISE Post-Cryo
frameset, `12353a054`, contains the target in both W1 (3.4 µm)
and W2 (4.6 µm). Its mid-exposure time is 02:07:19.702 UTC on
27 January, within the 02:01:42–02:11:09 UTC span of the first
VISTA pawprint. The next recorded VISTA dither starts at
02:07:22.623 UTC. The WISE timestamp refers to the frameset
boresight and the VISTA span includes gaps between dithers.
[WISE frame metadata and products](https://irsa.ipac.caltech.edu/ibe/docs/wise/merge/merge_p1bm_frm/) ·
[Post-Cryo time definitions](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec8_2d.html).

We retrieved 17 intensity and bitmask pairs in each band. After applying
the detector masks, 13 W1 and 14 W2 frames from 26 January contribute
to the references. Three frames in each band were usable on 27 January.
The masked pixels remain excluded. We fit fixed-centre Gaussian and
Moffat profiles with a local constant background and estimate errors
from identical fits at neighbouring positions.

| WISE band | 02:07 frame minus mean reference (µJy) | 02:07 frame minus median reference (µJy) | Three 27 January frames minus median reference (µJy) |
| --- | ---: | ---: | ---: |
| W1 · 3.4 µm | +256 ± 84 | −12 ± 29 | −6 ± 15 |
| W2 · 4.6 µm | +137 ± 101 | +0.4 ± 39 | +1 ± 30 |

The table uses the Gaussian fits. The apparent excess from the mean
reference disappears with the median reference. At the most discrepant
pixels within 25″ of the target and outside the 8.25″ aperture,
the same 26 January frameset, `12346a078`, contributes **8.09 and
11.79 mJy per reprojected pixel** in W1 and W2, respectively. Those
pixels are 12.3″ and 19.8″ from the JWST position. The corresponding
median-reference pixels are near zero. This establishes the sensitivity
of the initial positive fit to outliers in the reference.

The closest-frame median-reference tests first recover at least 90% of
matching simulated point sources at 250–400 µJy in W1 and 400–650 µJy
in W2 across the two profiles. They use a threshold of five times local
scatter. A 3 µJy trial was recovered at zero control positions in
either band on that frame. WISE blends nearby galaxies at this
resolution. Its same-morning observations give no clear counterpart
and leave an event of a few µJy at these wavelengths unconstrained.
The image panels use individual display scales.
[WISE bitmask guidance](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec3_3.html) ·
[Frame receipts, reference diagnostics and recovery tests](../results/jwst_cross_detector/module_b_001_wise_vista_2011.json).

![Observed WISE W1 and W2 frames during the first VISTA observing sequence, the observed median reference, and the differences from both mean and median references. The circles show the target aperture and the difference annotations give Gaussian fits.](../figures/jwst_cross_detector/module_b_001_wise_vista_2011.png)

**MAXI X-ray event timing on 27 January 2011.** The HEASARC MAXI/GSC
archive supplies both telemetry streams for the two sky tiles covering
the 3° region around the JWST position. We converted the detector
timestamps from TT to UTC and selected pulse-invariant channels
40–399, nominally 2–20 keV, with the documented camera exclusions.
The low-rate stream contains 2,704 nearby
events in 16 groups that day. The two telemetry streams share 2,702
event keys, so they provide largely the same timing evidence.

The closest recorded group spans **02:18:02.743–02:19:34.870 UTC**.
It starts 6 min 54 s after the first VISTA pawprint ends and finishes
1 min 58 s before the second starts. Neither stream has selected
events within 3° during either VISTA pawprint or during the nominal
WISE frameset exposure. For the intervening group, the low-rate stream
records 57 events within 1.5° and 114 in the 1.6°–3° annulus.
These are recorded counts. Source-specific live exposure, background
and response are unverified for these windows, so the audit provides
no contemporaneous X-ray flux limit.
[HEASARC MAXI archive](https://heasarc.gsfc.nasa.gov/docs/maxi/archive/) ·
[MAXI energy-channel and scan-processing guide](https://darts.isas.jaxa.jp/en/analysis-playbooks/maxi-stddata-quickguide) ·
[Event counts, timestamps and FITS receipts](../results/jwst_cross_detector/module_b_001_maxi_vista_2011.json).

![Observed MAXI/GSC events near JADES 103607 on 27 January 2011. The timing plot marks the VISTA and WISE windows. The sky plot shows observed positions in the intervening group.](../figures/jwst_cross_detector/module_b_001_maxi_vista_2011.png)

**Swift BAT field of view during the January 2011 infrared sequence.**
The HEASARC instrument log returns 47 product rows around the infrared
observations. Three survey records overlap the VISTA or WISE windows.
The one-second spacecraft records put the first VISTA pawprint and
WISE exposure at least **121.2°** off the BAT boresight. During the
second pawprint, the overlapping survey pointings put the position
at least **94.9°** and **71.3°** off-axis, respectively. All sampled
survey times that overlap the infrared observations are outside the
mission's 5% partial-coding contour. The geometry therefore supplies
no useful BAT flux limit for those intervals.
[HEASARC instrument log and Swift attitude receipts](../results/jwst_cross_detector/module_b_001_swift_bat_vista_2011.json).

![Measured Swift BAT pointing offsets during the VISTA and WISE observations near JADES 103607.](../figures/jwst_cross_detector/module_b_001_swift_bat_vista_2011.png)

**Fermi LAT gamma-ray limits during the January 2011 VISTA sequence.**
The Fermi Science Support Center search covers 01:00–04:30 UTC
within 8° of the JWST position. The 79 returned photons have
zenith angles from 110.0° to 118.7° and fall outside the adopted
90° photon cut. One-second spacecraft records and the photon
file's good-time intervals establish nonzero exposure in both
VISTA pawprints. Zero selected photons fall within the 1° aperture.

| UTC window | Qualified LAT livetime (s) | 95% upper limit, 1–100 GeV (photons cm⁻² s⁻¹) |
| --- | ---: | ---: |
| 01:00–04:30 | 3,556.37 | 1.26 × 10⁻⁷ |
| First VISTA pawprint | 70.51 | 8.64 × 10⁻⁶ |
| Second VISTA pawprint | 491.01 | 9.00 × 10⁻⁷ |
| WISE frameset | 0 | Unconstrained |

The table uses a 60° incidence cut and an assumed photon index
of 2.0. The JSON includes the 78° incidence check and a second
spectrum with index 2.5. Each bound uses the aperture-corrected
response and assumes constant emission over the sampled window.
The bounds apply to gamma rays. Emission between the LAT visits
and a brief counterpart at the WISE time remain unconstrained.
[Fermi public data documentation](https://fermi.gsfc.nasa.gov/ssc/data/) ·
[FSSC query and spacecraft receipts, exposures and flux limits](../results/jwst_cross_detector/module_b_001_fermi_vista_2011.json).

![Fermi LAT aperture and measured spacecraft livetime around the January 2011 VISTA and WISE observations.](../figures/jwst_cross_detector/module_b_001_fermi_vista_2011.png)

**VLT/HAWK-I Ks visits around 27 January 2011.** The ESO Phase 3
footprint query for that UTC date returns two VISTA VIDEO H-band
pawprints at the target and one VIDEO H-band tile derived by mosaicking
six pawprints, including the two at the target. The other overlapping image
records are coadds with multi-year date ranges. Those ranges cannot
establish individual exposure times.
The nearest covering HAWK-I Ks blocks are from 21 and 22 January and
22 February. They sample six and five days before and 26 days after the
VISTA observation by UTC date. The 27 January colour and the duration
of any short-lived activity remain unconstrained by these Ks visits.

We measured 28 CASU-calibrated observing blocks on 15 nights from
16 October 2010 to 22 February 2011. We checked the FITS product pairs
and raw progenitors, kept pixels with positive confidence, and matched
all images to a nominal 0.85″ PSF. Nearby sources in the HUGS Ks image anchor
the relative position and photometric scale. The historical reference
for each measurement uses the other HAWK-I nights. We estimate
uncertainties from local aperture scatter and keep JADES 103483
separate from the JWST position. The shared references correlate
the nightly measurements.

| HAWK-I date (UTC) | Observing blocks | JWST position difference (nJy) | JADES 103483 difference (nJy) | First tested ≥90% recovery, Gaussian / Moffat (µJy) |
| --- | ---: | ---: | ---: | ---: |
| 21 January 2011 | 2 | −94 ± 102 | +71 ± 94 | 1.0 / 1.5 |
| 22 January 2011 | 1 | −2 ± 153 | −127 ± 159 | 1.5 / 2.2 |
| 22 February 2011 | 1 | −10 ± 183 | +124 ± 178 | 2.2 / 3.0 |

All three visits are consistent with the historical reference at the
JWST position. Across all 15 nights, the largest absolute deviation
at the target is −194 ± 86 nJy on 27 December 2010. Of 428 control
positions with measurements on every night, 126 reach a deviation at
least as large in units of their nightly local scatter. The recovery
column gives the first simulated total flux
above a five-local-scatter aperture threshold at 90% or more of 64
sampled control positions per night. A simulated 40 nJy Ks source was
recovered at zero control positions on all three visits for both
profiles. The measurements test for brighter Ks activity on the sampled
nights. Each image panel uses its own display scale.
[ESO HAWK-I release](https://www.eso.org/sci/observing/phase3/news.html) ·
[Ks zeropoint](https://svo2.cab.inta-csic.es/theory/fps/index.php?id=Paranal/HAWKI.Ks) ·
[Coverage, observing blocks and confidence receipts](../results/jwst_cross_detector/module_b_001_hawki_2011_products.json) ·
[Signed photometry and point-source recovery](../results/jwst_cross_detector/module_b_001_hawki_2011.json).

![Observed VLT HAWK-I Ks images and nightly differences from October 2010 to February 2011. The dashed line marks the VISTA H-band date. Teal marks the JWST position and amber marks nearby JADES 103483.](../figures/jwst_cross_detector/module_b_001_hawki_2011.png)

**Hubble coverage around the January 2011 VISTA residual.** Five
MAST queries from 13 January through 10 March screen 570 calibrated
product rows near the position, including alternate reductions of
the same exposure. Thirty-six native exposure footprints contain
the target. The week of 24–30 January, including the 27 January
VISTA residual, has zero returned rows in the search box. The nearest
covering Hubble observations are ACS exposures on 23 January and
6 February. The nearest covering WFC3/IR exposures are on 18 January
and 6 March.

The January CANDELS epoch gives F125W and F160W differences of
**+18.5 ± 16.5 nJy** and **+13.5 ± 15.3 nJy** relative to the other Hubble
epochs. The registered VISTA H-band differences on those nearby
Hubble dates are **+0.62 ± 0.60 µJy** on 18 January and
**+0.05 ± 0.41 µJy** on 23 January. These observations constrain
earlier variability on the sampled dates. The Hubble timing leaves
the 27 January excess untested.
[Hubble exposure times and footprints](../results/jwst_cross_detector/module_b_001_jan2011_hst_coverage.json) ·
[CANDELS release](https://archive.stsci.edu/hlsp/candels/goods-s-images).

**Native Hubble infrared comparison, 18 January to 6 March 2011.**
We retrieved all eight covering F125W and F160W WFC3/IR calibrated
exposures from the two visits. They began about 19.4 days before and
27.6 days after the 6 February ACS residual. We excluded nonzero
detector-quality flags, applied the STScI pixel-area map and calculated
relative alignment from pixels outside the target region. Each image
pair was averaged on a common sky grid, with interpolation and mild
smoothing weighted by valid data. The uncertainties are the robust
scatter in 129 local control apertures.
[HST MAST cloud archive](https://registry.opendata.aws/mast-hst/) ·
[STScI WFC3 pixel-area calibration](https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/pixel-area-maps).

| Hubble band | 6 March minus 18 January in a 0.32″ aperture (nJy) | First tested flux reaching 90% recovery for 0.22″ / 0.28″ Gaussian FWHM (nJy) |
| --- | ---: | ---: |
| F125W | −12 ± 26 | 200 / 200 |
| F160W | +12 ± 30 | 200 / 250 |

The comparison supplies a detector-level check on the two dates,
using exposures that can also contribute to the CANDELS mosaics.
One individual F160W dither comparison in March had inadequate valid
aperture coverage. In the stacked differences, zero of 129 control
placements recovered a 30 nJy artificial point source in either band.
The sparse visits and measured depth leave a short-lived or
JWST-amplitude episode in February unresolved.
[FITS checksums, exposure timing, signed differences and recovery trials](../results/jwst_cross_detector/module_b_001_hst_native_ir_2011.json).

![Observed Hubble infrared images bracketing February 2011, their differences, and flux changes with error bars.](../figures/jwst_cross_detector/module_b_001_hst_native_ir_2011.png)

**Exposure split of the February 2011 optical residual.** We measured the
public single-exposure ACS/WFC products from programme 11563 in a 0.24″
radius aperture. We used positive release weights and the header WCS.
Each difference below uses the same 23 January F850LP reference.
Uncertainties are the scaled median absolute deviation of 60 nearby
apertures. Their counts describe the local image and the apertures can
share pixels. The measurements omit PSF matching and aperture corrections.

| 6 February 2011 UTC | ACS exposure or stack | F850LP difference (µJy) | Controls at least as positive |
| --- | --- | ---: | ---: |
| 14:07:08 | `jb5x5bqlq` | +0.17 ± 0.39 | 18/60 |
| 14:30:11 | `jb5x5bqnq` | +2.94 ± 0.49 | 1/60 |
| Both exposures | Exposure-time weighted stack | +1.77 ± 0.45 | 2/60 |

Both exposures cover the aperture. The positive core is about 0.074″
from the JWST position on the header WCS and is visible only in the
second exposure. Two 28 February F850LP images overlap the cutout but contribute
zero valid pixels to the target aperture and sky annulus, so they give
no usable flux constraint at the target.
[HST programme 11563](https://www.stsci.edu/hst-program-info/program/?program=11563) ·
[Aperture measurements, FITS ranges and exposure metadata](../results/jwst_cross_detector/module_b_001_jan2011_hst_optical.json) ·
[Optical visit images and photometry](../figures/jwst_cross_detector/module_b_001_jan2011_hst_optical.png).

![Observed Hubble F850LP differences in each 6 February 2011 exposure and their stack. The positive core is visible only in the second exposure.](../figures/jwst_cross_detector/module_b_001_jan2011_hst_optical_splits.png)

**Native detector flags on 6 February 2011.** We projected the fitted
residual position onto each calibrated ACS exposure using the
released distortion tables. The brightest pixel in the second
exposure is 0.029″ from that position and contains 2,660 electrons
above local sky. It carries DQ flag 4096, which STScI uses for
cosmic rays and detector artifacts. Ten pixels within 0.24″ of the
fitted core carry that flag. The first exposure has none in the
same sky aperture. The second exposure's sky-subtracted aperture
rate falls from **6.81 to 0.23 electrons per second** when we
exclude only pixels carrying flag 4096. It falls to 0.19 electrons
per second when we retain the 67 of 78 pixels with no flags.
The flag 4096 cut alone removes 97% of the signal.
The flagged cluster and the exposure
split support an instrumental origin for the 6 February residual.
The rates are detector diagnostics with no aperture or pixel-area
correction. The two archival dates provide no established evidence
of a prior outburst associated with the 2026 JWST event.
[STScI ACS data-quality flags](https://www.stsci.edu/hst/instrumentation/acs/data-analysis/dq-flag-definitions) ·
[Native pixel measurements and byte ranges](../results/jwst_cross_detector/module_b_001_hst_20110206_native.json).

![Native Hubble F850LP images and pixel flags. The cluster at the residual position carries flag 4096 in the second exposure.](../figures/jwst_cross_detector/module_b_001_hst_20110206_native.png)

**VST/OmegaCAM optical imaging from 2012 to 2017.** The exact-position
ESO query returned 11 images and 16 catalogue products. We measured
all six VST-ATLAS images and five KiDS DR5 coadds in a 1″ radius aperture,
using 72 nearby apertures per image to estimate local scatter. We used
positive VST-ATLAS confidence and KiDS positive weight with zero mask
flags. The KiDS quality pixels were extracted from the archived auxiliary
FITS arrays on the parent science grid. Fluxes use the published
photometric systems, including the KiDS `DMAG` correction and the AB
conversion for ATLAS products with Vega zeropoints.
[KiDS DR5 image formats](https://kids.strw.leidenuniv.nl/DR5/format.php) ·
[VST-ATLAS photometric calibration](https://academic.oup.com/mnras/article/451/4/4238/1103881) ·
[ESO product query, checksums, and DataLink progenitors](../results/jwst_cross_detector/module_b_001_omegacam_products.json).

| UTC date | KiDS band | Signed aperture flux (µJy) | First tested total flux with ≥90% recovery, Gaussian / Moffat (µJy) |
| --- | --- | ---: | ---: |
| 29 Dec 2012 | i | +0.209 ± 0.388 | 3.00 / 3.00 |
| 6 Jan 2016 | g | −0.046 ± 0.097 | 0.75 / 1.00 |
| 12 Jan 2016 | r | −0.073 ± 0.091 | 0.75 / 0.75 |
| 4 Feb 2016 | u | +0.129 ± 0.216 | 1.50 / 2.20 |
| 4 Sep 2017 | i | +0.137 ± 0.272 | 2.20 / 2.20 |

The two KiDS i visits each integrate for 1,200 s and use disjoint
progenitors. After matching the seeing to approximately 1.1″ and fitting
the relative shift and flux scale from six nearby sources, the
late-minus-early difference is **−0.146 ± 0.303 µJy**. It is
**−0.062 ± 0.290 µJy** when smoothed to 1.35″. The corresponding
VST-ATLAS i-band difference on 1 and 25 October 2012 is
**−0.335 ± 1.268 µJy** at 1.1″. The ATLAS pair uses its header astrometry
and photometry because only one source passed the local alignment check.
Across all 11 individual measurements the largest absolute departure
is 1.63 times the local scatter, in ATLAS g.

In the KiDS i difference, at least 90% of local point-source injections pass
the five-scatter detection threshold at the first tested total fluxes
of 2.2 µJy (Gaussian) and 3.0 µJy (Moffat). Injections use the final
resampled pixels and omit added source shot noise. The results constrain
earlier optical activity in those sampled bands and visits. The October
2026 rise occurred 9–14 years later in near-infrared bands, with unmeasured
optical flux during the event.
[Per-visit photometry, matched differences, and recovery counts](../results/jwst_cross_detector/module_b_001_omegacam_history.json).

![Observed VST-ATLAS and KiDS i-band images, matched differences, and signed optical photometry with empirical uncertainties](../figures/jwst_cross_detector/module_b_001_omegacam_history.png)

**NTT/SOFI near-infrared imaging in 1998 and 2001.** We retrieved 60 H
frames from 4 August 1998 (ESO 60.A-9005(A)) and ten each in J and Ks
from 6 February 2001 (164.O-0561(B)). The reduction used the ESO
row-crosstalk correction, local sky estimates from dithered science
frames and GOODS/ISAAC images to set the astrometry and flux scale.
We rejected frames with ambiguous alignments after estimating the
common pointing offset across the dither sequence. Each accepted
frame contributes at least 95% of the source aperture, with 60 s
of nominal integration per frame.
[ESO SOFI reduction manual](https://www.eso.org/sci/facilities/lasilla/instruments/sofi/doc/manual/sofiman_2p30.pdf) ·
[ESO Imaging Survey near-infrared observations](https://doi.org/10.1051/0004-6361:20054528).

| UTC date | Band | Usable frames | Aperture flux (µJy) | Five times control scatter (µJy) | First tested flux with ≥90% recovery, Gaussian / Moffat (µJy) |
| --- | --- | ---: | ---: | ---: | ---: |
| 1998-08-04 | H | 30 | −0.43 ± 0.57 | 2.86 | 7.5 / 15 |
| 2001-02-06 | J | 5 | −0.35 ± 0.83 | 4.13 | 15 / 20 |
| 2001-02-06 | Ks | 5 | +0.24 ± 2.19 | 10.97 | 30 / 50 |

The errors are spatial scatter in coverage-matched apertures. Increasing
the minimum dither distance for sky estimation gives −0.55 ± 0.56 µJy
in H and reproduces the J and Ks estimates. The median within-frame
scatter in flux-scale estimates among the reference sources is 37–40%
in the standard reduction. Separate dark, flat, illumination and bad-pixel
calibrations were omitted. The recovery tests add model point sources
to the observed registered stacks. They describe sensitivity to an
average source signal over the exposures and leave brief flares and
losses during sky subtraction untested.

The August 1998 and February 2001 measurements yield no significant
excess at the JWST position. A 0.5 µJy injection was recovered in none
of the 604 February 2001 J-band controls for either profile, leaving a
repeat at the scale of the December 2002 ISAAC residual unconstrained.
[ESO product inventory and checksums](../results/jwst_cross_detector/module_b_001_sofi_products.json) ·
[Per-frame astrometry, signed photometry and injection trials](../results/jwst_cross_detector/module_b_001_sofi_history.json).

![Observed NTT/SOFI near-infrared images, contributing exposure counts and simulated detection sensitivity at the transient position. The magenta circle marks the target aperture, and the cyan cross marks nearby JADES 103483.](../figures/jwst_cross_detector/module_b_001_sofi_history.png)

**Additional NTT/SOFI observations in November 1998.** We retrieved
193 Ks frames from 9 November and 160 J frames from 10 November in
ESO programme 60.A-9005(B). All science frames were available for
estimating the dithered sky. The transient lies near the detector
edge, where a registration template centred on the transient had
too little overlap with the sky-subtracted images. We moved the
registration grid 62 arcsec west and 65 arcsec north, toward the
original SOFI pointings. The larger VLT/ISAAC reference cutouts
cover this grid while preserving controls around the transient.

| UTC date | Band | Frames covering ≥95% of the aperture | Nominal exposure (s) | Signed aperture flux (µJy) | Five times control scatter (µJy) | First tested flux with ≥90% recovery, Gaussian / Moffat (µJy) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1998-11-09 | Ks | 50 | 3,000 | +0.49 ± 0.56 | 2.81 | 7.5 / 15 |
| 1998-11-10 | J | 31 | 1,860 | +0.32 ± 0.27 | 1.35 | 5 / 7.5 |

The aperture radius is 0.6 arcsec and the errors reflect the scatter
among 124 Ks and 104 J controls at comparable depth. A wider dither
cut for the sky gives +0.52 ± 0.55 µJy in Ks and +0.31 ± 0.30 µJy
in J using the same exposures. Neither date yields a significant
excess. The standard reduction recovers 0.5 µJy in one of 104 J
controls for each assumed point-source profile, so these data
leave a recurrence at the amplitude of the December 2002 ISAAC
J-band residual unresolved. The tests apply to signals in
the registered coadd, with brief flares and losses from sky
subtraction unmeasured. The bias from differences in passbands,
uncorrected flat-field structure and PSF aperture losses is outside
the quoted errors.
[ESO exposure metadata and checksums](../results/jwst_cross_detector/module_b_001_sofi_november_products.json) ·
[Registered frames, photometry and recovery trials](../results/jwst_cross_detector/module_b_001_sofi_november.json).

![Observed November 1998 SOFI images, exposure coverage and simulated point-source recovery near JADES 103607.](../figures/jwst_cross_detector/module_b_001_sofi_november.png)

**NTT/SUSI red optical imaging on 22 October 1998.** The EIS-DEEP
AXAF2 sequence contains 22 raw WB #825 images. Their headers supply
detector pixel coordinates, so we fitted each chip against Gaia DR3
stars propagated to the observing epoch. The Gaia solutions place
the transient coordinate on the second chip in 15 exposures,
6.2–17.4 arcsec inside the active edge. Each solution uses 5–7 Gaia
stars and has an internal RMS of 0.036–0.067 arcsec. The 15 frames
represent 3,750 s of nominal exposure with start times between
03:26 and 08:35 UTC. The second chip remains astrometrically
unresolved in the other seven frames.
[EIS-DEEP optical observations](https://eso.org/sci/activities/projects/eis/surveys/strategy_EIS-deep.html) ·
[ESO SUSI2 filter and detector documentation](https://www.ls.eso.org/sci/facilities/lasilla/instruments/susi/docs/susi_2002onlinemanual.html) ·
[Per-exposure Gaia matches, edge distances and checksums](../results/jwst_cross_detector/module_b_001_susi_red_1998.json).

![Observed NTT/SUSI pixels at the JWST position and Gaia-registered distances to the second chip's edge in the 1998 red optical sequence.](../figures/jwst_cross_detector/module_b_001_susi_red_1998.png)

We removed the row overscan, combined five bias frames on each side
of the observing night, and applied five WB #825 twilight flats.
The 15 exposures were registered to a common 0.20-arcsec grid and
median-combined. Eight distinct Pan-STARRS1 DR2 sources set
the exposure zero points and a common colour term. The flux scale
is evaluated at stellar `r − i = 0.30`. ESO documents vignetting in
the lowest 250 binned rows. All target measurements use that
part of the chip. Three withheld reference stars in those rows
had residuals of −0.092, −0.008 and +0.141 mag. The reference
scatter is 0.165 mag, corresponding to about 16% in flux as
an estimate of scale uncertainty separate from the aperture errors.
[Pan-STARRS1 DR2 catalogue](https://catalogs.mast.stsci.edu/docs/panstarrs.html) ·
[Detector calibration and catalogue receipts](../results/jwst_cross_detector/module_b_001_susi_red_1998_calibration.json).

| UTC interval, exposure starts | Frames | Signed 0.6-arcsec aperture flux (nJy) | First tested flux with ≥90% recovery, Gaussian / Moffat (nJy) |
| --- | ---: | ---: | ---: |
| 03:26–08:35 | 15 | +75 ± 31 | 300 / 450 |
| 03:26–04:12 | 9 | +80 ± 38 | 350 / 500 |
| 08:01–08:35 | 6 | +54 ± 44 | 450 / 750 |

The later-minus-earlier flux is −19 ± 57 nJy, based on 246
common control apertures. A larger background mesh gives
+73 ± 31 nJy for the full night. The weak positive signal in
the full stack shows no significant change across the two time
groups. Hubble Legacy Fields resolves components 90752 and 90713
at Gaia-corrected distances of 0.083 and 0.744 arcsec from the transient coordinate. They have
F606W total fluxes of 66.8 ± 4.2 and 27.3 ± 4.5 nJy, respectively.
Their separation is below the SUSI2 seeing of about 0.91 arcsec,
so persistent optical light can contribute to the ground-based
aperture. The HST catalogue combines dates and uses different
passbands and apertures. It cannot calibrate a 1998 difference.
The 1998 limits apply to red-optical, point-like signals averaged
over the sampled exposures. The reduction has no dedicated fringe
or dark correction, and the within-night comparison omits PSF matching.
[HST HLF GOODS-S v2.1 catalogue](https://archive.stsci.edu/prepds/hlf/) ·
[Signed optical measurements and recovery trials](../results/jwst_cross_detector/module_b_001_susi_red_1998_flux.json).

![Calibrated NTT/SUSI2 optical image, exposure counts and measured recovery of synthetic point sources near the JWST transient.](../figures/jwst_cross_detector/module_b_001_susi_red_1998_flux.png)

**VLT GOODS/ISAAC and HUGS HAWK-I near-infrared images.** We measured
15 of 21 public science cutouts whose ESO archive footprints include the
JWST position. Six yielded no usable target aperture, including
the late-2001 ISAAC Tile 14 products. The earliest usable dated ISAAC
tile is the January–February 2002 Ks coadd, with −21.5 ± 131.1 nJy in
a 0.6-arcsec aperture. The broader GOODS mosaic includes observations
from 1999, and its header gives the date range of the whole product.
We calibrated the science pixels with the FITS zeropoints and measured
local control scatter without the ancillary weight maps.
[GOODS/ISAAC release](https://archive.eso.org/cms/eso-data/data-packages/goods-isaac-final-data-release-version-2-0.html) ·
[HUGS survey](https://doi.org/10.1051/0004-6361/201423543).

The strongest single-product point-source fit is in the October–December
2002 ISAAC J coadd. Simultaneous fits at the JWST position and JADES 103483
give +177 ± 50 nJy with a Gaussian profile and +256 ± 67 nJy with
a Moffat profile at the JWST position. The target lies near a tile
boundary, and the aperture gives +104 ± 91 nJy.
Against the September 2002 J tile, paired spatial controls give
+171 ± 93 nJy and +273 ± 141 nJy for the two respective profile fits.
Both differences are below twice the local scatter. The positive
single-coadd fit therefore does not establish a historical flare.
The largest absolute Ks aperture difference among the disjoint coadds
is −738 ± 246 nJy between the 2002 ISAAC Tile 13 stack and HUGS GD2.
It drops to −154 ± 244 nJy or −294 ± 283 nJy in the two joint fits,
which makes the apparent difference sensitive to extraction method.

The seeing-homogenized HUGS Ks mosaic gives +83.6 ± 31.1 nJy, with
a nominal aperture depth of 156 nJy at five times the local scatter.
Its natural-seeing counterpart reprocesses overlapping observations
and gives +79.7 ± 34.1 nJy. The most precise same-band comparison
between two disjoint HUGS tiles gives −38.5 ± 49.0 nJy for the Gaussian
fit, equivalent to a nominal five-scatter depth of 245 nJy.
These depths exceed the +37.8 ± 3.8 nJy JWST F200W excess in a
different passband. Coadd averaging can further dilute a short flare.
No repeat is established in the sampled images, and a repeat at the
JWST amplitude remains unconstrained.
[FITS cutout inventory and checksums](../results/jwst_cross_detector/module_b_001_vlt_nir_products.json) ·
[Signed photometry, paired comparisons and control values](../results/jwst_cross_detector/module_b_001_vlt_nir_history.json).

![Observed infrared cutouts from ISAAC and HAWK-I with aperture measurements and local scatter. The magenta circle marks the JWST position and the teal cross marks JADES 103483. Pale grey regions lack usable science pixels.](../figures/jwst_cross_detector/module_b_001_vlt_nir_history.png)

**Nightly ISAAC J-band check in 2002.** The published F13 stack names
90 raw exposures, 30 each on 26 and 27 October and 26 December UTC.
After correcting and validating astrometric alignment against the GOODS
reference images, only 4, 10 and 9 frames on those nights, respectively,
cover at least 95% of the target aperture. The 26 October frame solutions
need a median correction of 12.7 arcsec in the reference image's x direction.
That night's four covering exposures leave too few comparable controls
for qualified photometry. The registered stacks use a sky pattern derived
from nearby dithers and matched field apertures for the flux scale.
The revised calibration selects compact reference sources at least
4.2 arcsec apart. Unclipped peaks prevent multiple pixels in a bright
source core from counting as separate calibrators.
They omit separate dark and flat products, so position-dependent residuals
can remain. The quoted errors use local control scatter.
[ISAAC survey reduction and calibration](https://doi.org/10.1051/0004-6361/200912940).

| UTC date | Tile | Frames covering at least 95% of the aperture | Signed aperture flux (nJy) |
| --- | --- | ---: | ---: |
| 2002-09-15 | F19 | 36 | +34 ± 117 |
| 2002-09-22 | F19 | 29 | −57 ± 113 |
| 2002-09-23 | F19 | 18 | +59 ± 188 |
| 2002-10-26 | F13 | 4 | unavailable |
| 2002-10-27 | F13 | 10 | −67 ± 212 |
| 2002-12-26 | F13 | 9 | +415 ± 267 |

The December stack gives +415 ± 267 nJy in the 0.6-arcsec aperture,
+604 ± 194 nJy in the joint Gaussian fit, and +867 ± 364 nJy in
the joint Moffat fit. Two of the 37 coverage-matched Gaussian controls
have absolute deviations at least as large as the target. The
27 October to 26 December differences are +417 ± 263 nJy in the
aperture, +657 ± 252 nJy for the Gaussian and +1,059 ± 500 nJy
for the Moffat profile. The three individual September comparisons
have too few matched aperture controls against December. Their
Gaussian differences are each below twice the control scatter.
Splitting the nine December exposures that cover the
aperture into alternating groups gives +450 ± 303 and +449 ± 261 nJy in
aperture photometry. The positive signs agree across the splits, with
both amplitudes below twice their control scatter. The splits reuse a
common reference and some sky inputs. The evidence isolates 26 December
as the stronger night in the F13 stack and leaves the flare hypothesis
unconfirmed. Five times the aperture scatter is 1.06 µJy on 27 October
and 1.34 µJy on 26 December. The J-band measurements leave excursions
at the tens-of-nJy scale seen by JWST in other bands unconstrained.

The 40 F13 Ks exposures from 26 December use different photons from the
J sequence. The last J frame with 95% aperture coverage ends at a
nominal 04:28:05 UTC. The first Ks frame with comparable coverage starts
at 04:44:37 UTC, a gap of 16 min 32 s. Twelve Ks frames qualify, each
combining 90 s of integration. The nominal windows use the FITS starts
and detector integration times. They do not provide simultaneous
coverage in the two filters.

The original 26-arcsec control grid supplies 18 apertures with
comparable coverage, below the 20-control threshold. Extending the
same grid to 38 arcsec yields a Ks aperture flux of −564 ± 631 nJy.
The alternate background estimate using wider dither separations gives
−311 ± 515 nJy. The errors describe local spatial scatter. In frames
that cover the target, the median relative scatter of individual
field-source flux-scale estimates is about 25%. The two reductions
share raw frames and the mosaic flux reference.

The nominal five-scatter Ks aperture depth is 3.16 µJy in the
standard stack. Synthetic point sources inserted into that observed
coadd first reach 90% recovery among the 30 tested controls at
7.5 µJy for a Gaussian and 10 µJy for a Moffat profile on the tested
flux grid. At 2 µJy or below, neither profile is recovered at the
target or any control. Those are image-level sensitivities. The
negative Ks estimates and this depth leave a counterpart on the
scale of the J residual unconstrained and establish no historical
flare or source class.
[Ks raw exposure checksums](../results/jwst_cross_detector/module_b_001_isaac_ks_products.json) ·
[Frame timing and measurements](../results/jwst_cross_detector/module_b_001_isaac_ks_same_night.json).

![Observed Ks-band cutout, coverage map, local exposure times, and simulated sensitivity](../figures/jwst_cross_detector/module_b_001_isaac_ks_same_night.png)

**VLT/VIMOS optical imaging from 2002 to 2007.** Within the 18 December
2002 to 3 January 2003 ESO pointing-center search, 24 raw VIMOS science
quadrants come from 21 December. Three 120-second U, V and I frames
nominally place the JWST coordinate on CCD-60A, 0.93 arcsec from the
active detector edge after excluding prescan and overscan columns.
The downloaded detector pixels show structure near that edge. These
images precede the ISAAC J-band residual by five days. The raw header
astrometry and incomplete local sky annulus leave their photometric
sensitivity unqualified.
[ESO VIMOS pipeline and pre-imaging documentation](https://ftp.eso.org/pub/dfs/pipelines/vimos/vimos-pipeline-manual-5.0.pdf).

We measured 54 calibrated U, V, R and I observing blocks on 31 nights
from 20 November 2003 to 9 December 2005. Five additional geometry hits
fail the usable aperture or sky-annulus check. The 0.6-arcsec aperture
measurements use the scatter among common local sky apertures. The
nominal five-scatter depths span 25.15–26.97 mag in U, 25.90–26.02 in V,
24.06–26.58 in R and 24.10–25.37 in I on the release's Vega system.
These are aperture depths before a point-source aperture correction
or a completeness test.
[ESO VIMOS observing-block release](https://doi.eso.org/10.18727/archive/60).

The four R observing blocks on 20 November 2003 give the strongest
nightly aperture signal, +13.29 ± 3.33 trillionths of the Vega R
reference flux. After smoothing to an approximate common seeing FWHM
of 1.5 arcsec, those four blocks are brighter than the weighted mean
of the 16 later R blocks by +3.75 ± 2.31 trillionths of the reference
flux using 65 shared controls. The excess above the later baseline is
1.63 times the control scatter. The night was selected after examining
the series. This comparison leaves an earlier flare unconfirmed.

The longer GOODS coadds measure **+21.6 ± 3.4 nJy in U** and
**+47.3 ± 6.5 nJy in R** in the same aperture. Their product dates span
2004–2006 in U and 2003–2007 in R. They establish earlier optical light
within the aperture. GOODS-S 21067 lies 0.22 arcsec from the JWST
coordinate, compared with the VIMOS seeing FWHM of 0.7–0.8 arcsec.
Two fixed-position fits leave the JWST-position component below three
times the control scatter for both Gaussian and Moffat profiles in
both bands. The component estimates depend on profile shape and
nominal astrometry. The aperture light can include the optical
neighbor, and the coadds can reuse some dated observing blocks.
[GOODS/VIMOS data release](https://www.eso.org/sci/observing/phase3/data_releases/goods_vimos_im_dr1.pdf) ·
[Raw and calibrated product receipts](../results/jwst_cross_detector/module_b_001_vimos_products.json) ·
[Per-block measurements, control apertures and seeing-matched comparison](../results/jwst_cross_detector/module_b_001_vimos_history.json).

![Observed VIMOS pixels near JADES 103607, including three raw edge exposures from 21 December 2002 and calibrated historical images. The magenta circle marks the JWST aperture.](../figures/jwst_cross_detector/module_b_001_vimos_history.png)

![Signed VIMOS optical aperture measurements by date, with local control scatter as error bars.](../figures/jwst_cross_detector/module_b_001_vimos_history_epochs.png)

The registered Hubble ACS F850LP images starting on 31 October and
20 December give −29.1 ± 22.7 and +6.9 ± 16.8 nJy differences from
other optical epochs. The cited Hubble visits are days away from
the ISAAC snapshots and use a different passband. The nearest of
19 entries in the preliminary GOODS/HST CDF-S transient list is
SN 2002kb, 107.2 arcsec away. The list is incomplete.
[STScI GOODS transient list](https://www.stsci.edu/science/goods/transients.html) ·
[Registered Hubble aperture measurements](../results/jwst_cross_detector/module_b_001_hst_acs_f850lp_registered.json).

The measured Chandra epochs skip 2002. All 2002 entries in the local
RapidXMM query start in January. These X-ray records leave the September,
October and December ISAAC observing windows untested.
[Chandra campaign summary](../results/jwst_cross_detector/module_b_001_chandra_full_history.json) ·
[RapidXMM observation dates](../results/jwst_cross_detector/module_b_001_rapidxmm.json).

The archive input ledger and nightly result include the raw filenames,
registered frame coordinates, aperture coverage and comparison samples.
Install the `rosat` optional dependency for portable decoding of legacy
Unix-compressed FITS files, or pass the path to a compatible `gzip`
with `--gzip`.
[Raw exposure checksums](../results/jwst_cross_detector/module_b_001_isaac_epoch_products.json) ·
[Nightly photometry and matched differences](../results/jwst_cross_detector/module_b_001_isaac_j_epochs.json).

![Observed nightly ISAAC images, per-pixel frame counts, and signed J-band fluxes with error bars](../figures/jwst_cross_detector/module_b_001_isaac_j_epochs.png)

**Dark Energy Survey, DECam z band.** We screened 6,011 calibrated
detector records from the DES proposal in 24 date ranges covering
July 2013 through June 2019. Detector footprints contain the
transient position in 1,459 distinct exposures between January
2014 and December 2018. Of these, 1,140 have matching public DR2
science and mask cutouts and an exact filename match to a Y6 Gold
FGCM zeropoint. The matched products span August 2014 to September
2018 and come predominantly from the DES supernova field C3. We
matched the exposure and CCD numbers before checking the reduction
filename for the zeropoint. The unmatched footprints remain
coverage metadata.
[DES DR2 processing and flux calibration](https://arxiv.org/abs/2101.05765) ·
[NOIRLab single-epoch cutout documentation](https://datalab.noirlab.edu/docs/manual/UsingAstroDataLab/DataAccessInterfaces/SimpleImageAccessSIA/SimpleImageAccessSIA.html) ·
[DES Y6 Gold zeropoint release](https://datalab.noirlab.edu/news/newsletters/2025-06) ·
[Coverage and calibration inventory](../results/jwst_cross_detector/module_b_001_des_z_inventory.json).

Of 107 nights with at least two eligible exposures, the first pixel
analysis selects the longest eligible exposure sum in each available
month and measures up to three exposures per night. All 84 selected
exposures were usable across 28 nights from August 2014 to September
2018. We excluded masked pixels, matched the reported seeing to
1.5 arcsec FWHM with Gaussian kernels and subtracted a median
reference drawn from other observing seasons. Forced photometry
uses a 1.0-arcsec aperture. The median local control scatter is
170 nJy, with a range of 87 to 854 nJy. The largest positive
score occurs on the night beginning 20 August 2017 at
+257 ± 122 nJy. Of 41 control sites covering that night and at
least 80% of the scan, 21 reach a score at least as high.

We added Gaussian and Moffat point-source profiles to the residual
coadds at nearby control positions and repeated the same aperture
measurement. At a threshold of five times the local control scatter,
no 350 nJy injection was recovered in either profile on the sampled
nights. For 24 of the 28 nights the first tested flux with at least
90% recovery is between 1.0 and 2.0 µJy for a Gaussian profile, and
between 1.5 and 3.0 µJy for a Moffat profile. These trials constrain
bright z-band events persisting through the sampled exposures.
They leave fainter activity, shorter flares and unsampled nights
unresolved. This comparison uses observer-frame z-band fluxes.
[Nightly photometry, controls and recovery trials](../results/jwst_cross_detector/module_b_001_des_z_history.json) ·
[Vector figure](../figures/jwst_cross_detector/module_b_001_des_z_history.pdf).

![DES z-band aperture residuals with local error bars and observed images for the largest positive score](../figures/jwst_cross_detector/module_b_001_des_z_history.png)

**Las Cumbres Observatory r′ band, 2017 to 2026.** The public
archive returned 17 final reduced imaging exposures at the
transient position. Fourteen provided calibrated measurements
on five UTC dates. Ten 240-second images from 21 August 2017
give the deepest Las Cumbres comparison. The weighted forced
flux is **−0.59 ± 1.24 µJy**. Five times the measured local
scatter corresponds to **r′ ≈ 21.92 AB**. The corresponding
95% recovery amplitude on the sampled control apertures is
**r′ ≈ 21.64 AB**, assuming a source present across the
47-minute observing sequence. This constrains bright earlier optical
activity on that night. The remaining calibrated exposures
are short autofocus images. Two other focus images yielded
signed counts with insufficient reference stars for calibrated
fluxes, and the January 2017 position was too close to the
detector edge for a complete sky annulus.
[Las Cumbres Science Archive](https://lco.global/documentation/archive-documentation/) ·
[BANZAI reduction](https://arxiv.org/abs/1811.04163) ·
[Frame IDs, observing geometry and checksums](../results/jwst_cross_detector/module_b_001_lco_eso_inventory.json).

Native source apertures use a radius of one image FWHM and
a local background annulus. We fit each image's calibration
against Pan-STARRS1 stellar r magnitudes at a fixed color
of g−i = 0.7. Error bars come from the scatter in blank apertures.
For the 2017 sequence, we applied the same weighted average
to the target and common control positions. The conversion to
AB is approximate for a transient of unknown optical color.
[Pan-STARRS1 photometric system](https://arxiv.org/abs/1203.0297) ·
[Calibrators, signed fluxes and sensitivity by epoch](../results/jwst_cross_detector/module_b_001_lco_r_history.json).

![Observed Las Cumbres r-prime images, the source aperture, and historical measurements with local uncertainties](../figures/jwst_cross_detector/module_b_001_lco_r_history.png)

**Euclid DR1 H band, August 2024 and January 2025.** The IRSA
position query returned 34 H-band visit stacks. We inspected the
science, noise and data-quality images in each stack. Thirty-three
visits have usable pixels and local control measurements, including
18 in August and 15 in January. One nominally covering visit has
masked pixels in the target aperture. The published science images
already use calibrated flux density units. We accounted for
pixel area when putting them on a common local sky grid.

The 0.75-arcsec aperture comparison of the two campaign medians
gives +72.8 ± 50.7 nJy in January minus August. The scatter for
individual visits ranges from 73 to 247 nJy. The largest positive
visit is 6 August 2024, with +330 ± 110 nJy relative to the other
visit stacks. Across aperture radii of 0.60–0.90 arcsec and three
reference choices, the score ranges from 1.89 to 3.65 times its local
scatter. Seven control sites cover all 33 tested visits, and one of
them reaches a score at least as high as the target peak. Among
39 sites that cover the peak visit and at least 80% of the whole
scan, seven reach that score. These ranks describe the sampled
controls. The result leaves the excess ambiguous, with unmatched
PSFs and unresolved light as possible contributors.

This work has made use of the Data Release (DR1) data from the
Euclid mission of the European Space Agency (ESA).
[Euclid DR1 near-infrared processing](https://arxiv.org/abs/2611.16119) ·
[IRSA Euclid DR1 stacked NIR data](https://doi.org/10.26131/IRSA682) ·
[Visit photometry and FITS byte-range receipts](../results/jwst_cross_detector/module_b_001_euclid_dr1_h_history.json).

![Observed Euclid visit photometry, H-band campaign cutouts and signed image differences](../figures/jwst_cross_detector/module_b_001_euclid_dr1_h_history.png)

**Euclid 6 August 2024 exposure check.** We repeated the aperture
measurement with a reference made from the same eight other visits in
Y, J and H, five from August 2024 and three from January 2025. The
0.75-arcsec aperture gives −86 ± 107 nJy in Y, −41 ± 117 nJy in J and
+351 ± 132 nJy in H. The uncertainties are robust scatter among nearby
control apertures. The images in the three filters were taken in
sequence during the visit, which limits an interpretation as a
simultaneous color.

The Euclid Q1 archive returns three calibrated H exposures for
observation 3025, with dither indices 0, 2 and 3. The exposure
start times were 09:27:39, 10:03:11 and 10:20:57 UTC. We masked pixels
marked invalid by the Q1 quality flags, required finite positive RMS
and used the detector AB zero points to calibrate the images. Against
the same H reference, dithers 0 and 2 give +376 ± 283 nJy and
+286 ± 278 nJy on DET34. Each excess is within 1.4 times the local
control scatter. Dither 3 places the target on DET44, where masked
pixels prevent an aperture measurement. No calibrated H file for
dither 1 is listed in the public Q1 inventory.

The positive H residual persists under a different choice of visit
reference. The two usable individual exposures share a detector and
reference, and their photons contribute to the same visit stack.
Residual structure and unmatched PSFs limit the interpretation.
These measurements leave both the existence of a distinct 2024
transient and its possible association with the 2026 event unresolved.
[Euclid Q1 calibrated frame documentation](https://euclid.esac.esa.int/dr/q1/dpdd/nirdpd/dpcards/nir_calibratedframe.html) ·
[Exposure and filter photometry with byte-range receipts](../results/jwst_cross_detector/module_b_001_euclid_3025.json) ·
[Vector figure](../figures/jwst_cross_detector/module_b_001_euclid_3025.pdf).

![Observed Euclid H visit and reference, Y, J and H subtraction images, and three native H exposure residuals at the JWST position](../figures/jwst_cross_detector/module_b_001_euclid_3025.png)

**Swift, 3 August 2024.** The Swift master log returns 156
pointings within 0.5 degrees of the target from July 2007 to
February 2026, including 101 with centers within 8.5 arcmin.
The closest of these inner-cone pointings to the Euclid H excess
is observation 00080490003. Its calibrated XRT exposure map
gives 443.8 s across a 20-arcsec aperture at the transient
position. We counted zero cleaned photon-counting events
in 0.3–10 keV in the aperture and zero in the 32–60 arcsec
background annulus. The one-sided 95% upper bound on gross
aperture rate is 0.00675 counts per second. The bound uses
the aperture-mean exposure and has no PSF or spectral conversion.
The UVOT UVW2 image from the same visit has 152.3 s of exposure at
the exact position. The XRT integration started 60.8 hours before
the first usable Euclid H exposure. It constrains activity at
that earlier time. The UVW2 image contributes coverage with
unmeasured photometric sensitivity.
[Swift observing log](https://heasarc.gsfc.nasa.gov/W3Browse/swift/swiftmastr.html) ·
[Swift XRT exposure-map calibration](https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/xrtexpomap.html) ·
[Pointing records, counts and exposure maps](../results/jwst_cross_detector/module_b_001_swift_coverage.json).

![Swift XRT events and an observed UVW2 image at the target position](../figures/jwst_cross_detector/module_b_001_swift_coverage.png)

**Swift XRT, July 2007 to February 2026.** We inspected the public
photon-counting products for all 153 Swift master-log entries with
nominal XRT exposure in the half-degree cone. We matched the
cleaned event file to the exposure map by spacecraft time bounds
and usable on-time. This separates the archived photon-counting
window variants when both exist for an observation. Two maps
were unavailable, 13 positions fell outside the map arrays, 23
apertures had zero target exposure and five were only partly
exposed. The remaining 110 visits provide 565.7 ks of summed
20-arcsec aperture exposure, of which 513.1 ks dates to 2007.

In 0.3–10 keV the aperture contains 79 counts against 68.1
expected from exposure-scaled background annuli. The conditional
on/off probability of that many counts or more is 0.128. The
conservative 95% bound on the gross aperture rate is
1.68 × 10⁻⁴ counts s⁻¹. The strongest individual residual is
three counts in 1–2 keV on 16 December 2007. Its local
probability is 0.035, and it does not survive correction over
the 660 visit and band tests. The 20-arcsec aperture includes
a catalogued Chandra AGN 13.05 arcsec away. Two disjoint
6-arcsec apertures at the JWST and AGN positions contain 10 and
7 counts in the combined Swift images. They receive nearly
equal exposure and sample overlapping point-spread functions.
[Swift XRT calibration and angular resolution](https://swift.gsfc.nasa.gov/about_swift/xrt_desc.html) ·
[Luo et al. 7 Ms Chandra catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/228/2) ·
[Public product inventory](../results/jwst_cross_detector/module_b_001_swift_xrt_products.json) ·
[Native event measurements and limits](../results/jwst_cross_detector/module_b_001_swift_xrt_history.json).

![Swift count-rate bounds by observation and observed XRT events at the JWST position with Chandra source markers](../figures/jwst_cross_detector/module_b_001_swift_xrt_history.png)

The Living Swift XRT Point Source Catalogue service supplies
forced measurements for 114 individual visits and three
overlapping stacks. Its deepest stack has 523.5 ks of exposure at
the position and a 3-sigma 0.3–10 keV limit of
7.57 × 10⁻⁵ counts s⁻¹ after the service's point-spread and
exposure corrections. One stack spanning July 2007 to November
2020 is flagged in 2–10 keV. The service gives a rate of
4.93 × 10⁻⁵ counts s⁻¹ with lower and upper errors of
1.82 × 10⁻⁵ and 1.98 × 10⁻⁵ counts s⁻¹. The other two
overlapping stacks and all individual visits lack a hard-band
flag. The native 2–10 keV comparison gives 37 counts against
33.4 expected. The analyses use different apertures and background
methods and reuse Swift observations.

The archived hard-band image and model background reproduce the
flagged stack's 69 counts and 47.44 expected within the service's
28.3-arcsec aperture. The one-sided Poisson tail is 0.00194 with
the background model held fixed. It omits background-model
uncertainty and the search trials. Within 6 arcsec of the JWST
position there are three counts against 1.99 expected. The same
aperture at the nearest Chandra AGN has five against 2.09 expected.
Two catalogued Chandra sources lie inside the large aperture and
a third lies near its edge. The Swift image leaves the origin and
timing of the hard-band excess unresolved. The long stack precedes
the Euclid and JWST events.
This work made use of data supplied by the UK Swift Science Data
Centre at the University of Leicester.
[Evans et al. LSXPS analysis](https://www.swift.ac.uk/LSXPS/paper.php) ·
[Upper-limit service method](https://www.swift.ac.uk/LSXPS/uldocs.php) ·
[Hard-band image measurements and archive checksums](../results/jwst_cross_detector/module_b_001_lsxps_hard_stack.json).

![Observed hard-band Swift counts and the image after subtracting the archive background model](../figures/jwst_cross_detector/module_b_001_lsxps_hard_stack.png)

**Chandra 7 Ms Deep Field South, 1999 to 2016.** At the transient
position, a 1.5-arcsec radius gives 13 counts in 0.5–2 keV and 30
in 2–7 keV. The 8–20 arcsec annulus predicts 11.6 and 25.2 counts
in those apertures, respectively. The one-sided background
probabilities are 0.38 and 0.20 under a locally uniform count
background. The conservative 95% Poisson upper bounds are 20.7
and 40.7 expected counts in the aperture without subtracting
background or correcting for the PSF. The local exposure maps
were sampled at the target. These merged images probe persistent
X-ray emission, while short flares require separate observing
intervals and a local response calculation.
[Chandra survey paper](https://arxiv.org/abs/1611.03501) ·
[Released Chandra images](https://zenodo.org/records/8021940) ·
[Chandra and Spitzer measurements](../results/jwst_cross_detector/module_b_001_chandra_spitzer_history.json).

![Observed soft and hard Chandra count images and 2004 Spitzer IRAC cutout](../figures/jwst_cross_detector/module_b_001_chandra_spitzer_history.png)

**Persistent Chandra energy-flux bounds.** We used the released
effective-area exposure maps and measured the aperture throughput
of nearby catalogued X-ray sources at comparable off-axis angles.
The reference counts are the catalogue's aperture-corrected net
counts. We also repeated the source apertures after shifting their
centres by up to 0.35″ to bracket the reported TENIS-to-Gaia offset.
The flux bounds use the lowest measured reference fraction after
adding the catalogue's upper count error to each reference denominator.
They retain every counted photon in the target aperture and assume
the release-map photon index of 1.4. The 95% Poisson level is
conditional on this spectrum, centroid range, and empirical aperture
calibration. These bounds apply to persistent emission averaged over
the archived 1999–2016 exposure. The full band shares the photons
in the soft and hard bands.

| Band (keV) | Counts at the nominal 1.5″ aperture | Masked-annulus background estimate (counts) | Empirical aperture fraction floor | Largest conditional 95% flux bound over tested offsets (erg cm⁻² s⁻¹) |
| --- | ---: | ---: | ---: | ---: |
| 0.5–2 | 13 | 8.85 | 0.762 | 3.17 × 10⁻¹⁷ |
| 2–7 | 30 | 23.34 | 0.704 | 1.83 × 10⁻¹⁶ |
| 0.5–7 | 43 | 32.18 | 0.733 | 1.43 × 10⁻¹⁶ |

The nearest main-catalogue source, AGN 818, is 13.05″ away. Masking
catalogued sources from the background annulus lowers its full-band
surface density by 13%. The resulting full-band excess has a local
binomial tail of 0.040 before accounting for the bands, radii and
offsets examined. Ten apertures at the same separation from the AGN
contain 25–37 full-band counts. This is a marginal excess whose
interpretation depends on how the local background is estimated.
The release background has the same counts as the science image in
the nominal target aperture, so it supplies no independent estimate
there. The flux bound keeps the possible excess and any AGN wings.
[CDF-S images, background products, and exposure maps](https://personal.science.psu.edu/wnb3/cdfs/cdfs-chandra.html) ·
[Aperture reference measurements and tested position variants](../results/jwst_cross_detector/module_b_001_chandra_persistent.json).

![Observed Chandra soft and hard counts around JADES 103607 and conditional flux bounds by aperture radius](../figures/jwst_cross_detector/module_b_001_chandra_persistent.png)

**Chandra source separation at the JWST position.** We fitted the
original CDF-S pixels with separate compact components at the JWST
position and JADES 103483, 1.56″ away. The Poisson fit includes a
background that can vary across the target region. The baseline
point-spread function is the mean of four nearby bright reference
sources after local background subtraction and normalization within
4.5″. Each reference was tested separately, along with two additional
sources, common astrometric offsets and different background regions.
Nine control pairs at the same separation from the catalogued AGN
818 sample the background around that source.
[CDF-S survey and catalogue](https://doi.org/10.3847/1538-4365/228/1/2) ·
[Released Chandra mosaics](https://zenodo.org/records/8021940).

| Band (keV) | Fitted counts at the JWST position | Fitted counts at JADES 103483 | Largest conditional profile caps across variants, JWST / JADES 103483 (counts) |
| --- | ---: | ---: | ---: |
| 0.5–2 | 2.9 | 0.0 | 12.4 / 7.0 |
| 2–7 | 0.0 | 0.5 | 13.0 / 17.7 |
| 0.5–7 | 3.5 | 0.0 | 17.9 / 13.6 |

Adding a component at either position improves the Poisson deviance
by at most 1.4 across the tested fits. The caps correspond to a
2.706 increase in the profiled deviance and depend on the empirical
PSFs and local background. The soft and hard bands contribute the
same photons used in the full band. This comparison supplies no
convincing spatially concentrated X-ray excess at either position
over the historical Chandra coverage. The preceding aperture bounds
retain their separate conservative treatment of background and PSF
throughput.

We also injected Poisson-sampled compact sources into the nine
observed full-band control scenes. The analysis had to prefer the
injected position and improve the conditional Poisson deviance by at
least 9. At 32 expected source counts it recovered the correct
position in 127 of 144 trials for the JWST position and 125 of 144
for the neighbouring galaxy. The first tested level above 90% was
48 expected counts for both positions. The profiles used for these
injections match the fitted profiles, and repeats share the same
observed backgrounds. The recovery fractions describe this test
of persistent emission in the historical stack.
[Source fits, PSF variants, matched background regions and recovery tests](../results/jwst_cross_detector/module_b_001_chandra_source_blend.json).

![Observed Chandra counts, fitted-background residuals, two fixed source positions and conditional count caps by energy band.](../figures/jwst_cross_detector/module_b_001_chandra_source_blend.png)

**Separate Chandra observing groups.** The Chandra Data Archive
also provides independent 0.5–6 keV images for the 2000, 2007 and
2010 observing groups. The aperture has coverage in every group.
The table compares the 1.5-arcsec aperture with the local 8–20 arcsec
background annulus. The Poisson bounds conservatively retain the
background counts and omit correction for the PSF.

| Chandra group | Pointings | Counts | Expected background | 95% upper bound on aperture counts |
| --- | ---: | ---: | ---: | ---: |
| 2000 | 9 | 4 | 3.69 | 9.15 |
| 2007 | 12 | 7 | 4.70 | 13.15 |
| 2010 | 31 | 6 | 9.92 | 11.84 |

The most positive aperture is in 2007. Its one-sided background
probability is 0.20, consistent with a chance fluctuation. These
observing groups constrain activity averaged over their sampled
pointings. A shorter flare could be diluted in a merged image or
fall between pointings.
[Chandra Data Archive](https://cxc.harvard.edu/cda/Contrib/CDFS.html) ·
[Window dates, exposure maps and aperture counts](../results/jwst_cross_detector/module_b_001_chandra_epochs.json).

![Separate Chandra count images and aperture bounds for 2000, 2007 and 2010](../figures/jwst_cross_detector/module_b_001_chandra_epochs.png)

**Chandra event lists, October 1999 to March 2016.** We screened
all 102 observing intervals in the published 7 Ms CDF-S journal.
The two 1999 intervals share a public ObsID 1431 event file.
We split their good times and photons at 1 November 1999 and
use the separately released chip footprints. The 1.5-arcsec
source aperture and 8–20 arcsec background annulus have
sufficient detector-edge clearance in 91 intervals. The
0.5–6 keV test uses full pointings and fixed 10 ks windows
with at least 5 ks of chip good time.

| Chandra group | Usable intervals | Tested 10 ks windows |
| --- | ---: | ---: |
| 1999 | 2 of 2 | 12 |
| 2000 | 7 of 9 | 65 |
| 2007 | 10 of 12 | 89 |
| 2010 | 27 of 31 | 180 |
| 2014 | 27 of 30 | 172 |
| 2015 | 16 of 16 | 100 |
| 2016 | 2 of 2 | 8 |

The strongest window still has two photons on 20 May 2015 and
about 0.074 expected background counts. Its one-sided binomial
probability is 0.00329 under the local background model. The
Bonferroni-adjusted value is 1.0 across the 717 full-interval and
shorter-window tests. No flare reaches statistical significance.

The 626 shorter windows contain 6.16 Ms of chip good time, or
1.19% of the calendar span from the first to last measured
observation. The median conservative 95% upper count rate is
3.00 × 10⁻⁴ counts/s within the aperture. This bound retains
background and omits the time-dependent PSF fraction and detector
response. It applies to emission sustained across the sampled
windows. The sparse sampling leaves brief or unsampled activity
open.
[Chandra survey observing journal](https://arxiv.org/abs/1611.03501) ·
[Combined coverage and trial accounting](../results/jwst_cross_detector/module_b_001_chandra_full_history.json) ·
[1999](../results/jwst_cross_detector/module_b_001_chandra_1999_events.json) ·
[2000](../results/jwst_cross_detector/module_b_001_chandra_2000_events.json) ·
[2007](../results/jwst_cross_detector/module_b_001_chandra_2007_events.json) ·
[2010](../results/jwst_cross_detector/module_b_001_chandra_2010_events.json) ·
[2014](../results/jwst_cross_detector/module_b_001_chandra_2014_events.json) ·
[2015](../results/jwst_cross_detector/module_b_001_chandra_2015_events.json) ·
[2016](../results/jwst_cross_detector/module_b_001_chandra_2016_events.json).

![Chandra full-pointing and 10 ks aperture photon counts in 2015 at the transient position](../figures/jwst_cross_detector/module_b_001_chandra_2015_events.png)

**NuSTAR, November 2012 to March 2013.** The HEASARC log lists
21 historical pointing centres within 12′. We measured the three
public observations with the smallest separations, using the cleaned
science-mode event lists from FPMA and FPMB. In each band we counted
events in a 25″ aperture and compared them with the median of twelve
25″ control apertures on a 100″ ring. The Chandra AGN 818 centroid
falls 13.05″ from the JWST position, inside the NuSTAR aperture.
The NuSTAR data therefore sample light from the neighbourhood,
including any emission from AGN 818. The closest position in the
published NuSTAR ECDFS source catalogue is 289.61″ away.

| First usable date (UTC) | ObsID | Signed 3–8 keV counts ± scatter | Signed 8–24 keV counts ± scatter | 95% aperture-count caps, soft / hard |
| --- | --- | ---: | ---: | ---: |
| 30 November 2012 | `60022007002` | +8.5 ± 8.8 | −12.0 ± 10.4 | 55.45 / 40.69 |
| 5 December 2012 | `60022011001` | −2.0 ± 7.4 | +0.5 ± 8.5 | 34.92 / 47.54 |
| 26 March 2013 | `60022007003` | +0.5 ± 9.6 | +5.5 ± 8.9 | 36.08 / 49.81 |

The scatter is the larger of the nominal Poisson difference
uncertainty and the scaled median absolute deviation of the control
counts. All measurements are within 1.2 times that scatter of zero.
The one-sided Poisson caps retain every aperture count, including
background and unrelated sources. They bound detected counts over
the sampled good times. An incident flux limit would require local
vignetting, detector coverage and point-spread-function corrections.
[NuSTAR ECDFS survey](https://arxiv.org/abs/1511.04186) ·
[Cleaned event files and PI calibration](https://heasarc.gsfc.nasa.gov/w3browse/all/numaster.html) ·
[NuSTAR channel definitions](https://heasarc.gsfc.nasa.gov/docs/nustar/nustar_faq.html) ·
[Apertures, good-time intervals, catalogue and archive receipts](../results/jwst_cross_detector/module_b_001_nustar_history.json).

![Observed NuSTAR 3–8 and 8–24 keV count images. Cyan circles mark the 25 arcsec aperture and blue crosses mark Chandra AGN 818.](../figures/jwst_cross_detector/module_b_001_nustar_history.png)

**XMM-Newton, July 2001 to August 2025.** The ESA RapidXMM query
returns 34 distinct pointed observations through August 2019 and
seven slews between August 2005 and August 2025. It provides 96
quality-flag-zero pointed detector measurements and seven slew
measurements in the 0.2–2 keV band. The deepest pointed soft-band
99.87% upper count rates are 2.60 × 10⁻⁴ counts/s (MOS1),
2.22 × 10⁻⁴ counts/s (MOS2) and 5.79 × 10⁻⁴ counts/s (pn).
The slews provide only 1.7–19.7 seconds of effective soft-band
exposure and upper rates of 0.39–4.52 counts/s. These archive
limits refer to detector rates from 15-arcsec pointed or 30-arcsec
slew apertures centered on the archive's nearest sky cell. Nearby
emission can contribute inside those apertures.
[RapidXMM aperture photometry methods](https://doi.org/10.1093/mnras/stac272) ·
[Observation rows, flags and rate limits](../results/jwst_cross_detector/module_b_001_rapidxmm.json).

![XMM-Newton soft-band archival limits for pointed observations and slews at the target](../figures/jwst_cross_detector/module_b_001_rapidxmm.png)

**MeerKAT MIGHTEE, December 2019 to October 2020.** In the
CDFS-DEEP 5.5-arcsec continuum image, the transient position
measures −0.71 µJy/beam at an effective 1.232 GHz. The released
local RMS is 1.29 µJy/beam. The scatter of 148 nearby samples
is 1.35 µJy/beam, giving a five-scatter point-source benchmark
of 6.75 µJy/beam. The nearest catalogue source is 14.15 arcsec
away. A bright persistent radio source is therefore unsupported
at the transient position in this coadd. The radio beam blends
subarcsecond components, and a short radio flare could be diluted
in the combined data.
[MIGHTEE release paper and observing log](https://arxiv.org/abs/2411.04958) ·
[SARAO released images and catalogue](https://doi.org/10.48479/7msw-r692) ·
[Local measurement, sensitivity and FITS receipts](../results/jwst_cross_detector/module_b_001_meerkat.json).

![Observed MeerKAT intensity and local signal-to-noise maps with the JWST position marked](../figures/jwst_cross_detector/module_b_001_meerkat.png)

**ALMA millimeter continuum, August 2016 to March 2025.** The
ALMA Science Archive returned 52 spectral-window records with
footprints covering the transient position, from 13 observing
datasets. We measured all 48 public continuum maps from the 12
datasets flagged as passing the archive's QA2 check. The four
windows from a 2019 dataset did not pass that check. We fitted the restoring beam
at the fixed JWST position in each primary-beam-corrected image
and used nearby control positions to estimate the noise. Exact
primary-beam maps were sampled in 36 windows. For the other 12,
we estimated the uncertainty directly from the corrected pixels.
[ALMA Science Archive documentation](https://almascience.eso.org/alma-data/archive/archive-notebooks) ·
[Coverage queries and FITS product inventory](../results/jwst_cross_detector/module_b_001_alma_inventory.json).

The deepest Band 3 dataset, taken on **17 March 2025**, yielded
**−1.0 ± 9.8 µJy at 96.2 GHz** across four spectral windows.
The point-source sensitivity was **48.9 µJy at five times the
local scatter**, and the 90% recovery estimate was **63.1 µJy**
for a matching compact source. The deepest Band 6 dataset,
starting **12 September 2016**, yielded **27 ± 68 µJy at
251.2 GHz**. Its five-scatter sensitivity was **342 µJy**.
The largest positive dataset-level score at the target was 1.33.
At the separate SIMBAD position of JADES 103483, 1.54″ away,
the largest absolute dataset-level score was 1.35 on the
target's noise scale. The data provide no significant compact
continuum detection at either position. The sensitivities apply
to the sampled intervals and frequencies. They leave fainter
or resolved emission unconstrained.
[Signed beam fits, noise controls and recovery depths](../results/jwst_cross_detector/module_b_001_alma_continuum.json).

![Actual ALMA Band 3 and Band 6 images and historical continuum measurements. The cross marks the JWST transient position, the green circle marks JADES 103483, and the black ellipse in each lower-left corner shows the restoring beam.](../figures/jwst_cross_detector/module_b_001_alma_continuum.png)

**VLA centimeter continuum, 1990s to January 2026.** At the fixed
JWST position we measured an NVSS 1.4 GHz mosaic, the deeper
W-CDFS 2–4 GHz mosaic, and four 3 GHz VLASS Quick Look images.
Each signed fit uses the restoring beam and local control
positions. We used the larger of the inner and outer control
scatter estimates and the published VLASS RMS when available.
The NVSS image comes from NASA SkyView and uses the survey's
45″ beam. The exact observing date at this position is absent
from that reprojected mosaic.
[NVSS survey data](https://www.cv.nrao.edu/nvss/) ·
[W-CDFS survey and observing dates](https://www.mdpi.com/2218-1997/12/2/38) ·
[VLASS Quick Look calibration](https://science.nrao.edu/vlass/data-access/vlass-epoch-1-quick-look-users-guide).

| Image | UTC epoch | Signed flux (µJy) | Five times local noise (µJy) |
| --- | --- | ---: | ---: |
| NVSS 1.4 GHz | 1990s mosaic | 114 ± 538 | 2,688 |
| VLASS 1.1 | 10 February 2018 | 186 ± 116 | 582 |
| VLASS 2.1 | 31 October 2020 | −57 ± 148 | 740 |
| W-CDFS ≈3 GHz | 24 July–9 September 2021 | −168 ± 58 | 291 |
| VLASS 3.1 | 4 June 2023 | 11 ± 206 | 1,029 |
| VLASS 4.1 | 31 January 2026 | −64 ± 158 | 790 |

None of the six images shows a significant positive source at
the transient position. W-CDFS gives the strongest local
sensitivity. The blank-position recovery trials reach 90% at
368 µJy, and 459 µJy of added matching-profile flux would be
needed to cross the same threshold on the measured negative
target residual. W-CDFS and NVSS blend the transient position
and nearby JADES 103483 within their restoring beams. VLASS 1.1
has documented pointing and flux-scale limitations.
[VLA measurements, depth estimates and cutout receipts](../results/jwst_cross_detector/module_b_001_vla_radio_history.json).

The nearest W-CDFS catalogue component is **40.29″** away.
Its peak is **284 µJy/beam**. We used the mJy/beam convention
specified in the publication for the catalogue's numeric peak
and island RMS values. The FITS column metadata instead label
these values as Jy/beam. At 1,395 catalogue positions,
the median ratio of the mosaic pixel in Jy/beam to the numeric
catalogue peak was **0.001006**, consistent with the publication's
convention.
[Released W-CDFS image and table](https://doi.org/10.5281/zenodo.18202043) ·
[Catalogue column definitions](https://www.mdpi.com/2218-1997/12/2/38).

![Observed VLA continuum images at the transient position across six historical products. The black cross marks the JWST position, and the green circle marks JADES 103483 on the finer-scale panels.](../figures/jwst_cross_detector/module_b_001_vla_radio_history.png)

The historical record samples distinct optical, infrared, X-ray
and radio observing windows. The measured flux and count-rate sensitivities
apply to those windows. Gaps in cadence and sensitivity leave the
historical frequency and physical class of the JWST event open.

#### Independent observations during the 2026 event

The MAST Hubble search on 10 December 2026 covered 1 October through
10 December within 8 arcmin. All 25 public product footprints could be
parsed, and each missed the position. The nearest edge, 22.94 arcsec
away, belongs to a WFC3 F336W mosaic from 25 October. The six additional
products compared with the November query are WFC3 images or grism
products from 8 November, with footprint edges at least 294 arcsec away.
These observations give no Hubble flux constraint on the event.
[Expanded MAST Hubble query and footprints](../results/jwst_cross_detector/module_b_001_hst_20261210_coverage.json).

The Chandra and XMM-Newton
pointing logs returned no pointing centers within 0.5 degrees in
the original 1 October through 26 November date window. The separate RapidXMM positional query also
returned zero pointed or slew observations overlapping this interval.
The Swift master log also returns zero pointing centers within
0.5 degrees for the same interval. The wide-field BAT analysis below
uses a separate instrument log and pointing geometry.
[HST programme 18004](https://www.stsci.edu/hst-program-info/visits/?program=18004) ·
[Chandra observation archive](https://heasarc.gsfc.nasa.gov/W3Browse/chandra/chanmaster.html) ·
[XMM-Newton Science Archive](https://www.cosmos.esa.int/web/xmm-newton/xsa) ·
[Swift log query](../results/jwst_cross_detector/module_b_001_swift_coverage.json) ·
[Observation IDs, footprints and query receipts](../results/jwst_cross_detector/module_b_001_independent_2026_coverage.json).

The 14 December UTC HEASARC snapshot also returned zero starts within
0.75° in the NuSTAR, XRISM, IXPE and NICER master logs for the
October–November window, using a 1 October to 16 December UTC query
bound. The all-sky control queries returned NuSTAR and IXPE starts
through 5 December and XRISM starts through 2 December. NICER's
latest listed record is a 4 July 2025 safe-mode entry, consistent with
NASA's August 2026 report that science observations remained suspended.
These pointing logs provide no 2026 event flux bound. The historical
NuSTAR event files are analysed separately below.
[NuSTAR archive](https://heasarc.gsfc.nasa.gov/w3browse/all/numaster.html) ·
[XRISM archive](https://heasarc.gsfc.nasa.gov/docs/xrism/archive/) ·
[IXPE archive](https://heasarc.gsfc.nasa.gov/w3browse/all/ixmaster.html) ·
[NICER operations](https://heasarc.gsfc.nasa.gov/docs/nicer/) ·
[Queried mission records](../results/jwst_cross_detector/module_b_001_nustar_history.json).

##### October Swift Burst Alert Telescope coverage

The HEASARC BAT instrument log returned 115 records from half an hour
before the first to half an hour after the last October F200W or F150W
integration. Three survey pointings within 70° had detector-plane
histograms. We converted their FITS good-time intervals from TT to UTC
and compared them with the individual NIRCam integrations. Two snapshots
overlap F150W for **1,265.3 s** in total. None overlaps the October F200W
integrations. The November search returned zero BAT records. NASA ended
Swift operations on 20 October, before the 24 November fade visit.
[Swift operations announcement](https://science.nasa.gov/blogs/swift/2026/10/23/nasas-swift-mission-ends-ahead-of-re-entry/).

| Swift observation | BAT good time on 10 October 2026 (UTC) | BAT exposure (s) | Overlap with JWST F150W (s) | Minimum Earth-limb clearance |
| --- | --- | ---: | ---: | ---: |
| 00035004004 | 00:13:41–00:24:58 | 677 | 0 | 60.0° |
| 00074542030 | 01:30:05–01:44:58 | 893 | 893.0 | 23.3° |
| 00035004004 | 01:48:35–01:55:58 | 443 | 372.3 | 61.8° |

Using the one-second spacecraft position, pointing and roll samples,
the JADES position lies between the BAT team's approximate 5% and 50%
coding contours throughout all three intervals. The target clears the
Earth limb throughout, using an equatorial-radius sphere with a 5 km
atmospheric margin. The 16–49 keV figure sums the recorded detector
counts by pixel over each full BAT snapshot.
[NASA proposal coding contours](https://swift.gsfc.nasa.gov/proposals/bat_cal/index.html) ·
[BAT Earth-occultation parameters](https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/batoccultmap.html) ·
[Timing, spacecraft geometry and FITS receipts](../results/jwst_cross_detector/module_b_001_swift_bat_coverage.json).

![Observed Swift BAT detector-plane count rates at 16–49 keV in the three October snapshots, with the overlap with JWST marked above each image.](../figures/jwst_cross_detector/module_b_001_swift_bat_coverage.png)

All three native histograms in observation 00074542030 contain
South Atlantic Anomaly samples. The spacecraft filter file marks 697 of
893 seconds inside the anomaly, so we excluded those histograms.
The 677- and 443-second snapshots in
observation 00035004004 contain zero such samples. Their flight maps
have 15,883 and 15,852 enabled detectors. Both fall below the standard
BAT survey threshold of 22,000, so this targeted reduction estimates
its own sensitivity from the reconstructed snapshots.
[BAT survey screening defaults](https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/batsurvey-gti.html) ·
[Native histogram quality checks](../results/jwst_cross_detector/module_b_001_swift_bat_coverage.json).

HEASoft 6.37.1 reconstructed both remaining snapshots using the BAT
CALDB flux aperture, attitude solution, detector enable and bad-pixel
maps, hot-pixel screening, and a fitted detector-plane background.
We fit the BAT point-spread function at the fixed JWST position with
the CALDB distortion correction. We also processed the 143-second
histogram from 01:53:35 to 01:55:58 UTC, which lies wholly inside a
F150W integration. That histogram contributes to the 443-second image.
Partial coding at JADES 103607 was 16.9–18.7%. The Crab was recovered
at 11.1σ, 10.3σ and 8.5σ, respectively.
[BAT calibration and distortion](https://swift.gsfc.nasa.gov/caldb/docs/bat/SWIFT-BAT-CALDB-CENTROID-v2.pdf) ·
[BAT fitted source extraction](https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/help/batcelldetect.html).

| Start on 10 October (UTC) | BAT exposure (s) | F150W overlap (s) | Signed rate ± 1σ | Nominal 3σ upper rate |
| --- | ---: | ---: | ---: | ---: |
| 00:13:41 | 677 | 0 | (−1.14 ± 2.76) × 10⁻³ | 8.29 × 10⁻³ |
| 01:48:35 | 443 | 372.3 | (+0.56 ± 3.28) × 10⁻³ | 1.04 × 10⁻² |
| 01:53:35 | 143 | 143.0 | (−0.62 ± 4.28) × 10⁻³ | 1.28 × 10⁻² |

Rates are mask-weighted counts per second per fully illuminated
detector for an equivalent on-axis source. The uncertainty starts
with the larger of the formal fit error and local background
scatter. We multiply that uncertainty by the RMS of the normalized
residuals at 18–19 nearby control positions of similar coding when
the RMS exceeds one. The nominal upper rate is three times the
resulting uncertainty plus the positive part of the signed rate.
These measurements show no significant hard X-ray source at the
JWST position in the sampled intervals. An energy-flux conversion
would require a spectral assumption and a BAT response.
[BAT count-rate definition](https://swift.gsfc.nasa.gov/analysis/threads/batfluxunitsthread.html) ·
[Fit results, control positions, calibration and commands](../results/jwst_cross_detector/module_b_001_swift_bat_imaging.json).

![Swift BAT 16–49 keV sky significance around JADES 103607 from the two October snapshots and the native histogram entirely inside F150W. The circle marks the JWST position.](../figures/jwst_cross_detector/module_b_001_swift_bat_imaging.png)

**Gemini through CADC.** No public Gemini footprint in the CADC
collection covers the position from 1 October through 30 November 2026.
The separate center query returns zero records within 10 arcminutes.
An archive-ingestion control returns other Gemini observations through
4 December. The footprint query for 15 September through 26 December
2002 also returns zero. Its separate center query timed out and has
unknown results. These checks record the state of the CADC public
metadata and give no flux limit at the target.
[CADC Gemini collection](https://www4.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/gemini/) ·
[TAP queries and receipts](../results/jwst_cross_detector/module_b_001_gemini_cadc_coverage.json).

**SPHEREx.** The refreshed public archive query on 11 December
2026 returned two covering spectral planes from 1 September to
10 December, both from the 4 September visit. The search yielded
no coverage of the October–November event. We verified FITS headers of public Quick
Release 3 images observed on 8 and 22 October at other
coordinates. Those products establish that some October imaging
was already public. SPHEREx contributes a historical infrared
baseline at the target.
[Target footprint query and cutout receipts](../results/jwst_cross_detector/module_b_001_spherex_products.json) ·
[11 December target query](../results/jwst_cross_detector/module_b_001_optical_nir_20261211.json).

**MAXI/GSC.** We retrieved public per-scan light curves and count
images from two 48-hour extractions bracketing the JWST visits.
Each uses a 1.5° source aperture and a 1.6°–3.0° background annulus.
The requests use MJD 61322–61324 and 61368–61370 at
ICRS (53.18866983°, −27.81253940°), with the one-scan setting,
GSC bands 2–6 and 6–20 keV, and the default detector screening.
The archive returns four October scans and 21 November scans.
The FITS and ASCII rates agree to the precision of the ASCII
files. We reproduced the reported scan times from the raw
detector time columns and compared them with the calibrated
NIRCam FITS exposure starts and ends.

On **10 October 2026 at 01:17:19–01:20:24 UTC**, one scan falls
entirely within a NIRCam integration during the bright visit.
Its signed photon rates are **−0.0842 ± 0.0452** in 2–6 keV
and **+0.0070 ± 0.0584** in 6–20 keV, in photons cm⁻² s⁻¹.
The nominal one-sided 3σ levels are **0.136** and **0.182**
photons cm⁻² s⁻¹, respectively. Two scans overlap the November
follow-up, by 244 and 157 seconds of wall time. Their
inverse-variance means are **+0.0100 ± 0.0167** and
**+0.0170 ± 0.0203** photons cm⁻² s⁻¹.

The upper levels add three statistical standard errors to the
greater of zero and the signed rate. The strongest positive
single-scan value in either band or window is 2.03 times its
reported error. The X-ray scans bound bright emission within
their sampled intervals. Fainter emission and emission between
scans remain unconstrained, and the aperture blends the target
with other positions across the field.

This research has made use of MAXI data provided by RIKEN,
JAXA and the MAXI team.
[MAXI mission paper](https://doi.org/10.1093/pasj/61.5.999) ·
[MAXI on-demand method](https://maxi.riken.jp/mxondem/readme) ·
[October extraction](https://maxi.riken.jp/mxondem/api/results/20261127092354_q0acckfu2rm08l1r/index.html) ·
[November extraction](https://maxi.riken.jp/mxondem/api/results/20261127092373_g90xwlullvjbdll2/index.html) ·
[Per-scan rates, integration overlaps and archive receipts](../results/jwst_cross_detector/module_b_001_maxi_2026.json).

![Observed MAXI count images and per-scan photometry with uncertainties. The shaded intervals mark the individual JWST integrations.](../figures/jwst_cross_detector/module_b_001_maxi_2026.png)

**Fermi LAT.** Public Pass 8 SOURCE photons and spacecraft records
cover both JWST visits. We select reconstructed 1–100 GeV events
within 1° of the target, with event zenith angles at most 90°.
We intersect the photon good-time intervals with nominal LAT science
configuration and valid spacecraft records. The target must be within
60° of the instrument axis and 89° of the local zenith so the entire
1° aperture clears the zenith cut. The October and November selections
leave 21 and 29 accepted photons in the surrounding 8° field,
respectively. All are outside the target aperture.

| Window (UTC) | Qualified target livetime (s) | Photons in aperture | 95% upper photon flux (cm⁻² s⁻¹) |
| --- | ---: | ---: | ---: |
| 8–11 October | 62,099 | 0 | 1.01 × 10⁻⁸ |
| 9–10 October | 31,044 | 0 | 2.04 × 10⁻⁸ |
| October F200W and F150W integrations only | 1,528 | 0 | 4.04 × 10⁻⁷ |
| 23–26 November | 54,296 | 0 | 1.16 × 10⁻⁸ |
| 24 November | 13,958 | 0 | 4.51 × 10⁻⁸ |
| November F200W and F150W integrations only | 2,365 | 0 | 2.66 × 10⁻⁷ |

The exact overlaps use the starts and ends in the individual NIRCam
FITS headers. The limits assign all accepted counts to the source and
use the one-sided 95% Poisson bound of 2.996 counts for zero events.
We integrate the P8R3_SOURCE_V3 front and back effective areas,
livetime-efficiency factors and aperture containment across each
interval and assume constant emission with a photon index of 2.
A photon index of 2.5 increases the limits by about 3.7%.
The calculation averages the azimuthal response and omits energy
dispersion and systematic calibration uncertainties. Extending the
incidence cut to 78° retains a 1.62 GeV photon 0.62° from the target,
at 12:16:42 UTC on 24 November. Its incidence angle was 77.04°.
It arrived about six hours before the first November F200W exposure.
The wider selection gives a 24 November upper bound of
5.77 × 10⁻⁸ photons cm⁻² s⁻¹ and still yields zero photons during
the exact NIRCam integrations in both months. This one event supplies
no positional association with the JWST source.

The resulting limits constrain GeV emission during sampled times.
Independent confirmation of the infrared event remains open.
[NASA Fermi LAT data selection](https://fermi.gsfc.nasa.gov/ssc/data/analysis/scitools/lat_data_selection.html) ·
[LAT response functions](https://fermi.gsfc.nasa.gov/ssc/data/analysis/lat_irfs/irf_overview.html) ·
[Photon, spacecraft and calibration receipts](../results/jwst_cross_detector/module_b_001_fermi_products.json) ·
[Event selections and exposure integrals](../results/jwst_cross_detector/module_b_001_fermi.json).

![Observed Fermi LAT photon positions and qualified daily livetime around both JWST visits. The hollow marker shows the additional off-axis event from the wider incidence check.](../figures/jwst_cross_detector/module_b_001_fermi.png)

**Einstein Probe.** The public ESA archive returned 60,027 FXT
product rows through 14 August 2026. Eleven FXT observation IDs
have published centers within 3° of the target, including one
1.48° away on 3 December 2024. No public footprint covers
the target. The public WXT product table returned zero rows
and this archive check leaves WXT survey exposure during the
JWST event unknown.
[Einstein Probe release description](https://ep.bao.ac.cn/ep/cms/article/view?id=196) ·
[ESA archive queries and footprints](../results/jwst_cross_detector/module_b_001_einstein_probe_coverage.json).

**ASKAP radio coverage.** The public CASDA footprint query returned
164 products intersecting a 1.08-arcsec-radius circle around the target
between 1 October and 1 December 2026. Four released restored Stokes I
images contain the exact target coordinate and trace three observing
blocks.

| UTC date | ASKAP block | Reference frequency | Restored image resolution |
| --- | --- | ---: | ---: |
| 21 October 2026 | VAST 89499 | 887.5 MHz | 16.4 arcsec |
| 24 October 2026 | VAST 89554 | 887.5 MHz | 12.4 arcsec |
| 14 November 2026 | Rubin deep drilling 90007 | 943.5 MHz | 11.9 and 8.5 arcsec |

The first block began 11.69 days after the last October JWST
integration. The last block ended 10.04 days before the November
visit. The two November images use the same observations. The four
authenticated DataLink endpoints returned HTTP 401 without a
CASDA sign-in. The survey portal displayed its launch page, leaving
the target radio flux and image sensitivity unmeasured for these scans.
[ASKAP monitoring programme](https://arxiv.org/abs/2610.13011) ·
[VAST survey and data access](https://vast-survey.org/Survey/) ·
[Product footprints, timing and access results](../results/jwst_cross_detector/module_b_001_askap.json).

The programme's initial public source catalogue contains nine
ECDFS epochs from 19 April to 13 September 2026. The nearest
catalogued radio source is 66.04 arcsec from the JWST coordinate.
The field-wide median image noise spans 47–60 µJy/beam. The pipeline
catalogue stores light curves for detected sources, so the positional
search supplies no forced flux or local sensitivity for this target.
[Initial ASKAP monitoring release](https://doi.org/10.5281/zenodo.23224747).

The public RACS-low DR1 FITS cutouts provide a longer-term radio
baseline at 887.5 MHz with 25-arcsec resolution. Fits to the restoring
beam with a local planar background give −52 ± 356, −49 ± 360 and
−46 ± 363 µJy. Each fit uses 239 control positions selected to avoid
nearby W-CDFS catalogue components. The 90% recovery amplitudes
for a unit-peak beam-shaped source on the measured control residuals
are 2.20–2.24 mJy. The three aligned cutouts have pairwise pixel
correlation exceeding 0.99996 and provide one historical test. Their
headers supply a processing date in 2020 with the local observing
times unspecified. The beam blends the transient position with
JADES 103483, 1.56 arcseconds away.
[RACS-low data release](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/racs/) ·
[RACS DR1 source catalogue](https://doi.org/10.1017/pasa.2021.47).

ASKAP is operated by CSIRO at Inyarrimanha Ilgari Bundara, the Murchison
Radio-astronomy Observatory. We acknowledge the Wajarri Yamaji People
as the Traditional Owners and native title holders of the observatory
site. This work uses CASDA data and CADC cutouts.

![Observed ASKAP RACS-low Stokes I cutouts with fixed-position fluxes and control scatter. The cross marks the JWST position and the circle shows the restoring beam.](../figures/jwst_cross_detector/module_b_001_askap.png)

**ATCA radio archive and ATLAS source catalogues.** The legacy ATOA
metadata list 12 programmes with a nominal pointing centre within
3.3 arcmin of the JWST coordinate. The earliest is C1035 on
23 January 2003. The closest is 20.08 arcsec away in C3171, which
has 88 distinct raw files returned by this cone search between
23 November 2017 and 8 January 2023. C3171 was designed to image
the extended Chandra Deep Field South at 8.5 GHz. File date ranges
describe the raw sessions. Calibrated target exposure and sensitivity
still need to be measured.
[ATOA archive](https://atoa.atnf.csiro.au/) ·
[Huynh et al. on the 8.5 GHz programme](https://arxiv.org/html/1911.12967).

The ATLAS 1.4 and 5.5 GHz catalogues have no listed component within
65 arcsec of the transient. Their nearest components lie 65.14 and
65.24 arcsec from the JWST coordinate, and 0.64 arcsec from each
other. Their respective peak intensities are 115 and 44 µJy/beam
and their catalogue local RMS values are 18 and 8.4 µJy/beam. The
positional agreement is consistent with one separate field source.
The nearest ASKAP monitoring catalogue source (100812) falls
1.15 and 0.80 arcsec from these respective ATCA components.
The RMS values describe that source's vicinity. The catalogue
search gives no sensitivity limit at the transient position.
[ATLAS 1.4 GHz DR3](https://arxiv.org/abs/1508.03150) ·
[ATLAS 5.5 GHz DR2](https://academic.oup.com/mnras/article/454/1/952/1140803).

Both public ATCA metadata tables returned zero products across the
sky for the October–November 2026 window. Their most recent listed
ATCA starts were 15 August 2025 in ATOA and 15 April 2026 in CASDA
at query time. CSIRO directs searches for newer ATCA data to CASDA.
The archive date gap leaves October–November ATCA observing coverage
unresolved.
[CSIRO archive migration update](https://www.csiro.au/en/Newsletters/ATNF/2026-Dec) ·
[Queries, checksums and catalogue positions](../results/jwst_cross_detector/module_b_001_atca.json).

**Blanco/DECam.** The 26 November NOIRLab query screened 374 individual
calibrated-detector footprints from 1 October through 26 November
2026. The four corners in each public metadata record were ordered
around the detector perimeter before testing whether the footprint
contains the transient position. Seventy-four distinct exposures
cover that position geometrically on nine nights. The dates include
28 and 29 October and five nights from 6 to 17 November, between the
two JWST visits. Eleven exposures are from 25 November, one day
after the JWST fade was measured. No exposure found in this search
coincides with the 9–10 October JWST bright visit.

The archive lists future release dates from 23 March to 17 May
2028 for all 74 images. The recorded exposure-level depth reaches
24.4 mag in the deepest image with a published value. The depth
at the transient position and the presence of an optical excess
remain unmeasured. The dated detector footprints establish
independent observing opportunities during the interval.

The 11 December refresh screened 552 chip records from 1 October
through 10 December. It recovered all 74 earlier exposures and
found 34 additional geometric hits on 26, 27 and 30 November and
6 December. All **108 exposures across 13 UTC dates** have scheduled
release dates from 23 March through 28 May 2028. The refresh still
shows no exposure covering the 9–10 October JWST bright visit.
These metadata establish the coverage and public release schedule.
[NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/) ·
[Original 26 November inventory](../results/jwst_cross_detector/module_b_001_decam_2026_coverage.json) ·
[11 December detector footprints and release dates](../results/jwst_cross_detector/module_b_001_optical_nir_20261211.json).

**Las Cumbres Observatory.** A public r′ exposure from the
1-m telescope at Sutherland covers the source on **11 November
2026 at 22:16:50 UTC**, 33.0 days after the first October JWST
exposure and 12.8 days before the first November follow-up
exposure. The 9.998-second image yields **10.66 ± 11.94 µJy**
at the fixed position. The five-scatter point-source
sensitivity is **59.72 µJy**, or **r′ ≈ 19.46 AB**. The
95% recovery amplitude from local controls is **r′ ≈ 19.19 AB**.
The image constrains a bright optical counterpart on
11 November. A counterpart anywhere near the observed
near-infrared flux would require much deeper optical data.
A public level-91 footprint query on 10 December UTC with
an upper date bound of 12 December returned only this frame.
[Public frame 99547796](https://archive-api.lco.global/frames/99547796/) ·
[December archive query receipt](../results/jwst_cross_detector/module_b_001_lco_20261211_coverage.json) ·
[Observed pixels and uncertainties](../figures/jwst_cross_detector/module_b_001_lco_r_history.png).

**ESO.** The 2026 date and position search returned 130 raw
science-programme records with pointing centers in the search
rectangle. The archive stores these regions as pointing centers.
No raw or reduced entry intersected the target in the published
geometry search. To test the closest relevant VLT programme
directly, we examined the individual KMOS arm coordinates in all
nine headers from 14 November, including six object exposures
and three sky exposures. The closest sky arm was **35.29″**
away. The closest object arm was **102.30″** away. Each nominal
IFU spans only **2.8″ × 2.8″**. These observations provide no
spectrum at the transient position.
[ESO TAP access](https://www.eso.org/cms/eso-data/programmatic-access.html) ·
[KMOS IFU geometry](https://www.eso.org/sci/facilities/paranal/instruments/kmos.html) ·
[Archived headers and arm positions](../results/jwst_cross_detector/module_b_001_kmos_2026.json).

**ALMA.** No published ALMA footprint intersects the transient
position between 1 October and 26 November 2026. A wider
pointing-center search found 64 proprietary spectral-window
records from seven observing datasets. The nearest center was
122.04″ away. These records establish nearby activity in the
field and give no contemporaneous flux constraint at the target.
[Time-window and pointing-center queries](../results/jwst_cross_detector/module_b_001_alma_inventory.json).

**NRAO VLA.** The archive query returned no EVLA scans starting
from 1 October through 26 November 2026 with pointing centers
within 24′ of the transient. The nearest-in-time VLASS image
we measured was taken on 31 January 2026. The center search
does not test wider primary beams from pointings outside the
search radius. The checked VLA data provide no flux measurement
during the October or November JWST visits.
[NRAO scripted archive access](https://science.nrao.edu/facilities/vla/archive/scripted-access-to-the-nrao-archive) ·
[NRAO query and CADC image inventory](../results/jwst_cross_detector/module_b_001_vla_inventory.json).

**Vera C. Rubin Observatory.** The public Fink difference-alert
search returns zero objects within 5 arcsec for the same
October–November date window. Four objects appear within
120 arcsec. The closest reported position is 26.22 arcsec away
and first alerted on 30 October. These records demonstrate
alert activity in the surrounding field. Target pixel coverage,
local sensitivity and forced photometry remain unknown from
this query. The TAP Prompt Products Database was released on
30 November 2026 through the Rubin Science Platform. Rubin's
access policy distinguishes the public database contents from
the platform access and proprietary visit images.
[Rubin public alert products](https://prompt-products.lsst.io/products/alerts/index.html) ·
[Rubin prompt-product release and access](https://prompt-products.lsst.io/access/index.html) ·
[Rubin release announcement](https://rubinobservatory.org/for-scientists/data-products/recent-data-releases) ·
[Fink position and time search](https://doc.lsst.fink-broker.org/services/api/conesearch/) ·
[Target and surrounding-field alert receipts](../results/jwst_cross_detector/module_b_001_rubin_2026_alerts.json).

The public LINCC HATS mirror of the 30 November Prompt
Products Database snapshot contains 44 catalogued objects within
120″, with none within 5″ of the JWST position. Searching both
the product coordinates and the nested light curves yields no
detection or forced measurement within 5″. From 1 October
through 29 November, the surrounding 120″ contains 11
non-withdrawn detections and 62 forced measurements across 26
forced-photometry visits. The closest detection in that interval is
26.22″ away on 30 October. The closest forced measurement
is 35.83″ away. Rubin reports those fluxes at the coordinates
of its own sources.

We checked seven available Fink science stamps from the 11
surrounding detections, plus the difference stamp of the closest
alert. Four science-stamp requests returned an empty response.
All checked stamps are 30 × 30 pixels, with a projected corner
radius below 4.4″. Their reference coordinates and pixel scales
place them well away from the transient. The snapshot and
stamps leave the optical flux at the JWST position unmeasured.
[LINCC HATS snapshot](https://data.lsdb.io/hats/rubin_ppdb/) ·
[Rubin forced-photometry definitions](https://sdm-schemas.lsst.io/ppdb.html) ·
[Fink alert-stamp API](https://doc.lsst.fink-broker.org/services/api/imagesearch/) ·
[Snapshot query, light curves and coverage checks](../results/jwst_cross_detector/module_b_001_rubin_ppdb.json).

![Rubin catalogue positions and measured difference-image photometry around the JWST transient, with error bars](../figures/jwst_cross_detector/module_b_001_rubin_ppdb.png)

![Observed science and difference-image stamps for the nearest Rubin alert, 26.22 arcseconds from the JWST source](../figures/jwst_cross_detector/module_b_001_rubin_ppdb_nearest_alert.png)

**Zwicky Transient Facility.** The IRSA archive returns 1,026 released
quadrants from distinct exposures covering the position between
2 September 2018 and 25 September 2026. The public search returns
zero results during the October–November 2026 event window, even
when expanded to a quarter-degree box. It also returns zero images
covering the position from 5 through 7 August 2024. The deepest
unflagged historical image metadata give limiting magnitudes of
20.98 in g and 20.83 in r. The Fink ZTF broker returns zero objects
within 5 arcsec in its full history and zero first detections within
120 arcsec during the 2026 event window. These are public archive
and alert results as of 27 November 2026. Target photometry and
coverage from images pending release remain unmeasured.
[IRSA ZTF image-search documentation](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html) ·
[ZTF public release schedule](https://www.ztf.caltech.edu/ztf-public-releases.html) ·
[Fink ZTF cone-search documentation](https://doc.ztf.fink-broker.org/services/search/conesearch/) ·
[Footprint and broker query receipts](../results/jwst_cross_detector/module_b_001_ztf_coverage.json).

The 14 December UTC refresh of IRSA's rolling image release found
12 public exposures covering the position from 1 to 9 October,
with no later covering images yet public in the October–November
event window. The closest exposure is a 30-second Palomar i-band
image that started at **09:13:14 UTC on 9 October**, about **13.25 hours**
before the first bright JWST integration, measured from the end of
the ZTF exposure. The product became public on 8 December.
[IRSA image and cutout API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html) ·
[Exposure timestamp definitions](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_extended_cautionary_notes.pdf) ·
[Refreshed queries, FITS receipts and signed fluxes](../results/jwst_cross_detector/module_b_001_ztf_october.json).

The closest image gives **−0.97 ± 6.05 µJy** for the Moffat
profile and **−0.34 ± 4.63 µJy** for the Gaussian profile. Both fits
use the archived bad-pixel mask and a local sky plane. The error
bars are the scaled median absolute deviation of fits at 81 nearby
blank positions. At the five-scatter detection threshold, 90% of
those positions recover simulated optical point sources with flux
densities of **30–39 µJy** (approximately **i = 20.2–19.9 AB**),
depending on the injected and fitted profiles. This empirical
sensitivity assumes the header seeing and zero colour term. It
constrains bright optical emission at that earlier time. The
simultaneous optical flux during the JWST integrations remains
unmeasured.
[ZTF mask and photometric calibration](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf).

![Observed Palomar ZTF i-band pixels around JADES 103607 and signed g, r and i photometry preceding the first bright JWST integration](../figures/jwst_cross_detector/module_b_001_ztf_october.png)

The **3 October** images show positive fitted flux in all three
filters. In the Moffat fits the signed fluxes are **+9.1 ± 9.4 µJy**
in g, **+13.3 ± 6.6 µJy** in r and **+20.1 ± 9.4 µJy** in i.
The exposures span about two hours. We summed each night's
standardized fluxes and divided by the square root of the number
of exposures. The 3 October score is **2.95** with Moffat profiles
and **2.81** with Gaussian profiles. Both score maps peak at the
JWST coordinate on a 0.5″ grid within 3″.

Across the three nights with multiple filters, one of the 74
common control positions reaches a nightly maximum as high as the
target's, for either profile. The common control positions agree
across exposures to within 0.064″. The same pixels inform both
profile fits. The controls sample local systematics and the
comparison was performed after inspecting the photometry, so
the rank is descriptive. The 3 October excess is a weak optical
lead whose association with the later infrared brightening remains
unverified. [Joint scores and positional raster](../results/jwst_cross_detector/module_b_001_ztf_october.json).

![Observed ZTF g, r and i images on 3 October with the joint point-source score near the JWST coordinate](../figures/jwst_cross_detector/module_b_001_ztf_october_joint.png)

The 3 October excess stays positive after subtracting the
same-band mean of the other available October images. The Moffat
differences are **+17.1 ± 10.8 µJy** in g, **+17.4 ± 7.6 µJy** in r
and **+21.2 ± 10.0 µJy** in i. The reference uses two exposures each
in g and r and five in i. Each comparison uses at least 77 matching
blank apertures. The deepest historical image used here, the
Hubble ACS F606W mosaic, contains about **0.09 µJy** of integrated
light in a 3″ aperture around the JWST position. The five historical
Hubble Legacy Fields sources inside that aperture sum to **0.38 µJy**
in F814W. Those broad-band measurements make a bright persistent
blend unlikely. The passbands differ from ZTF and the Hubble data
do not measure the flux on 3 October.
[Hubble Legacy Field photometric catalogue](https://doi.org/10.3847/1538-4365/ab3853) ·
[Hubble Legacy Fields mosaics](https://archive.stsci.edu/prepds/hlf/) ·
[Same-band ZTF comparisons and historical Hubble fluxes](../results/jwst_cross_detector/module_b_001_ztf_october3_checks.json).

The sector 108 TESS cutout contains good nominal 200-second
cadences overlapping all three ZTF exposures. We fitted the
archived pixel-response function on 37 usable cadences with
midpoints inside **09:31:16–11:34:15 UTC**. The window yields
**+0.34 ± 0.78 e⁻/s** with a spatial background and **+0.56 ± 0.95
e⁻/s** with independent column offsets to absorb detector
striping. Twenty comparison days in the same sector set the
empirical scatter. The compact-source 90% recovery amplitudes
for a five-scatter threshold are **4.83–5.81 e⁻/s**
(approximately **T = 18.73–18.53**). These amplitudes assume
extra light sustained through the window. The TESS data constrain
a substantially brighter, sustained event in the TESS band.
They leave a signal of the scale measured by ZTF unresolved.
[TESS sector 108 and cadence](https://tess.mit.edu/observations/sector-108/) ·
[TESS pixel response, timing and comparison windows](../results/jwst_cross_detector/module_b_001_ztf_october3_checks.json).

![Historical Hubble F606W pixels, contemporaneous TESS residual, and ZTF fluxes on 3 October 2026](../figures/jwst_cross_detector/module_b_001_ztf_october3_checks.png)

##### Native ZTF detector and asteroid checks for 3 October

The three October images used field 252, CCD 2, quadrant 3.
WCS solutions from the full calibrated quadrants put the same
JWST sky coordinate at detector positions separated by **16.08 pixels**
between g and r, **11.17 pixels** between g and i, and **5.36 pixels**
between r and i. The separations exceed the 2.35–2.98-pixel seeing
FWHM. The nearest pixel at each position has a zero archive mask
word. This geometry disfavors one fixed suspect pixel causing
all three fitted excesses. Broader calibration errors and random
sky fluctuations remain possible.

At the three exposure midpoints, JPL's two-pass ephemeris
calculation from Palomar (MPC code I41) returned **zero catalogued
asteroids** with predicted visual magnitude V ≤ 22 in a box
extending 0.025° from the target along each coordinate. The search
used the nearest UTC second. Its scope is limited to catalogued
asteroids with usable magnitude predictions. [JPL Small-Body Identification API](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html).

The historical IRSA inventory contains **1,027 quadrant exposures**
from 2 September 2018 to 30 September 2026. Of the **786** entries
with zero quadrant quality flags, only **four** are in i band.
The 541 zero-flag exposures on the same field, CCD and quadrant
include only three in i. Across all quadrants, no UTC date has
good exposures in all three bands. The archive contains no same-day
historical triplet comparable to the 3 October sequence. This
inventory measures sampling. The comparison of local control
positions and other October nights above tests the observed
three-band fluctuation.
[Native FITS, JPL ephemeris and IRSA query receipts](../results/jwst_cross_detector/module_b_001_ztf_detector.json).

![Observed ZTF quadrant pixels in g, r and i with the JWST sky coordinate mapped into each exposure](../figures/jwst_cross_detector/module_b_001_ztf_detector.png)

##### First public ZTF images after the bright JWST visit

The 17 December 2026 UTC archive refresh returned four additional
science quadrants at the target. They were recorded in i on
16 October and in g, r and i on 18 October. All use field 252,
CCD 2, quadrant 3. The data became public on 15 and 17 December.
We fitted the same fixed-position Gaussian and Moffat profiles as
in the earlier ZTF analysis and measured the scatter at nearby
blank-sky positions. Each measurement uses its own science image
and quality mask. [ZTF release schedule](https://www.ztf.caltech.edu/ztf-public-releases.html).

| UTC observation | Band | Signed Moffat flux (µJy) | 90% recovery at five scatter (µJy) |
| --- | --- | ---: | ---: |
| 16 Oct 08:30 | i | +13.43 ± 14.49 | 71.88–93.43 |
| 18 Oct 08:31 | g | −5.59 ± 5.51 | 25.81–33.55 |
| 18 Oct 10:03 | r | +2.54 ± 6.71 | 33.73–43.64 |
| 18 Oct 10:35 | i | +1.38 ± 8.14 | 38.26–49.25 |

The first image begins 6.263 days after the last bright JWST
exposure. All four measurements fall within 1.1 local scatter
of zero. The expanded multi-band comparison uses 74 matched sky
controls, with a maximum control registration drift of 0.071″.
The 18 October score is −0.27 in the Moffat fits. The earlier
3 October score remains 2.95, with one control reaching at least
that score across the four tested multi-band nights. The optical
lead remains tentative. The new images constrain brighter optical
emission on 16 and 18 October. The bright JWST epoch itself
remains without an independent optical measurement at this depth.
The paired SPHEREx public footprint query, archived on 18 December
UTC, yielded zero covering
products in October–November. [Archive receipts, fluxes
and empirical recovery levels](../results/jwst_cross_detector/module_b_001_ztf_post_bright.json).

![Observed ZTF g, r and i optical images and signed fluxes before and after the bright JWST visit](../figures/jwst_cross_detector/module_b_001_ztf_post_bright.png)

##### Additional ZTF imaging on 19 and 20 October

The 20 December 2026 UTC snapshot contains 20 released science
quadrants, including four new images from 19 and 20 October. All
four use field 252, CCD 2, quadrant 3 and have zero quadrant
quality flags. The fixed-position measurements are

| UTC observation | Band | Signed Moffat flux (µJy) | 90% recovery at five scatter (µJy) |
| --- | --- | ---: | ---: |
| 19 Oct 08:31 | r | +2.26 ± 3.19 | 15.09–19.12 |
| 19 Oct 10:04 | g | +0.12 ± 4.22 | 19.96–25.81 |
| 19 Oct 11:07 | i | +10.23 ± 6.49 | 31.95–40.42 |
| 20 Oct 08:33 | i | +9.90 ± 5.50 | 26.21–33.08 |

These are now observations 9.26–10.27 days after the last bright
JWST exposure. The 19 October multi-band score is 1.34 with the
Moffat profiles and 1.58 with Gaussian profiles. Across five
multi-band nights, the highest target statistic remains the
3 October lead. One of 73 matched controls reaches that statistic
or higher.

I also compared the six i-band images before the JWST bright
visit with all four i-band images measured afterwards. The
inverse-local-scatter-squared averages use the same 74 sky
controls. Their maximum registration drift is 0.058″. The table
reports the larger of the empirical control scatter and the
diagonal propagated uncertainty in each contrast.

| Profile | Before bright visit (µJy) | After bright visit (µJy) | After − before (µJy) |
| --- | ---: | ---: | ---: |
| Gaussian | −0.46 ± 2.35 | +5.12 ± 2.77 | +5.32 ± 3.61 |
| Moffat | +0.35 ± 3.15 | +7.47 ± 3.61 | +7.25 ± 4.79 |

The Moffat post-visit average is greater than all 74 sampled
control averages, and the Gaussian average is exceeded by or
equal to two. The before-to-after change is within 1.6 times
the reported uncertainty for both profiles. The
rank of the post-visit mean is a descriptive result for the
tested positions and choices. The positive i-band average is
of interest, with sensitivity to the assumed PSF and no secure
optical association with the JWST event. These averages describe
the sampled dates. The much fainter F200W excess is in a
different passband. [Released image receipts and local control
comparisons](../results/jwst_cross_detector/module_b_001_ztf_october19_20.json).

![Observed ZTF 19 and 20 October images and optical photometry including both newly released and earlier exposures](../figures/jwst_cross_detector/module_b_001_ztf_october19_20.png)

**TESS.** We extracted full-frame pixels at the fixed JWST position
from all six sectors returned by the public MAST TESSCut service
on 27 November 2026. The six sectors span October–November 2018,
October–November 2020, and June–October 2026. In total 46,617 of
50,360 cadences passed the quality and finite-pixel checks. Sector
108 ended on 4 October at 20:23 UTC, 122.12 hours before the first
October JWST exposure. TESS-point predicts that sectors 109–111
miss the position. The public TESS images therefore test for a
precursor and earlier optical activity. The JWST bright and fading
visits have no contemporaneous TESS measurement in these data.
[MAST TESSCut](https://mast.stsci.edu/tesscut/docs/getting_started.html) ·
[NASA TESS-point](https://heasarc.gsfc.nasa.gov/wsgi-scripts/TESS/TESS-point_Web_Tool/TESS-point_Web_Tool/wtv_v2.0.py/) ·
[TESS Year 9 observing calendar](https://tess.mit.edu/tess-year-9-observations/) ·
[Cutout and geometry receipts](../results/jwst_cross_detector/module_b_001_tess_inventory.json).

We fitted the calibrated TESS point response at the target and
eight control positions four pixels apart, with a local background
and reference scene model. Each difference used a reference that
excluded the same UTC day. Hourly and daily means used a minimum
cadence completeness of 60%. Error bars include inflation from
the measured residual scatter at each position and timescale.
Matched-profile trials on local control residuals give the
incremental signal needed to cross a score of five in 90% of trials
at the target noise scale. In sector 108, these amplitudes are
**7.66 e⁻/s** for one hour and **8.04 e⁻/s** for one day, equivalent
to approximately **T = 18.23** and **T = 18.18**, respectively. The
brightest standardized positive hour in that sector, on 2 October
at 18:00 UTC, was **2.60 ± 0.85 e⁻/s**. These are TESS-band
measurements of extra light within sampled intervals. TESS's
roughly 21″ pixels blend many sources, and its passband differs
from JWST's near-infrared filters.
[TESS FFI and point-response calibration](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview) ·
[TESS magnitude calibration](https://tess.mit.edu/public/tesstransients/pages/readme.html) ·
[Per-sector photometry, cadence counts and sensitivity trials](../results/jwst_cross_detector/module_b_001_tess_history.json).

![Actual TESS field pixels and signed daily photometry with error bars for the six covering sectors](../figures/jwst_cross_detector/module_b_001_tess_history.png)

The strongest hourly residuals in sectors 31, 106 and 107 show
stripes that extend across the cutout. Column means explain
93–97% of the image variance in those three peak-hour residuals.
Allowing an independent background offset per column reduced the
largest hourly target scores in these sectors from 40.74, 45.20
and 17.84 to 2.78, 3.22 and 1.83, respectively. Across 3,421
hourly and 142 daily windows, all target scores of five or greater
coincided with at least one control whose absolute score also
reached five, in both fits. The TESS search yielded no credible
evidence of earlier optical activity at the JWST position.
Day-scale signals that persist into the sector reference,
fainter transients and events in the gaps remain unconstrained.

![TESS difference images during the highest-scoring hour of each sector. The circle marks the transient position. Crosses mark the positions used for control measurements.](../figures/jwst_cross_detector/module_b_001_tess_history_peaks.png)

The timeline summarizes the historical comparison from 1955 onward
and the search for independent evidence during the 2026 event.
The Harvard figure above shows the earlier measured plates.
The DSS row marks five measured photographic exposures on four calendar dates.
The DES z-band measurements, Swift XRT visits, Swift UVOT snapshot,
Euclid H-band visits, ZTF public image dates, TESS cadence days,
Las Cumbres r′ measurements, WISE visit metadata and the measured
26–27 January 2011 WISE frames, the January 2011 MAXI event times
and Fermi LAT exposure, SPHEREx Level 2
measurements, nightly VISTA VIDEO H and VLT HAWK-I Ks images,
NTT SOFI near-infrared imaging, VLT ISAAC nightly images,
VLT VIMOS optical imaging,
VLT MUSE spectra, historical JWST MIRI imaging, dated VLA images and ALMA datasets
extend the earlier baseline. The 1990s NVSS mosaic provides an
earlier radio measurement with an undetermined local observation date.
The ATCA C3171 dates indicate potential coverage from raw file
metadata and have no associated target fluxes.
The NTT SUSI date records measured red optical images.
The individual Spitzer dates come from usable 2006 and February 2011
visit-channel pairs. The March 2016 dates show the input exposures for
one 3.6-micron stack. The Hubble ACS row includes the 2011 visits with
usable optical target apertures.
The October–November 2026 records include ASKAP restored-image footprints, unreleased DECam footprints,
nearby Rubin alerts and forced measurements and off-target HST footprints distinct from the
two measured JWST visits, the overlapping MAXI scans and the 11
November Las Cumbres measurement.
The December JWST MIRI entry marks the one usable post-fade F770W exposure.
[Timeline source and date ledger](../results/jwst_cross_detector/module_b_001_cross_survey_timeline.json).

![Historical and contemporaneous survey records near JADES 103607](../figures/jwst_cross_detector/module_b_001_cross_survey_timeline.png)

### Fading at 53.147252°, −27.790612°

This position measured 8–11 nJy in F200W from 2022 through January 2024.
It reached 47.7 ± 3.7 nJy in October 2025 and remained bright in an
independent GO 7336 visit on 18 October 2025 at 42.7 ± 3.1 nJy. F200W
then measured 43.4 ± 3.4 nJy in November, 38.1 ± 8.3 nJy in December,
and 16.8 ± 6.8 nJy in February 2026. The sequence includes both modules
and three short-wavelength detectors. An independent GO 4549 F356W
image on 30 September 2025 has 37.3 ± 7.4 nJy in the aperture.

The bright-epoch F200W peak is unflagged and follows the dither in all
three native frames. The first F444W brightest pixel carries a jump
flag. The other two exposures have unflagged peaks, and the centroid
of the cleaned light remains within 0.061″ of the search position in
all six frames. The signed aperture results preserve any measurements
affected by missing data as null.
[Native exposure images](../figures/jwst_cross_detector/module_b_002_native.png) ·
[Observed image subtraction](../figures/jwst_cross_detector/module_b_002_mosaics.png) ·
[Photometry and native product receipts](../results/jwst_cross_detector/module_b_vetting.json).

![JWST aperture photometry of the fading source in three filters from 2022 to 2026](../figures/jwst_cross_detector/module_b_002_lightcurve.png)

The fading position is 0.015″ from JADES source 117875. The DAWN JWST
Archive identifies it as GO 8060 NIRSpec target 2510132, 0.025″ from
the search position. It has two PRISM spectra, taken on 28 December
2025 and 13 January 2026. The December grade-2 inspection reports a
redshift of 2.1433 and suggests a Type II supernova. The January
grade-3 inspection reports 2.1411 and labels the source a transient.
This establishes earlier recognition of the fading event. The
photometry independently recovers it. The public APT catalogues also
label source 2510132 `trans` and assign it as a primary target in
three saved plans.
[DAWN NIRSpec release](https://dawn-cph.github.io/dja/spectroscopy/nirspec/) ·
[Prior public spectra and catalogue annotations](../results/jwst_cross_detector/module_b_prior_prism.json).

The public TNS report for **AT 2025aned**, filed 4 December 2026,
is 26.5 milliarcseconds from this fading source. The report independently
recovers the event in public NIRCam mosaics, including programmes
also used here. It is 153.72 arcsec from the JADES 103607 transient.
[AT 2025aned discovery report](https://www.wis-tns.org/object/2025aned) ·
[December registry match](../results/jwst_cross_detector/module_b_001_tns_20261210.json).

![Two prior observed GO 8060 NIRSpec PRISM spectra of the fading source](../figures/jwst_cross_detector/module_b_002_prior_prism.png)

The 17–18 October 2025 GO 7336 archive search adds seven F277W GRISMR
and four GRISMC exposures over the position. Among their first- and
second-order catalogue extractions, the nearest is 7.96″ from the
transient. This test checks extracted coordinates. An exposure-level
sensitivity or trace-overlap model would require a separate reduction.
[GO 7336 programme](https://www.stsci.edu/jwst/science-execution/approved-programs/general-observers/cycle-4-go) ·
[Slitless extraction inventory](../results/jwst_cross_detector/module_b_spectra.json).

## Public transient snapshot

We checked all **213,716** objects in the public Transient Name Server
snapshot dated 23 November 2026 at 00:00 UTC. The 5″ search found no
entries at either Module B lead or at the original fading GOODS-S event.
The respective nearest entries lie 33.75″, 9.87″, and 22.74″ away. The
check establishes the public registry result on that date. GO 8060
observing plans independently establish prior recognition of both
fading events, including source 2510038 at the original position.
[TNS public archive announcement](https://www.wis-tns.org/astronotes/astronote/2026-315) ·
[Catalogue match receipts](../results/jwst_cross_detector/module_b_vetting.json).

The recheck of **215,306** public objects at 00:00 UTC on
10 December 2026 returned zero entries within 5 arcsec of
JADES 103607. The nearest entry remains AT 2022aewg at
33.75 arcsec. Two public reports within nine arcmin were received
after 26 November, including the independently recovered fading
event AT 2025aned. The query checks registry positions and
reporting dates. Confirmation of the October 2026 event by
another observatory remains open.
[December registry snapshot, positions and checksums](../results/jwst_cross_detector/module_b_001_tns_20261210.json).
