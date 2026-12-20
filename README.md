# JWST Cosmic Anomaly Lab | Biswajit Jana’s analysis of JADES 103607

**Biswajit Jana · Independent researcher** · [Research portfolio](https://biswajit1999.github.io/) · [GitHub profile](https://github.com/Biswajit1999)

## Research manuscript · 18 December 2026

**JWST Cosmic Anomaly Lab: Multi-survey spectroscopy, infrared transients,
galaxy evolution and exoplanet searches** is the consolidated research
manuscript by Biswajit Jana, prepared for external scientific review.
It includes actual telescope figures, signed fluxes with error bars,
historical and contemporaneous comparisons, the selection and replication
criteria, and the limitations of the available data.

[Read the manuscript PDF](output/pdf/jwst_cosmic_anomaly_lab.pdf) ·
[Editable LaTeX and figures](output/jwst_cosmic_anomaly_lab_latex_source.zip) ·
[Version 2.0 research release](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/releases/tag/manuscript-v2.0) ·
[Research website](https://biswajit1999.github.io/JWST-Cosmic-Anomaly-Lab/) ·
[Source and build instructions](paper/README.md)

Biswajit Jana measured an October–November 2026 near-infrared
brightening and fade near **JADES 103607 in GOODS-S**, a galaxy
catalogued by the JWST Advanced Deep Extragalactic Survey (JADES).
This repository provides observed James Webb Space Telescope images,
flux measurements with uncertainties, and comparisons with earlier
surveys. It also documents analyses of early galaxy evolution, published
black-hole-star candidates including **GLIMPSE-17775**, and **Kepler**
and **TESS** exoplanet transit candidates.

[Find a target and its citation](#target-and-catalogue-id-index) ·
[Review JADES 103607](reports/jades103607_review_brief.md) ·
[Cite the versioned release](#cite-the-jades-103607-analysis) ·
[Research and attribution record](docs/research_record.md)

## JADES 103607 infrared transient candidate in JWST GOODS-S

Biswajit Jana measured a compact infrared brightening in the Great
Observatories Origins Deep Survey South field (GOODS-S) at
**RA 53.18866983°, Dec −27.81253940° (ICRS)**, about 0.05″ from the
catalogued galaxy JADES 103607. The transient position in sexagesimal
ICRS is `03:32:45.2808 −27:48:45.1418`. The October excess appears in five
filters, in individual NIRCam exposures, and in two reductions of the
same observations. The November fade appears on a different NIRCam
module. The fitted positions of the rise and fade agree within 9–21 mas
in three filters.

| JWST/NIRCam epoch (UTC) | Public visit ID | F200W excess over the 2025 baseline |
| --- | --- | ---: |
| 6 October 2025 | `jw08060001001` | Reference |
| 9–10 October 2026 | `jw12577001001` | +35.9 ± 4.3 nJy |
| 24 November 2026 | `jw12577004001` | +1.3 ± 4.0 nJy |

The calibrated exposures are public under
[JWST GO 8060](https://www.stsci.edu/jwst-program-info/download/jwst/apt/8060/)
and [JWST GO 12577](https://www.stsci.edu/jwst-program-info/download/jwst/apt/12577/).
The 10 December 2026 Transient Name Server snapshot has no entry within
5″. The host association, physical cause, and confirmation by a separate
observatory remain open. The [historical comparison](reports/jwst_module_b.md#historical-cross-survey-comparison)
includes Hubble (HST), Spitzer, Chandra, VISTA, and archival optical plates.
The [October ZTF and simultaneous TESS check](figures/jwst_cross_detector/module_b_001_ztf_october3_checks.png)
documents a weak optical excess about six days before the bright JWST
visit. Its association with the JWST transient is unverified.

The 20 December follow-up extends public ZTF optical photometry to
20 October. The four post-bright i-band exposures yield **+7.47 ± 3.61 µJy**
with Moffat profiles and **+5.12 ± 2.77 µJy** with Gaussian profiles.
The pre/post contrast remains below 1.6 times its reported uncertainty.
[Observed images and follow-up measurements](reports/jwst_module_b.md#additional-ztf-imaging-on-19-and-20-october).

[Full research report](reports/jwst_module_b.md) ·
[Technical review brief with public JWST visit IDs](reports/jades103607_review_brief.md) ·
[Signed photometry and uncertainties](results/jwst_cross_detector/module_b_001_november_photometry.json).

Catalogue searches near the transient position also return **HDUV/3D-HST
GOODS-S 21067** (0.222″ away) and **ZFOURGE CDFS 14409** (0.399″ away).
They are positional matches. The host identification and its spectroscopic
redshift remain open. [Catalogue positions and provenance](reports/jwst_module_b.md#earlier-records-of-variability-and-active-nuclei).

The nearest JADES DR4 spectrum is for **JADES 103483**, a separate
galaxy 1.559″ away at z = 5.2497. Its archival NIRSpec slitlets pass
0.961″ from the transient position. [Observed JWST image and slitlet geometry](figures/jwst_cross_detector/module_b_001_jades_dr4_slitlets.png).

<img src="figures/jwst_cross_detector/module_b_001_november_photometry.png" width="810" alt="Observed JWST GOODS-S images and signed photometry showing the October 2026 brightening and November fade near JADES 103607.">

### Cite the JADES 103607 analysis

Jana, Biswajit (2026). *JADES 103607 infrared transient candidate in JWST
GOODS-S*. JWST Cosmic Anomaly Lab, 12 December research release.
[Release and evidence](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/releases/tag/jades-103607-2026-12-12) ·
[Report at the release commit](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/blob/393cda317df08143917fd286abf357c390f134c3/reports/jwst_module_b.md) ·
[BibTeX](CITATION.bib) · [GitHub citation metadata](CITATION.cff).

Download the [released observed figure (PDF)](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/releases/download/jades-103607-2026-12-12/JADES-103607-JWST-NIRCam-observed-photometry.pdf)
and [released measurement table (JSON)](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/releases/download/jades-103607-2026-12-12/JADES-103607-JWST-NIRCam-measurements.json).

The public Git history records the [23 November 2026 brightening analysis](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/blob/ed23af0174380eaf165751bf9905668adc7e0e25/reports/jwst_module_b.md)
and the [25 November 2026 fade analysis](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/blob/15783221cf405f49a54638490ee1f72a712dc9cc/reports/jwst_module_b.md).
If you use or discuss Jana's analysis, figures, or measurements, cite the
release or the commit containing the result you used. Cite the original
observing, catalogue and reduction teams for their data. If you have
earlier measurements at this position or can independently reprocess
the calibrated exposures, the review brief lists the visit IDs,
fluxes and checks to reproduce. [Technical review brief](reports/jades103607_review_brief.md).

## Target and catalogue ID index

| Target and catalogue identifiers | What Biswajit Jana measured | Citation key |
| --- | --- | --- |
| **JADES 103607**, JWST GOODS-S, ICRS `53.18866983 -27.81253940` | [October 2026 near-infrared rise and November fade](reports/jwst_module_b.md) | `jana2026jades103607` |
| **GO 8060 transient 2510038**, JWST GOODS-S | [Multi-epoch infrared light curve of a known transient](reports/jwst_cross_detector.md#public-matches-and-interpretation) | `jana2026go80602510038` |
| **ZFOURGE CDFS 18559**, near **GO 8060 transient 2510042** | [2025 F444W brightening](reports/jwst_epoch_search.md#six-epoch-follow-up-of-zfourge-cdfs-18559) and [November 2026 multi-band fade](reports/jwst_november_candidate_search.md) | `jana2026zfourge18559`, `jana2026goodssoctobernovember` |
| **GO 8060 transient 2510131**, JWST GOODS-S | [Three-filter infrared fade and native detector check](reports/jwst_module_a_pointing1.md#transient-2510131) | `jana2026go80602510131` |
| **GOODS-N 58441**, **JADES DR5 1058441** | [Lyman-alpha candidate in G140M and PRISM and the foreground diffraction spike](reports/jades_reionization_58441.md) | `jana2026goodsn58441` |
| **GN-89464**, **GN-38432**, GOODS-N | [JWST NIRSpec Balmer-line fits and reduction sensitivity](reports/balmer_profiles.md) | `jana2026gn89464gn38432` |
| **GLIMPSE-17775** | [Reanalysis of the published black-hole-star candidate using the released spectrum](reports/expanded_search.md#published-glimpse-17775-benchmark) | `jana2026glimpse17775` |
| **The Cliff**, **RUBIES-UDS-154183** | [Line-profile sensitivity in the published source](reports/expanded_search.md#rubies-154183--published_benchmark) | `jana2026rubies154183` |
| **K08223.01**, **KIC 11446424** | [Multi-quarter Kepler transit measurements for a catalogue candidate](reports/transit_followup.md#k0822301-across-the-kepler-baseline) | `jana2026k0822301` |
| **Kepler-1850**, **KIC 7879433** | [Companion search and checks on a weak transit residual](reports/kepler_companions.md#kepler-1850-residual) | `jana2026kepler1850` |

Each citation key has a [BibTeX entry](CITATION.bib) that links to a
specific release or commit. The [research record](docs/research_record.md#citing-other-targets)
explains how to cite a subsequent measurement.

<details>
<summary>Observed images, archive records, and measurement tables</summary>

[Analysis and archive receipts](reports/jwst_module_b.md) ·
[November photometry](results/jwst_cross_detector/module_b_001_november_photometry.json) ·
[Native detector images across three visits](figures/jwst_cross_detector/module_b_001_native_november_fade.png) ·
[Position of the extra light](figures/jwst_cross_detector/module_b_001_excess_position.png) ·
[Observed Hubble and JWST images of the optical counterpart](figures/jwst_cross_detector/module_b_001_hst_optical_scene.png) ·
[Observed 2015 Hubble ultraviolet visits and limits on earlier variability](reports/jwst_module_b.md#hubble-ultraviolet-visits-in-2015) ·
[Five Hubble optical epochs from 2002–2003 with flux uncertainties](figures/jwst_cross_detector/module_b_001_hst_acs_f850lp_registered.png) ·
[Host spectra and follow-up coverage](reports/jwst_module_b.md#additional-host-spectra-and-planned-coverage) ·
[Measured JWST grism line sensitivity with injected profiles](reports/jwst_module_b.md#calibrated-emission-line-recovery-before-the-transient) ·
[Observed FRESCO overlap from JADES 198839 near the expected Paschen beta line](reports/jwst_module_b.md#a-dispersed-source-overlaps-the-historical-paschen-beta-aperture) ·
[Historical Hubble and ESO spectroscopy coverage](reports/jwst_module_b.md#historical-hubble-grism-and-eso-catalogue-coverage) ·
[Observed 2011 Hubble grism pixels and line fits](figures/jwst_cross_detector/module_b_001_hst_g141_trace.png) ·
[Nearby galaxy traces and line sensitivity](figures/jwst_cross_detector/module_b_001_hst_g141_blends.png) ·
[Historical cross-survey comparison](reports/jwst_module_b.md#historical-cross-survey-comparison) ·
[Observed NuSTAR hard X-ray images from 2012–2013](figures/jwst_cross_detector/module_b_001_nustar_history.png) ·
[Observed ZTF optical images and photometry before the October 2026 JWST visit](figures/jwst_cross_detector/module_b_001_ztf_october.png) ·
[ZTF images of the weak 3 October optical excess and its positional test](figures/jwst_cross_detector/module_b_001_ztf_october_joint.png) ·
[Historical Hubble scene and simultaneous TESS check of the 3 October optical excess](figures/jwst_cross_detector/module_b_001_ztf_october3_checks.png) ·
[Observed ZTF detector positions and asteroid check for 3 October 2026](reports/jwst_module_b.md#native-ztf-detector-and-asteroid-checks-for-3-october) ·
[Observed ZTF imaging between the bright and faded JWST visits](reports/jwst_module_b.md#first-public-ztf-images-after-the-bright-jwst-visit) ·
[20 December ZTF refresh and pre/post-bright i-band comparison](reports/jwst_module_b.md#additional-ztf-imaging-on-19-and-20-october) ·
[Observed Harvard photographic plates from 1902–1981](figures/jwst_cross_detector/module_b_001_dasch.png) ·
[Observed Palomar and UK Schmidt plates from 1955–1999](figures/jwst_cross_detector/module_b_001_dss.png) ·
[Spitzer images and dated 4.5-micron measurements from 2006](figures/jwst_cross_detector/module_b_001_spitzer_aors_2006.png) ·
[Historical Spitzer images and separate 4.5-micron flux changes near JADES 103607](figures/jwst_cross_detector/module_b_001_spitzer_two_positions.png) ·
[Detector-frame Spitzer check of the off-target peak near HLF 90135](figures/jwst_cross_detector/module_b_001_spitzer_native_peak_2006.png) ·
[Resolved Hubble and JWST images around HLF 90135 and the Spitzer peak](figures/jwst_cross_detector/module_b_001_spitzer_peak_jwst.png) ·
[VISTA and Spitzer measurements and images from 11 February 2011](figures/jwst_cross_detector/module_b_001_vista_spitzer_20110211.png) ·
[Spitzer detector images reconstructed for 13 February 2011](figures/jwst_cross_detector/module_b_001_spitzer_cbcd_40861696_ch2.png) ·
[Spitzer detector images reconstructed for 20 February 2011](figures/jwst_cross_detector/module_b_001_spitzer_cbcd_40855552_ch2.png) ·
[Observed Spitzer 3.6-micron images from March 2016](figures/jwst_cross_detector/module_b_001_spitzer_2016_ch1.png) ·
[Observed VISTA H-band images and nightly differences](figures/jwst_cross_detector/module_b_001_video_h_history.png) ·
[Published VISTA H-band tile and difference on 27 January 2011](figures/jwst_cross_detector/module_b_001_video_h_tiles.png) ·
[Observed WISE W1/W2 frames during the 27 January 2011 VISTA sequence](figures/jwst_cross_detector/module_b_001_wise_vista_2011.png) ·
[Observed MAXI X-ray events and timing around the January 2011 infrared windows](figures/jwst_cross_detector/module_b_001_maxi_vista_2011.png) ·
[Swift BAT pointing during the January 2011 infrared sequence](figures/jwst_cross_detector/module_b_001_swift_bat_vista_2011.png) ·
[Fermi LAT exposure and gamma-ray limits during the January 2011 VISTA windows](figures/jwst_cross_detector/module_b_001_fermi_vista_2011.png) ·
[Observed VLT/HAWK-I Ks images and 15 nights of photometry around January 2011](figures/jwst_cross_detector/module_b_001_hawki_2011.png) ·
[Hubble exposure split around the 2011 VISTA residual](figures/jwst_cross_detector/module_b_001_jan2011_hst_optical_splits.png) ·
[Observed January and March 2011 Hubble infrared frames and flux differences](figures/jwst_cross_detector/module_b_001_hst_native_ir_2011.png) ·
[Native Hubble pixels and detector flags for the February 2011 residual](figures/jwst_cross_detector/module_b_001_hst_20110206_native.png) ·
[Observed VST-ATLAS and KiDS images and optical photometry](figures/jwst_cross_detector/module_b_001_omegacam_history.png) ·
[Observed TESS field images and optical light curves](figures/jwst_cross_detector/module_b_001_tess_history.png) ·
[Observed Las Cumbres optical images and measurements](figures/jwst_cross_detector/module_b_001_lco_r_history.png) ·
[Observed ALMA millimeter images and measurements](figures/jwst_cross_detector/module_b_001_alma_continuum.png) ·
[Observed historical ASKAP FITS cutouts](figures/jwst_cross_detector/module_b_001_askap.png) ·
[ATCA historical pointings and ATLAS catalogue results](results/jwst_cross_detector/module_b_001_atca.json) ·
[Observed VLA radio images from six archival products](figures/jwst_cross_detector/module_b_001_vla_radio_history.png) ·
[Observed ROSAT and eROSITA X-ray counts](figures/jwst_cross_detector/module_b_001_xray_surveys.png) ·
[Observed Chandra counts and historical X-ray flux bounds](figures/jwst_cross_detector/module_b_001_chandra_persistent.png) ·
[Observed Chandra pixels and separate X-ray fits at the JWST position and JADES 103483](figures/jwst_cross_detector/module_b_001_chandra_source_blend.png) ·
[MAXI X-ray scans during the 2026 JWST visits](figures/jwst_cross_detector/module_b_001_maxi_2026.png) ·
[Observed Swift BAT detector counts and coverage during the October 2026 JWST visit](figures/jwst_cross_detector/module_b_001_swift_bat_coverage.png) ·
[Observed historical CFHT WIRCam images and signed near-infrared photometry](figures/jwst_cross_detector/module_b_001_wircam_history.png) ·
[Observed Magellan FourStar Hs and Ks images, flux uncertainties and sensitivity at JADES 103607](figures/jwst_cross_detector/module_b_001_zfourge_history.png) ·
[Hubble galaxy morphology fitted to the historical FourStar Hs image](figures/jwst_cross_detector/module_b_001_fourstar_hst_scene.png) ·
[Swift BAT sky maps and count-rate limits at JADES 103607](reports/jwst_module_b.md#october-swift-burst-alert-telescope-coverage) ·
[Fermi gamma-ray photons and exposure during the 2026 visits](figures/jwst_cross_detector/module_b_001_fermi.png) ·
[Observed WISE infrared images](figures/jwst_cross_detector/module_b_001_wise_history.png) ·
[Historical SPHEREx measurements and observed detector images](figures/jwst_cross_detector/module_b_001_spherex_history.png) ·
[Historical and post-fade JWST/MIRI images](figures/jwst_cross_detector/module_b_001_miri_followup.png) ·
[Post-fade MIRI mosaic and per-pixel exposure coverage](figures/jwst_cross_detector/module_b_001_miri_stage3.png) ·
[Observed NTT/SOFI near-infrared images from 1998 and 2001](figures/jwst_cross_detector/module_b_001_sofi_history.png) ·
[Observed November 1998 SOFI J and Ks images with recovery tests](figures/jwst_cross_detector/module_b_001_sofi_november.png) ·
[Observed NTT/SUSI red optical image from October 1998](figures/jwst_cross_detector/module_b_001_susi_red_1998.png) ·
[Calibrated 1998 optical image and point-source recovery](figures/jwst_cross_detector/module_b_001_susi_red_1998_flux.png) ·
[Historical VLT/ISAAC and HAWK-I infrared images with flux uncertainties](figures/jwst_cross_detector/module_b_001_vlt_nir_history.png) ·
[Nightly VLT/ISAAC J-band images and detector coverage in 2002](figures/jwst_cross_detector/module_b_001_isaac_j_epochs.png) ·
[Same-night VLT/ISAAC Ks image, timing and sensitivity](figures/jwst_cross_detector/module_b_001_isaac_ks_same_night.png) ·
[Observed VLT/VIMOS optical images](figures/jwst_cross_detector/module_b_001_vimos_history.png) ·
[Historical VLT/VIMOS optical photometry with error bars](figures/jwst_cross_detector/module_b_001_vimos_history_epochs.png) ·
[Historical VLT/MUSE spectra and line images](figures/jwst_cross_detector/module_b_001_muse_eso.png) ·
[Rubin difference-image measurements near the JWST position](figures/jwst_cross_detector/module_b_001_rubin_ppdb.png).

</details>

The separate source-catalogue search of 40 public NIRCam products recovered
both the JADES 103607 fade and the known transient 2510042. The search
report includes the candidate measurements, observed cutouts, and a
native detector check that identified a saturation artefact.
[GOODS-S candidate search](reports/jwst_november_candidate_search.md).

The [additional Module A search](reports/jwst_module_a_pointing1.md)
covered 3.850 arcmin², recovered known transient 2510131 and traced a
three-filter false positive to a diffraction spike.

## Early galaxy evolution with JWST · 25 November 2026

The new JADES study compares oxygen and hydrogen emission in two GOODS
fields when the universe was 1.1–2.3 billion years old. Among 509 galaxies
with both lines detected in the same grating, the median ratio is about
10% higher in the earliest bin. The uncertainty includes zero change,
and the fraction of galaxies meeting the double-line cut varies by epoch.
The report records the selection checks and sets out follow-up studies
of reionization and early black-hole growth.
[Research goals and measurements](reports/jades_cosmic_evolution.md) ·
[Observed NIRCam cutouts and NIRSpec spectra](figures/jades_cosmic_evolution_observed.png).

We followed up with forced measurements in 96 public G235M spectra.
At the same artificial Hβ luminosity of 10⁴¹ erg s⁻¹, recovery fell
from 36% in the lowest-redshift bin to 5% in the highest. The follow-up
also documents and corrects contamination of the oxygen continuum window
in the original spectrum examples.
[Line recovery and continuum check](reports/jades_evolution_line_recovery.md).

## Lyman-alpha during reionization · 25 November 2026

We searched 93 public JADES G140M spectra from when the universe was
0.54–1.04 billion years old. The pilot recovered 18 published emitters
and found four line responses for follow-up. Tests with artificial lines
show that the sample's sensitivity varies across redshift bins.
[Reionization pilot](reports/jades_reionization.md) ·
[Observed JWST cutouts and spectra](figures/jades_reionization_unmatched.png).

The follow-up recovered a line consistent with Lyα in GOODS-N 58441
using separate G140M and PRISM exposure sets. The line position agrees
across the 2D traces, and the measured flux depends on the reduction.
The F090W excess at 58441 comes from a foreground star's diffraction
spike in the January 2025 SAPPHIRES imaging. Separate 2023 F090W
exposures show a compact source at 29–34 nJy. The literature audit
also recovered a published MMT detection at GOODS-N 38147.
[Exposure, calibration and identification checks](reports/jades_reionization_58441.md).

The expansion examined all 204 targets in the pilot's eligible JADES roster.
All 16 additional line hits match published emitters. Four CEERS objects
with both G140M and PRISM passed the positional and redshift checks.
The strongest response belongs to the previously published CEERS 1027.
[Full-sample results and observed CEERS spectra](reports/jades_reionization_full.md).

## Fading transient in JWST GOODS-S · 22 November 2026

A blind search recovered a fading infrared transient at **RA 53.162036°,
Dec −27.746384°**. It appears in six filters and was already bright on
30 September 2025 in a separate JWST programme. F200W fell from 415 nJy
in October 2025 to 49 nJy in October 2026, with intermediate measurements tracing the decline on
other detectors. The public Transient Name Server returned zero entries
within 5″. The public GO 8060 observing plan identifies the event as
transient **2510038**. A nearby galaxy overlaps the transient's predicted
slitless trace and accounts for a prominent hydrogen feature. The event's
physical classification remains open.
[Analysis and archive receipts](reports/jwst_cross_detector.md) ·
[Slitless spectrum overlap](reports/jwst_cross_detector.md#what-the-grism-frames-can-measure) ·
[Six-filter photometry and JWST images](figures/jwst_cross_detector/field_b_transient_colours.png) ·
[Hubble, Chandra and VLA comparison](reports/jwst_cross_detector.md#archival-x-ray-radio-and-optical-environment) ·
[MIRI and NIRSpec coverage](reports/jwst_cross_detector.md#coverage-before-brightening-and-in-the-transient-survey)

<img src="figures/jwst_cross_detector/field_b_transient_epochs.png" width="810" alt="JWST light curve and eight observed F200W cutouts showing the transient brighten and fade between 2022 and 2026.">

<img src="figures/jwst_cross_detector/field_b_transient_colours.png" width="810" alt="Six-filter JWST light curve and four observed F115W and F277W images of the transient in 2025 and 2026.">

## Earlier JWST GOODS-S discovery search · 22 November 2026

Six public JWST F444W visits show a candidate 2025 brightening at the known
galaxy ZFOURGE CDFS 18559. Its measured excess over 2026 persists after local
flux scaling and aperture recentering. Public NIRSpec records subsequently
identified a prior possible transient at that position. A separate apparent
brightening in three filters traced to the same detector pixel in all nine
exposures.
[Full analysis](reports/jwst_epoch_search.md) ·
[Native detector images](figures/jwst_epoch_search/target_dithers.png) ·
[NIRSpec follow-up](reports/jwst_cross_detector.md#recovery-of-an-earlier-transient-candidate)

<img src="figures/jwst_epoch_search/fading_lead_epochs.png" width="810" alt="Six real JWST F444W images of ZFOURGE CDFS 18559 from 2022 to 2026, with a photometry plot showing the measured 2025 peak.">

## Companion search in known Kepler systems · 21 November 2026

The search masked known transits across 236 Kepler light curves. Both
withheld known planets were recovered. None of 36 observed peaks from the
12 search systems passed replication. A weak residual on Kepler-1850 was
checked with two photometry products and three mask widths.
[Companion search and actual Kepler pixels](reports/kepler_companions.md)

## Transit discovery search · 21 November 2026

A 20–150 day search across 205 Kepler light curves recovered the known
planet Kepler-10 c. A 32.79-day peak on another star traced to every
third transit of the known Kepler-1437 b. A separate TESS residual search
found no repeating additional dip after fitting the dominant variability.
The report includes actual target pixels and signed event measurements.
[Transit discovery search](reports/transit_discovery_search.md)

## Kepler, TESS and Balmer profile follow-up · 21 November 2026

Across 13 Kepler quarters, candidate K08223.01 shows repeated dimming at its
catalogue timing, including 12 usable later events. Actual Kepler target-pixel
images accompany the aperture photometry. A separate TESS test uses 34 light
curves. Smooth variability models predict the second sector better than a
transit box for both search signals that repeat. The Kepler candidate remains
unvalidated. [Kepler and TESS results](reports/transit_followup.md)

Empirical Balmer profile fits retain the elevated Hγ/Hβ point estimates of
GN-89464 relative to GN-38432. The result depends on reduction and model
choices, and the physical explanation remains open. [Balmer profile results](reports/balmer_profiles.md)

## Actual images and a parallel exoplanet programme: 16 November 2026

The [spatial follow-up](reports/spatial_context.md) adds actual NIRCam images
for four targets. GN-89464 has a nearby distinct catalogue source, GN-38432,
whose hydrogen-line ratio is ordinary in the same measurement test. Their
centroids lie outside each other's released slit polygons; PSF contamination
and physical association remain unquantified.

The [first exoplanet pilot](reports/exoplanet_pilot.md) searches 24 Kepler
light curves from eleven search stars and one known control. TrES-2 is recovered;
no new planet is validated. Three synthetic injections are recovered, but a
control failure shows that automatic odd/even vetting needs calibration.
A published JWST spectrum of WASP-39 b supplies an atmospheric benchmark,
with explicit literature-derived physical properties and no new abundance claim.

![Actual source images and slit geometry](figures/spatial_context/gn89464_neighbor.png)

- [Actual Kepler host-star image](figures/exoplanet_pilot/tres2_observed_pixels.png)
- [JWST atmospheric spectrum](figures/exoplanet_pilot/wasp39_atmosphere.png)
- [Execution ledger](experiments/parallel_research.yaml)

## Additional gratings and a quality correction: 16 November 2026

The [GN-89464 follow-up](reports/gn89464_continuum.md) adds G235M/G395H spectra
and audits continuum coverage. Its elevated medium-resolution Hγ/Hβ ratios
survive a fixed 30-variant grid, but the additional gratings lack sufficient
dual-line signal to confirm them. The G395H Hβ measurement lacks its blue
continuum window. A two-sided coverage requirement also excludes eight earlier
GN-25734 Hα cores; 239 other previous cores remain usable with unchanged values.
This supersedes treating GN-25734's earlier two-nod ratios as accepted under
the stricter method. No physical classification is established.

- [Measurements and actual telescope images](reports/gn89464_continuum.md)
- [Execution ledger](experiments/gn89464_continuum.yaml)

![Actual high-resolution spectral images](figures/gn89464_followup/observed_g395h.png)

## Exposure-level research update: 16 November 2026

After preprint v1.0, the [new exposure audit](reports/exposure_audit.md) checks
21 individual-exposure/integration extractions for three Balmer priorities.
GS-10009106's combined ratio depends strongly on partial-coverage inputs; its
one extraction with usable coverage of both lines agrees closely with DJA.
GN-89464's elevated point estimates survive each single-extraction omission,
while GN-66336's inter-reduction discrepancy remains unresolved. These tests
do not identify a new black-hole star or establish the cause of the discrepancies.

- [Execution ledger](experiments/exposure_audit.yaml)
- [All signed core measurements](results/exposure_audit/signed_cores.csv)

![Exposure and coverage sensitivity](figures/exposure_audit/combination_sensitivity.png)

## Original spectroscopy report and validation on 16 November 2026

The initial spectroscopy preprint introduced these measurements. Its
results and the subsequent studies are included in the updated
[18 December manuscript](output/pdf/jwst_cosmic_anomaly_lab.pdf).

Six additional DJA grating products change the interpretation of the earlier
Balmer queue: GN-66336 and GS-10009106's extreme DR4 ratios are not reproduced
at the same values; GN-89464 retains elevated Hγ/Hβ cores. Hubble/Spitzer
catalogues provide eight positional candidates for twelve targets. No Chandra
main-catalogue neighbour lies within 2 arcsec; no X-ray upper limit is inferred.

- [New measurements, telescope comparisons and limitations](reports/multiwavelength_validation.md)
- [Execution ledger](experiments/multiwavelength_validation.yaml)

![New cross-reduction check](figures/multiwavelength/reduction_ratio_comparison.png)

## Full JADES Balmer census: 16 November 2026

**5,190 DR4 target records** were audited in two extraction apertures. The
catalogue supports 1,216 dual-aperture Hα/Hβ comparisons and 448 Hγ/Hβ comparisons.
A twelve-record queue received 1D spectral checks: fifteen products passed
association checks, while one remains held for a programme-ID discrepancy.

There are 247 usable signed core measurements across 288 attempts. Three targets
retain measurable core pairs across all eight extraction/window variants, but
calibration, nod dependence, blending and stellar absorption remain competing
explanations. **No black-hole-star identification is established.**

- [New census, measurements and observed-image gallery](reports/jades_balmer_census.md)
- [Twelve-record follow-up queue](results/jades_balmer_census/followup_queue.csv)
- [Signed core measurements](results/jades_balmer_census/signed_core_measurements.csv)
- [Execution ledger](experiments/jades_balmer_census.yaml)

![Actual telescope spectral images](figures/jades_balmer_images/goods-n-mediumjwst_66336.png)

These 5,190 records overlap the earlier 4,731-record search; the counts are not
added together as unique objects. This is one catalogue census, not all archives.

## Wider high-resolution follow-up: 15 November 2026

**12 products for nine existing priorities** now have pixel-level coverage checks
and observed spectral sheets. Seven Hα products from six sources received
**42 conditional narrow/added-broad comparisons**. Four sources do not favour
the added broad Gaussian. Two already known sources improve substantially, but
their residuals still reject a satisfactory explanation by these simple models.

- [Results, individual spectra and model comparisons](reports/high_resolution_followup.md)
- [Full comparison table](results/high_resolution_coverage/halpha_comparisons.csv)
- [Execution ledger](experiments/high_resolution_coverage.yaml)

No new black-hole star is established; the total remains 4,731 analysed records.

## Independent-line control: 15 November 2026

The [OIII] doublet was checked in eleven extraction variants, independently of
the Hα fits. Twelve of 22 line/window checks are measurable; ten have no usable
G395M coverage. The observed widths constrain possible instrument blur but do
not uniquely separate it from gas motion. G235M widths also differ between
reductions, so the instrument-calibration ambiguity remains explicit.

- [New line-control report and observed spectra](reports/line_anchor.md)
- [Width measurements and conditional resolution bounds](results/line_anchor/width_constraints.csv)
- [Archive inventory for all 23 existing priorities](results/line_anchor/priority_followup_inventory.csv)

## Balmer-line benchmark: 15 November 2026

The known source JADES-GS-159717 now has explicit emission/absorption model
comparisons: **90 observed fits** across six extractions and five assumed
instrument resolutions, plus **60 synthetic controls**. The high-resolution
spectrum supports absorption structure within the tested model families.
Medium-resolution constraints depend strongly on instrument and extraction
assumptions; this is not a new black-hole-star discovery.
Synthetic controls also show that an incorrect instrument response can create
a false absorption preference even in emission-only spectra.

- [New benchmark report and observed model comparisons](reports/balmer_audit.md)
- [Resolution sensitivity and fit diagnostics](results/balmer_audit/model_preference.csv)
- [Execution ledger](experiments/balmer_audit.yaml)

## Reduction audit: 14 November 2026

Eight JADES DR4 spectra for seven shortlisted sources were compared across
32 extraction variants. Several unusual optical shapes persist, while the
GS-13905 ultraviolet anomaly weakens substantially in the separate reduction.
Its absolute UV flux also differs strongly. Actual 2D spectral images and
signed spatial measurements document the discrepancy; its origin remains unresolved.

**No new black-hole star is established.** This validates part of the existing
4,731-record search and does not add new unique objects.

- [New results, telescope spectral images and source comparisons](reports/reduction_audit.md)
- [Measurement table](results/reduction_audit/extraction_comparisons.csv)
- [Execution ledger](experiments/reduction_audit.yaml)

![Observed spectral images and reduction discrepancy](figures/uv_reduction_images.png)

## Open search: 13 November 2026

**4,731 source records analysed**, including 2,084 additional fainter spectra.
This covers 23.5% of the pinned parent catalogue and the entire stated grade-3,
S/N ≥ 2, 0.5 ≤ z < 12 PRISM subset. The added sample produces no additional
joint continuum/blend priorities; the earlier queue remains at 11.

The new optical/ultraviolet shape search does not require an LRD label, red
continuum, or broad hydrogen line. It preserves signed fluxes and missing
coverage, compares matched empirical peers, and checks noise, redshift,
dominant-band and survey dependence. **Rarity does not establish a new class.**

3,738 sources have enough coverage and matched peers for shape scoring. The
12-source follow-up queue includes seven from the fainter extension and has no
overlap with the previous 11. All 12 have observed evidence sheets; ten have
usable RGB cutouts. The method recovers published CEERS-3506 and JADES-GS-159717,
while alternate-product checks expose a fragile UV anomaly. A G395M/G395H
comparison also records the failure of a simple central-dip diagnostic on the
complex profile of JADES-GS-159717.

- [New research results, source images and spectra](reports/open_search.md)
- [Evolution, cosmology and tests for unfamiliar objects](reports/evolution_and_unknown_objects.md)
- [Run coverage and provenance](results/open_search/summary.json)
- [Execution ledger](experiments/open_search.yaml)

![Observed spectral-shape search](figures/open_search_overview.png)

The evolutionary calculation is an explicit set of conditional growth clocks,
not a mass measurement or a prediction of any source's future fate. Complete
competing physical forward models remain outstanding. The 14 November audit
above adds separate reductions for seven of the twelve priorities.

## Earlier high-S/N search: 12 November 2026

**2,647 / 2,647 eligible PRISM source records analysed**, across four surveys.
The fixed high-S/N subset is 13.1% of the 20,144-record parent catalogue, not a
complete JWST census. Eleven sources pass both empirical screens; all eleven,
three comparison sources and the published candidate The Cliff received detailed
image/spectrum inspection. Seven yielded conditional medium-resolution fits.

**No new black-hole star is established.** One PRISM priority favours a narrow
model at higher resolution, and The Cliff exposes a missed-candidate limitation. Its
exponential-profile preference weakens when the central pixels are excluded.
The GLIMPSE-17775 reanalysis also retains a quality-mask discrepancy and a
line-profile disagreement with the published analysis.

Start with the [expanded research report and source images](reports/expanded_search.md),
[measurements and coverage](results/expanded/summary.json), and
[execution ledger](experiments/expanded_search.yaml).

### Conference posters

Two A1 landscape posters of the **12 November high-S/N experiment**, with vector
plots and actual telescope images. They remain a dated research snapshot; the
new open-search results above extend that stage.

- [Project purpose and methods (PDF)](output/pdf/jwst_project_purpose_methods_A1.pdf)
- [Evidence and limitations (PDF)](output/pdf/jwst_evidence_limits_A1.pdf)
- [Poster previews and regeneration instructions](output/pdf/README.md)

![Project purpose and search methods](output/pdf/jwst_project_purpose_methods_A1.png)

The expanded download uses a finite **4 GiB** raw-data cap. Run:

```sh
python scripts/replay_manifest.py --budget-mib 4096  # restore all pinned inputs first
python scripts/download_expanded_sample.py
python scripts/analyse_expanded_sample.py
python scripts/analyse_glimpse_benchmark.py
python scripts/validate_line_profiles.py
python scripts/inspect_followup_sources.py
python scripts/audit_cliff_sensitivity.py
python scripts/build_expanded_report.py
```

## Original 20-source pilot

The pilot ingests 20,144 DJA source records and 44,619 observations from JADES,
CEERS, RUBIES, and UNCOVER, across GOODS-N, GOODS-S, EGS, UDS, and Abell 2744.
It also imports the independent JADES DR4 and UNCOVER DR4.1 reference catalogues.
These counts overlap: they are not counts of independent physical galaxies.

Twenty actual NIRSpec/PRISM spectra are analysed. Nine diagnostic apertures are
measured in NIRCam cutouts of three sources. The code produces error-aware
archive rankings, field-held-out calibration, synthetic injection/recovery tests,
source evidence reports, and figures labelled OBSERVED or SIMULATED.

**See the actual sources in the [image and spectrum gallery](reports/visual_gallery.md):
20 individual evidence sheets, 18 usable three-band colour composites, and
the observed 2D spectral images. Two sources have partial image-band coverage.**

![Observed NIRCam comparison](figures/observed_image_comparison.png)

**Have we identified a black-hole star? No.** The observational pilot is complete
within its stated scope; competing physical models have not been tested enough
to establish that interpretation. Read the [physical-test status](reports/black_hole_star_status.md).

The imaging extension is recorded separately in
[visual execution metrics](results/visual_atlas_run.json) and
[rendering methods](docs/visual_evidence.md). The original pilot's nine apertures
and run summary remain a historical record.

**For the original pilot, start with the [research report](reports/multi_survey_investigation.md),
[execution metrics](results/run_summary.json), and
[experiment registry](experiments/registry.yaml).**

![Observed pilot spectra](figures/observed_spectra.png)

## Installation and use

Python 3.12 or later. From the repository root:

```sh
python -m venv .venv
# Activate .venv using your shell's activation command.
python -m pip install -e '.[dev]'
pytest -q
ruff check src tests scripts
cosmic-lab --help
```

For the exact tested environment, `requirements-lock.txt` records installed
versions. Its Windows-only dependency is platform-marked for Linux CI.

```sh
python scripts/probe_archives.py       # ~227 MB of three catalogue products
python scripts/prepare_pilot.py        # ingest, select, download 20 spectra
python scripts/download_instrument.py  # resolving power reference
python scripts/download_cutouts.py     # three sources, three NIRCam filters
python scripts/download_cutouts.py --all  # request images for all 20 pilot sources
python scripts/build_visual_atlas.py   # images, 2D spectra, evidence sheets, gallery
cosmic-lab verify                     # SHA256 verification
cosmic-lab analyse                    # numerical analysis, figures, reports
python scripts/build_report.py        # human-readable synthesis of outputs
cosmic-lab sources --survey UNCOVER --limit 5
```

Run these commands from the root; `cosmic-lab --root PATH ...` can explicitly
select another checkout. Network-dependent scripts are separate from offline CI.
`python scripts/replay_manifest.py` restores the exact recorded download set,
refusing upstream changes that do not match recorded checksums.

## What exists

| Capability | Scope |
| --- | --- |
| Discovery | Public MAST metadata/product queries; pinned DJA, JADES, UNCOVER catalogue adapters |
| Provenance | Atomic bounded downloads, publisher checksum where available, SHA256 snapshots, version history |
| Registry | SQLite sources/observations/evidence/link tables; CSV exports; spherical candidate crossmatching |
| Spectroscopy | FITS units and quality masks, specutils interoperability, rest wavelengths, continuum ratio, pixel-integrated Gaussian blend fits, conditional EW/errors, LSF sensitivity |
| Imaging | WCS-aware aperture diagnostics and registered cutout panels; no PSF-corrected morphology |
| Inference | Gaussian covariance/calibration likelihood, independent censored upper-limit likelihood, empirical BIC comparisons |
| Physics | Explicit analytic blackbody, Eddington/accretion luminosity and cosmological flux baselines |
| Anomaly search | Complete-feature error-aware robust distance, shared-ratio covariance, holdout calibration and field validation |
| Validation | Seeded line recovery, synthetic anomaly FPR/recovery, unit/integration tests |
| Literature | Crossref/OpenAlex query logs, explicit-identifier deduplication, curated references and research gaps |

The complete mission is preserved in [the specification](docs/research_specification.md).
Only implemented functionality has Python modules. Configured hypotheses do not
imply implemented physical solvers. No source is declared a new class or a black-hole star.

## Data and reproducibility

Large data and SQLite are excluded from Git. Small catalogues, manifests,
measurement tables, source reports, and PNG/vector PDF figures are committed.
The default raw-data budget is 512 MiB; it includes cached products. Interrupted
downloads restart the incomplete file; completed files are verified and reused.
The cache is **single-writer**. A local hash is not a publisher authentication check.

`data/manifests/downloads.json` records exact URLs, versions, timestamps, sizes,
checksums, and ETags. `data/catalogues/sources.csv.gz` uses the upstream DJA objid
namespace, not newly inferred physical associations. JADES and UNCOVER reference
rows remain separate. Ambiguous positional matches are retained without merges.

The [data dictionary](docs/data_dictionary.md) explains units and missing values.
The [selection contract](configs/pilot.yaml) documents population and measurement
biases. Common DJA processing is **not independent reduction validation**.

## Scientific boundaries

Local continuum and blend fits cannot distinguish stellar populations, obscured
AGN, dense envelopes, or composites. Their statistical uncertainties omit several
systematics. PRISM broad-profile preference is not a black-hole mass measurement.
Image apertures lack PSF matching, aperture corrections, deblending and drizzle
covariance. A statistical ranking is a triage list, not a discovery catalogue.

Physical SPS/atmosphere/radiative-transfer grids, lens reconstructions, posterior
sampling/evidence, calibrated variability analyses, and quantitative observing
forecasts remain unimplemented. See the report and experiment registry for the
precise next work and for experiments that only ran in a limited pilot form.

## Credit and license

Biswajit Jana is the author of the project's research reports. The
[MIT license](LICENSE) requires copies or substantial portions of the
licensed material to retain its copyright and permission notices.
Scientific references should identify the analysis and version used.
Upstream observations, calibrations and catalogues retain the terms
and credits of their original providers.
[Research record](docs/research_record.md) ·
[Survey and software references](literature/curated_references.json).

