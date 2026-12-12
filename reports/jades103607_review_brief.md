# Technical review request for the JWST transient candidate near JADES 103607

**Biswajit Jana** · Independent research · December 2026

I’m seeking an independent check of a compact infrared brightening and
fade in public JWST NIRCam observations of GOODS-S. The position is
**RA 53.18866983°, Dec −27.81253940° (ICRS)**, about 0.05″ from the
catalogued galaxy JADES 103607. The peak date, host association, and
physical cause remain open.
[Full analysis and archive records](jwst_module_b.md) ·
[Versioned research release by Biswajit Jana](https://github.com/Biswajit1999/JWST-Cosmic-Anomaly-Lab/releases/tag/jades-103607-2026-12-12).

The calibrated exposures are public under
[JWST GO 8060](https://www.stsci.edu/jwst-program-info/download/jwst/apt/8060/)
and [JWST GO 12577](https://www.stsci.edu/jwst-program-info/download/jwst/apt/12577/).

| F200W observation (UTC) | Public JWST visit | Signed flux relative to October 2025 (nJy) |
| --- | --- | ---: |
| 6 October 2025 | `jw08060001001` | Reference |
| 9 October 2026 | `jw12577001001` | +35.9 ± 4.3 |
| 24 November 2026 | `jw12577004001` | +1.3 ± 4.0 |

These measurements use a 0.24″ radius and local aperture scatter. The direct October-to-November change is **−33.1 ± 4.2 nJy**. The October excess appears in five bands in the STScI and DAWN reductions of the same observations. The November fade appears in each of the four reobserved bands and on individual calibrated pixels after the target moved from Module B to Module A. A joint fit estimates the shared-epoch covariance. [Signed photometry and FITS receipts](../results/jwst_cross_detector/module_b_001_november_photometry.json) · [Native-pixel measurements](../results/jwst_cross_detector/module_b_001_native_november_fade.json) · [Joint uncertainty analysis](../results/jwst_cross_detector/module_b_001_joint_epoch_errors.json).

![Observed F200W images from the 2025 baseline and the 2026 bright and faded visits, with registered differences](../figures/jwst_cross_detector/module_b_001_preprint_f200w.png)

An independent remeasurement of the F200W change from these visits would be particularly helpful. Could differences in PSF, astrometric registration, or detector calibration account for the residual? I would also welcome pointers to any prior report or separate observation covering the bright epoch. The 10 December 2026 TNS snapshot returned no entry within 5″, and separate-observatory confirmation of the October event remains open. Historical imaging constrains older activity at the sampled dates and sensitivities. [Native detector images](../figures/jwst_cross_detector/module_b_001_native_november_fade.png) · [Registry check](../results/jwst_cross_detector/module_b_001_tns_20261210.json) · [Historical cross-survey comparison](jwst_module_b.md#historical-cross-survey-comparison).

A 6 February 2011 Hubble optical residual appears in one exposure.
Masking the native pixels carrying the archive's cosmic-ray or
detector-artifact flag removes 97% of its signal. Public Spitzer
measurements later that month are consistent with their historical
reference within local uncertainties. [Hubble detector flags](../figures/jwst_cross_detector/module_b_001_hst_20110206_native.png) · [Historical infrared measurements](jwst_module_b.md#historical-cross-survey-comparison).
