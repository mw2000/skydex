---
id: tic-202424557-substellar-transit
name: TIC 202424557 b (candidate)
batch_count: null
short_description: "A Jupiter-sized brown dwarf or giant planet eclipsing a nearby M5 dwarf every 6.04 days, 33 TESS transits"
claim: "TIC 202424557, an M5V star at 92 pc (Gaia DR3 1620957010114103040), shows a 31% deep, 1.17 h transit every 6.040745 d in 11 TESS sectors (2019-2024) with no secondary eclipse, and Gaia DR4 epoch photometry from 2015-2019 dims at the predicted transit times. Gaia DR4 already classifies the star as an eclipsing binary, but with a wrong 0.478 d period; what is new here is the 6.040745 d ephemeris and the evidence that the companion is substellar and about one Jupiter radius. It is not a TOI or CTOI and has no ExoFOP follow-up (checked 2026-12-18). Brown dwarf versus giant planet needs radial velocities."
claim_type: new discovery
status: candidate
kind: transiting substellar companion candidate
uat:
  - Brown dwarfs
  - Exoplanets
  - M dwarf stars
  - Transit photometry
moving: false
discoverer: "Mihir Wadekar (@mw2000), with AI agents (Amp)"
discovered_date: "2026-12-17"
viewer: figure
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 60
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: findings/assets/tic-202424557-substellar-transit/fold.png
  figure_caption: "Left: TESS FFI light curve folded on P = 6.04075 d (grey: points; black: bins). Middle: phase 0.5, no secondary eclipse. Right: Gaia DR4 G epochs 2015-2019 folded on the TESS ephemeris; the shaded band is the transit. The two faint points near -14 h are G-only measurement artefacts (RP flat or missing)."
coords:
  ra_deg: 226.094614
  dec_deg: 64.996931
  epoch_mjd: 57388.0
identifiers:
  - "TIC 202424557"
  - "Gaia DR3 1620957010114103040"
  - "2MASS J15042289+6459485"
  - "WISE J150422.76+645948.8"
summary_rows:
  - label: period
    value: "6.040745 d"
    dim: "multi-sector BLS on 2019-2024 TESS-SPOC FFI light curves"
  - label: mid-transit
    value: "BTJD 1687.99121"
  - label: depth
    value: "30.7 +- 0.4 % (central half of transit)"
    dim: "V-shaped; box-averaged depth ~23 %"
  - label: odd / even
    value: "30.3 +- 0.5 % / 31.1 +- 0.6 %"
  - label: secondary eclipse
    value: "-0.06 +- 0.57 % at phase 0.5"
    dim: "a stellar companion of this size (Teff ~2800 K) would give ~20 %"
  - label: duration
    value: "1.17 h"
    dim: "consistent with the M5V host's density"
  - label: transits
    value: "33 in 11 TESS sectors (14-16, 21, 23, 41, 48, 49, 75-77)"
  - label: host
    value: "M5V, Teff 2921 K, 0.20 Rsun, 0.17 Msun (TIC 8.2); plx 10.91 mas, G 17.32, T 15.79"
    dim: "Gaia DR4 RUWE 1.01, ipd_frac_multi_peak 0"
  - label: companion size
    value: "~1 Rjup (0.9-1.1)"
    dim: "larger if grazing"
  - label: Gaia DR4 epochs
    value: "two faintest of 88 (G +0.50, +0.48 mag; RP +0.51, +0.48) fall +0.15 h and +0.30 h from predicted mid-transit"
    dim: "one from 2015, three years before TESS; two more at +0.16 mag lie within 0.65 h"
  - label: Gaia DR4 classification
    value: "already ECL (p = 0.91), with a wrong 0.4782 d period"
  - label: status
    value: "substellar transit candidate; brown dwarf or giant planet"
viewer_data: {}
reproduce:
  command: "python3 findings/code/tic-202424557-substellar-transit/analyze.py"
  files:
    - path: findings/code/tic-202424557-substellar-transit/analyze.py
      label: "Downloads the public TESS-SPOC light curves and Gaia DR4 epochs; measures depth, odd/even, secondary and the Gaia fold"
    - path: findings/code/tic-202424557-substellar-transit/results.json
      label: "Output of analyze.py (every TESS and Gaia number on this page)"
    - path: findings/code/tic-202424557-substellar-transit/search_lc.py
      label: "Search driver used on 16,574 nearby M dwarfs"
    - path: findings/code/tic-202424557-substellar-transit/bls.py
      label: "Box least squares used by the search"
  repo: null
  data_inputs: "TESS-SPOC HLSP FFI light curves (archive.stsci.edu/hlsps/tess-spoc), Gaia DR4 EpochPhotometry Parquet on cdn.gea.esac.esa.int"
credit:
  observed_by: "TESS (NASA), Gaia (ESA)"
  measured_by: "TESS-SPOC (Caldwell et al. 2020), Gaia DPAC"
  found_by: "Mihir Wadekar (@mw2000), with AI agents (Amp)"
data:
  survey: "TESS, Gaia"
  release: "TESS-SPOC FFI sectors 14-77; Gaia DR4"
  usage_rules: "public"
known_check:
  date: "2026-12-18"
  sources:
    - "Skydex (repository and open pull requests)"
    - "ExoFOP TOI and CTOI lists, ExoFOP target page (no TOI, CTOI, or follow-up)"
    - "NASA Exoplanet Archive confirmed planets"
    - "VSX, VizieR TESS EB catalogue (Prsa+2022), ZTF periodic variables (Chen+2020)"
    - "Gaia DR3 and DR4 variability tables"
    - "NED (only the star's own 2MASS and WISE entries)"
    - "OpenAlex and arXiv by TIC and Gaia IDs"
  result: "Not previously reported as a transit or with this period. Gaia DR4 lists it as an eclipsing binary (ECL) with a 0.4782 d period. SIMBAD could not be queried (CDS unreachable)."
reported_to: "not yet"
---

## Plain-language summary
Every 6.04 days, something about the size of Jupiter passes in front of a small red dwarf 300 light-years away and blocks almost a third of its light. The passing object gives off too little light to be a star, so it is either a brown dwarf or a giant planet, a rare companion for a star this small.

## Introduction
TESS's planet searches cover faint, nearby M dwarfs only one sector at a time, so a star with a dozen sectors of full-frame-image data has never been searched with all of them combined. Around a 0.2 Rsun star, a Jupiter-sized companion makes a very deep transit.

## Methods
We ran a multi-sector box least squares search on TESS-SPOC FFI light curves of 16,574 M dwarfs within 100 pc (T > 13, at least 5 sectors), with frozen cuts set on a flux-inverted null control, and blind recovery of TOI-4459.01 and TOI-715 b. For this star we tested odd/even depths, the phase-0.5 secondary, the transit duration against the host density, the in-transit centroid sector by sector (offset ~1 arcsec; no Gaia source within 63 arcsec bright enough to cause the dip), and folded the independent Gaia DR4 epoch photometry on the TESS ephemeris. `analyze.py` reproduces the depths and the Gaia fold from public data alone.

## Results
The transit is 30.7 +- 0.4 % deep at its centre and 1.17 h long, with equal odd and even depths and no secondary eclipse (-0.06 +- 0.57 %), so the companion is about 1 Rjup and cooler than any star of that size. Gaia DR4's two faintest of 88 epochs (0.50 and 0.48 mag, dimming in G and RP together) fall 0.15 h and 0.30 h after predicted mid-transits, one in 2015, which confirms the period over nine years.

## Discussion
The variability itself is not new: Gaia DR4 already classifies the star as an eclipsing binary, but at a wrong 0.478 d period and without a companion size. The V-shaped transit allows a grazing orbit, in which case the companion is larger than 1 Rjup, although the missing secondary still rules out a stellar companion. Radial velocities decide between a brown dwarf and a giant planet; if it is a planet, it resembles TOI-6894 b.
