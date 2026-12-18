---
id: copernicus-itf-asteroid-links-2026
name: 2017 QF85 + 6
batch_count: 7
short_description: "Seven known asteroids found in unlinked MPC tracklets: lost ones recovered, 2021 precoveries, a merged designation"
claim: "Twenty-one tracklets in the public MPC Isolated Tracklet File (ITF), still unattributed in the 2026-12-18 06:27 UTC file, belong to seven catalogued asteroids. 2017 QF85 (not seen since 2017-11-15) and 2020 RU35 (not seen since 2020-10-16) are recovered in December 2026; 2024 UA15 (lost after an 8-day arc in 2024) is recovered in January 2026; 2025 NT598, 2025 PB231 and 2026 RV162 gain precovery oppositions in 2021; and 2022 TU43 and 2026 RG68 are one object. Every joint orbit fit uses all observations at 0.10-0.26 arcsec rms, and no decoy tracklet nearby in time fits any of the bodies."
claim_type: link
status: candidate
kind: asteroid recoveries, precoveries and identification (main belt)
uat:
  - Main belt asteroids
  - Astrometry
  - Orbit determination
moving: true
discoverer: "Mihir Wadekar (@mw2000), with AI agents (Amp)"
discovered_date: "2026-12-17"
viewer: solar-orbit
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 120
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: null
  figure_caption: null
coords:
  ra_deg: 53.43977
  dec_deg: 32.58453
  epoch_mjd: 61381.237
identifiers:
  - "2017 QF85"
  - "2022 TU43"
  - "2026 RG68"
  - "2025 NT598"
  - "2020 RU35"
  - "2026 RV162"
  - "2025 PB231"
  - "2024 UA15"
summary_rows:
  - label: 2017 QF85
    value: "recovered after 9 years: 3 tracklets (F52, G96, V00), 2026-12-07 to 12-14"
    dim: "31/31 obs, rms 0.21 arcsec; 0 of 230 decoys fit; 170 arcsec from the Horizons prediction (-0.34 sigma)"
  - label: 2022 TU43 = 2026 RG68
    value: "one object: 15/15 obs of both designations at 0.10 arcsec, plus 4 tracklets (O18, V00) 2026-10-04 to 10-09"
    dim: "26/26 obs, rms 0.11 arcsec; 0 of 237 decoys fit each; a 2.60 AU, e 0.036, i 8.59 deg"
  - label: 2025 NT598
    value: "precovery: 3 tracklets (F51, F52), 2021-10-02 to 10-04, a second opposition 4 years earlier"
    dim: "27/27 obs, rms 0.11 arcsec; 0 of 68 decoys fit"
  - label: 2020 RU35
    value: "recovered after 6 years: 2 tracklets (R48), 2026-12-09 to 12-13"
    dim: "40/40 obs, rms 0.26 arcsec; 0 of 230 decoys fit"
  - label: 2026 RV162
    value: "precovery: 3 DECam tracklets (W84), 2021-08-09 to 08-12"
    dim: "41/41 obs, rms 0.15 arcsec; 0 of 20 decoys fit; MPC arc 2026-09-15 to 10-13 (30 obs)"
  - label: 2025 PB231
    value: "precovery: 3 tracklets (F51), 2021-11-01 to 11-12, before its 10-day 2025 discovery arc"
    dim: "18/18 obs, rms 0.14 arcsec; 0 of 59 decoys fit"
  - label: 2024 UA15
    value: "recovered after loss: 3 tracklets (V00), 2026-01-16 to 01-18"
    dim: "22/22 obs, rms 0.11 arcsec; 0 of 78 decoys fit; +0.05 sigma from the Horizons prediction"
  - label: null control
    value: "0 linkages from night-shifted data against 1,544 real ones; year-shifted cross-opposition control 0 of 1,193 pairs"
  - label: searched for new objects
    value: "none found among 1,870 ITF linkages (2,967 cross-opposition pairs)"
    dim: "about two-thirds of true pairs of 3-night arcs fit, so this is not a strict limit"
viewer_data:
  export_pill: "7 catalogued main-belt asteroids linked to ITF tracklets · lead: 2017 QF85, recovered after 9 years"
  el:
    a: 2.656838697
    e: 0.276639072
    i: 12.563747
    node: 284.875762
    peri: 42.032706
    M0: 24.392377
    n: 0.2275916328
    epoch: 2461200.5
  obs_jd:
    - 2457996.5
    - 2458072.5
    - 2461381.7374
    - 2461383.774214
    - 2461388.772133
  orbits_file: findings/code/copernicus-itf-asteroid-links-2026/catalog.csv
reproduce:
  command: "python3 findings/code/copernicus-itf-asteroid-links-2026/joint_fit.py --help"
  files:
    - path: findings/code/copernicus-itf-asteroid-links-2026/catalog.csv
      label: "The seven links: tracklets, stations, joint-fit rms, decoy counts, catalogued arcs and orbits"
    - path: findings/code/copernicus-itf-asteroid-links-2026/itf_tracklets.txt
      label: "All 73 ITF observation lines of the 21 tracklets (MPC 80-column format, file of 2026-12-18)"
    - path: findings/code/copernicus-itf-asteroid-links-2026/itf_parse.py
      label: "ITF parser"
    - path: findings/code/copernicus-itf-asteroid-links-2026/link_window.py
      label: "Within-opposition tracklet linking"
    - path: findings/code/copernicus-itf-asteroid-links-2026/identify_fit.py
      label: "Screen of linkages against MPCORB two-body predictions"
    - path: findings/code/copernicus-itf-asteroid-links-2026/joint_fit.py
      label: "Joint find_orb fit of a linkage with a catalogued body's MPC astrometry, plus decoys"
    - path: findings/code/copernicus-itf-asteroid-links-2026/fo_run.py
      label: "find_orb wrapper (checks that every input line was used)"
    - path: findings/code/copernicus-itf-asteroid-links-2026/horizons_check.py
      label: "JPL Horizons offset check"
    - path: findings/code/copernicus-itf-asteroid-links-2026/crosslink.py
      label: "Cross-opposition pairing and its year-shifted control"
  repo: null
  data_inputs: "MPC Isolated Tracklet File https://minorplanetcenter.net/iau/ITF/itf.txt.gz; MPC observations of each designation; MPCORB; find_orb"
credit:
  observed_by: "MPC stations F51, F52 (Pan-STARRS), G96 (Mt. Lemmon), V00 (Kitt Peak-Bok), W84 (CTIO DECam), O18, R48"
  measured_by: "the observing surveys, as submitted to the MPC"
  found_by: "Mihir Wadekar (@mw2000), with AI agents (Amp)"
data:
  survey: "MPC Isolated Tracklet File"
  release: "itf.txt.gz of 2026-12-18 06:27 UTC"
  usage_rules: "public MPC astrometry"
known_check:
  date: "2026-12-18"
  sources:
    - "MPC ITF of 2026-12-18 06:27 UTC (all 73 lines still unattributed)"
    - "MPC query-identifier API (no secondary designations)"
    - "JPL SBDB (no linked designations; last observations as listed)"
    - "Skydex repository (designations, packed forms and trksubs)"
    - "arXiv"
  result: "None of the seven links had been made in the MPC ITF, MPC identifications, JPL SBDB or Skydex."
reported_to: "not yet"
---

## Plain-language summary
Telescopes report thousands of short asteroid sightings that nobody has matched to a known object yet. We matched 21 of them to seven catalogued asteroids, finding two that had been lost for years and earlier sightings of three others, which turns guessed orbits into firm ones.

## Introduction
Main-belt asteroids discovered on short arcs drift away from their predicted positions and get lost, while new sightings of them sit unmatched in the MPC Isolated Tracklet File. Linking the two pins down orbits that a single short arc cannot.

## Methods
We linked ITF tracklets within each opposition (2020-2026), then compared each linkage with MPCORB two-body predictions within 0.5 degrees and joint-fitted every plausible pair with find_orb, counting a fit only when every observation line was used. Each identification was tested against every other linkage within 45 days (decoys), and the linking step against a control with each night shifted in RA.

## Results
Seven bodies fit with all observations at 0.10-0.26 arcsec rms, no worse than each body's own astrometry, and no decoy fits any of them. The night-shifted control gave 0 linkages against 1,544 real ones.

## Discussion
These are recoveries, precoveries and one identification of catalogued asteroids, not new objects, and the MPC's own processing may make the same links soon. The search for unknown multi-opposition objects among the same linkages found none, at a sensitivity of about two-thirds; 110 of 13,354 identification fits timed out and are untested. The astrometry here has not been submitted to the MPC.
