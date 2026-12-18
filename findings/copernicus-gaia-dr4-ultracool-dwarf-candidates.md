---
id: copernicus-gaia-dr4-ultracool-dwarf-candidates
name: Gaia DR4 6307088967993441280 + 1
batch_count: 2
short_description: "Two faint red dwarfs about 46 pc away that Gaia measured for the first time in DR4, likely early L dwarfs"
claim: "Gaia DR4 6307088967993441280 (plx 22.01 +- 0.39 mas, M_G 16.45) and Gaia DR4 2385829907449050368 (plx 21.34 +- 0.92 mas, M_G 17.22) are candidate new ultracool dwarfs within 50 pc, about spectral type L0-L1 from G - J, J - Ks and M_J. Gaia DR3 had only two-parameter solutions for both, and neither appears in SIMBAD, Skydex, the UltracoolSheet, the 20 pc census, Backyard Worlds, SPECULOOS, Reyle 2018, Smart 2019 or Rothermich 2024 (checked 2026-12-18). Neither has a spectrum."
claim_type: new discovery
status: candidate
kind: ultracool dwarf candidates
uat:
  - Brown dwarfs
  - L dwarfs
  - Astrometry
  - Solar neighborhood
moving: false
discoverer: "Mihir Wadekar (@mw2000), with AI agents (Amp)"
discovered_date: "2026-12-17"
viewer: sky-cutout
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 36
  survey: auto
  blink_surveys: ["dss2", "ps1", "legacy", "unwise"]
  scale_label: null
  figure: null
  figure_caption: null
coords:
  ra_deg: 224.123028
  dec_deg: -15.865909
  epoch_mjd: 57936.375
identifiers:
  - "Gaia DR4 6307088967993441280"
  - "2MASS J14562928-1551563"
  - "CWISE J145629.50-155157.2"
  - "Gaia DR4 2385829907449050368"
  - "2MASS J23115693-2237431"
  - "CWISE J231156.87-223745.7"
summary_rows:
  - label: "6307088967993441280"
    value: "plx 22.01 +- 0.39 mas (45.4 pc), G 19.74, M_G 16.45, M_J 11.74"
    dim: "RA 224.123028, Dec -15.865909 (J2017.5); pm 175.2, -50.9 mas/yr; RUWE 1.06; Gaia DR2 plx 21.64 +- 0.81"
  - label: "  colours"
    value: "G - J 4.71, J - Ks 1.25, W1 - W2 0.22; about L0"
  - label: "2385829907449050368"
    value: "plx 21.34 +- 0.92 mas (46.9 pc), G 20.57, M_G 17.22, M_J 12.39"
    dim: "RA 347.986972, Dec -22.629463 (J2017.5); pm -42.2, -154.1 mas/yr; RUWE 1.11"
  - label: "  colours"
    value: "G - J 4.83, J - Ks 1.32, W1 - W2 0.21; about L1"
  - label: motion check
    value: "2MASS counterparts 0.10 and 0.06 arcsec from the DR4 position moved back to 1998"
    dim: "CatWISE2020 counterparts within 0.1 arcsec at 2015.4"
  - label: Gaia DR3
    value: "two-parameter solutions only (no parallax) for both"
  - label: null control
    value: "about 1 spurious survivor expected among the search's 9 candidates"
    dim: "negative-parallax mirror of 728,632 sources"
  - label: status
    value: "photometric and astrometric candidates; no spectrum"
viewer_data: {}
reproduce:
  command: "python3 findings/code/copernicus-gaia-dr4-ultracool-dwarf-candidates/verify.py"
  files:
    - path: findings/code/copernicus-gaia-dr4-ultracool-dwarf-candidates/verify.py
      label: "Re-derives the astrometry, DR3 status, and motion-corrected 2MASS and CatWISE matches from public TAP services"
    - path: findings/code/copernicus-gaia-dr4-ultracool-dwarf-candidates/verify.json
      label: "Output of verify.py"
    - path: findings/code/copernicus-gaia-dr4-ultracool-dwarf-candidates/candidates.csv
      label: "The two candidates with every selection quantity"
  repo: null
  data_inputs: "Gaia DR4 gaia_source (gea.esac.esa.int TAP), Gaia DR3/DR2, 2MASS PSC and CatWISE2020 (IRSA TAP)"
credit:
  observed_by: "Gaia (ESA), 2MASS, WISE/NEOWISE"
  measured_by: "Gaia DPAC, CatWISE2020 (Marocco et al. 2021)"
  found_by: "Mihir Wadekar (@mw2000), with AI agents (Amp)"
data:
  survey: "Gaia, 2MASS, CatWISE2020"
  release: "Gaia DR4"
  usage_rules: "public"
known_check:
  date: "2026-12-18"
  sources:
    - "Skydex (repository, merged findings and open pull requests, by ID, name and position)"
    - "SIMBAD (CfA mirror, 15 arcsec cones)"
    - "VizieR cones; UltracoolSheet, 20 pc census, Backyard Worlds, Kirkpatrick 2024, Meisner 2020, Gaia DR3 UCD lists"
    - "SPECULOOS target list (Sebastian+2021), Reyle 2018, Smart 2019, Rothermich 2024, Brooks 2024"
    - "OpenAlex and Zenodo records since 2026-12-01 by Gaia, 2MASS and CatWISE names"
  result: "Not previously reported. Gaia DR4 6307088967993441280 had a Gaia DR2 parallax (21.64 +- 0.81 mas) but appears in no ultracool dwarf list checked."
reported_to: "not yet"
---

## Plain-language summary
Gaia's newest data release measured distances for many faint, very red stars it could only place on the sky before. Two of them turn out to be about 150 light-years away and far too faint for normal stars at that distance, so they are probably L dwarfs: the coolest stars or the warmest brown dwarfs.

## Introduction
Gaia DR3 gave many faint, red sources only a position, with no parallax. DR4 adds parallaxes for some of them, so it can reveal ultracool dwarfs within 50 pc that the parallax-based nearby censuses missed. Skydex already lists one such find (gaia-dr4-l-dwarf-j1845-1758).

## Methods
We searched all 1,009,978 Gaia DR4 sources with parallax above 20 mas at S/N above 8 using cuts fixed in advance: M_G at least 15, G - RP at least 1.2, clean astrometry (RUWE, IPD), tangential velocity at least 5 km/s, no DR3 parallax placing the source within 50 pc, and a CatWISE2020 counterpart with matching proper motion and G - W2 in the known ultracool locus. Survivors were matched against 52,469 known objects with the proper motion applied. The same cuts on the negative-parallax mirror (728,632 sources, pure astrometric failures) leave 1 survivor, so about 1 of the search's 9 final candidates could be spurious. These two are the strongest: the best parallaxes, 23-26 visibility periods, and no DR4 unreliable-astrometry flag.

## Results
For both, 2MASS finds a counterpart 0.06-0.10 arcsec from the DR4 position moved back to 1998, against several arcsec without the motion, so the DR4 proper motion holds over 19 years. G - J, J - Ks and M_J match UltracoolSheet L0-L1 dwarfs. Gaia DR2 independently measured 21.64 +- 0.81 mas for 6307088967993441280.

## Discussion
The motion confirms each source is a nearby high-proper-motion object, but the parallax rests on Gaia alone, and only a spectrum can fix the spectral type. The IPD cuts reject sources in crowded fields, so the search misses ultracool dwarfs in the Galactic plane, including the Skydex control J1845-1758. The other seven candidates from the search are weaker and are held back.
