# Searching 18 years of Fermi-LAT data for a nearby evaporating black hole drifting past

**Result: no candidate.** The unscrambled sky was searched once with a rule frozen in advance (`ANALYSIS_PLAN.md`).
99% limit on the local explosion rate: **823 per pc^3 per yr** (95%: 536), hot channel, assuming the flyby population in
`endtoend.py`. Efficiency was measured by injecting 400 flybys into the unscrambled sky: 11 pass, against 14 in a scrambled sky.

| 99% limit (pc^-3 yr^-1) | |
|---|---|
| LHAASO | 181 |
| **This search** | **823** (588-1169 from counting error on 11 recoveries alone) |
| Fermi-LAT 2018 (arXiv:1802.00100, 4 yr, 3FGL sources) | 7,200 |

Not included in the 823: systematics on exposure (the model overpredicts counts up to ~2x at the highest energies; injected signals
are scaled down to match), emission model, and velocity/density assumptions. Injections used the same seed as validation sky 33.

**Bursts are the dominant background.** At the same score threshold (TS > 75), 12 scrambled skies give 0 track clusters and the
real sky gives 84, traced to 13 bursts, mostly gamma-ray bursts. Two post-fit tests remove all 84 (`r1`: score left after deleting
the best 1 degree of path; `gof`: photon arrival times against the fitted light curve), at the cost of about 60% of the flybys
found (34 -> 14 in the scrambled sky, 34 -> 11 in the real one).

## What is and is not new
- Not new: searching Fermi data for moving PBHs (1802.00100), or an all-sky moving-source search (2610.14058, steady sources).
- Not new: noting that flares can mimic motion. 1802.00100 reports it, with a solar-flare false positive and photon weights as
  mitigation. 2610.14058 states that scrambling removes variable sources and leaves uncatalogued ones untested. It links yearly
  clusters, so a single short burst may affect it far less than this search. We have not tested that.
- Apparently new, from a limited literature check: one likelihood for motion, brightening and spectrum over 18 yr; injected-flare
  validation; the measured size of the burst background; the timing test.

---
# Phase 1 record: flyby search: can Fermi-LAT find a nearby evaporating black hole drifting past?

**Verdict: the gate was not met.** The gate was blind reach within 2x of the ideal forecast. Blind reach is 2.7x short
(68% counting range 2.3-3.3). (Written before the discovery search above.)

959 weeks of LAT data (SOURCE class, 1-500 GeV, 62% of the sky after masking), time-scrambled, with simulated flybys injected.
"N/ndot" is expected detections per unit explosion rate (pc^3 yr); limits assume zero candidates. Detection bar TS > 65.

| | N/ndot | short of ideal | 99% limit (pc^-3 yr^-1) |
|---|---|---|---|
| Ideal forecast | 4.30e-2 | 1 | 107 |
| Score at the known true track, all sources | 2.33e-2 | 1.8 | 198 |
| Same, T > 1 GeV only | 1.81e-2 | 2.4 | 255 |
| **Blind search, hot channel** | **1.60e-2** | **2.7** | **288** |
| LHAASO (published) | | | 181 |

- Blind recovery above the bar: T > 8 GeV 24/24; 3-8 GeV 5/6; below 3 GeV 0/15.
- The bar comes from ONE null sky (max TS 61.8). It needs many more before any real search.
- "Found" means within 0.7 deg for 25% of the active time. A stricter 0.5 deg / 50% match gives 1.40e-2 (3.1x short).

## Known problems
- **Cold sources (T < ~0.5 GeV) are not usable yet.** Below 3.5 GeV the static-sky term uses a map coarser than the PSF. Fits that
  drift to T < 0.3 GeV score up to 258 on a null sky. The all-source row above includes such sources, so treat it as optimistic.
- The cool tiers and a window-growing fit were tried and rejected: the latter scored up to 721 on a null sky.
  Commit 3ba2122 contains the cold starting points that cause this; do not use its fit.
- Exposure model overpredicts counts by up to ~2x at the highest energies, cause unknown. Injected signals are scaled down to match.
- The hot full-archive runs predate the faster pair search (identical scores verified on 2.6 yr) and were not repeated with it.

## Reproduce
`fetch.py` -> `response.py` -> `data.py store.npz` -> `endtoend.py 21 400 300 inj.pkl` and `endtoend.py 22 0 300 null.pkl`.
Data lives outside the repo (`/home/user/latdata`). `results/` holds logs and `summary.txt`.
