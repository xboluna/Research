# Flyby search, phase 1: can Fermi-LAT find a nearby evaporating black hole drifting past?

**Verdict: the gate was not met.** The gate was blind reach within 2x of the ideal forecast. Blind reach is 2.7x short
(68% counting range 2.3-3.3). The real, unscrambled sky has not been searched.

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
