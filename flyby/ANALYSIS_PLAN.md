# Discovery search: analysis plan and outcome

## CORRECTION to the limit (written before the corrected injections were run)
The "exposure overpredicts by up to 2x" problem was a bug in the background map, not the exposure. `build_background` smooths
point sources in harmonic space; the sharp high-energy PSF rings and negative ripples are clipped to positive, so the stored map
is up to 2x too bright (`results/diag_background_map.py`). `norm` absorbed that, and was then wrongly applied to signals too.
Check independent of the diffuse map: photons from nearby blazars over the nominal-response prediction are 0.91, 0.98, 1.01, 1.00
at 3-12, 12-31, 31-77, 77-197 GeV and 0.84 above (`results/diag_nearby_vs_distant.py`); distant blazars drop to 0.27 above 197 GeV,
as expected from absorption by extragalactic background light.

The search, rule and single unblinded result stay exactly as they are: the score uses the same map for scrambled, flare and real
skies, so its calibration holds, though it is not optimal. Only the injected flybys were too faint. Final limit, fixed now:
flyby seeds 33, 34, 35, 36 (400 each) injected into the unscrambled sky at nominal response, pooled, whatever they give.
Exposure systematic: 10%.

**Result: 14, 12, 10, 10 pass; 46 of 1,600; N/ndot = 5.8e-3; 99% limit 792 (counting 687-934).** Supersedes 823 below.

## OUTCOME (25 Dec 2026): no candidate passes
The unscrambled sky was searched once with the frozen rule. 169 clustered fits, 111 with TS > 75 in 84 clusters, **0 pass**
(37 pass the path test, 13 the timing test, none both). No tier reached the 1,200 cap (190, 241, 490).
Final limit, from flybys injected into the unscrambled sky (`results/inject_real.py`, `final_limit.py`): 11 of 400 pass,
N/ndot = 5.6e-3, **99% limit 823 per pc^3 per yr**, counting-error range 588-1169. The scrambled-sky value was 647.

A search with thresholds from scrambled skies alone would have reported 84 clusters above TS 75, where 12 scrambled skies gave
none. After unblinding, each was traced to the densest burst of arrival on its track (`results/real_bursts.py`): 13 bursts.
- Eight gamma-ray bursts, matched in time and position to published detections: 130427A (21 clusters), 131231A (13), 260924A (11),
  090902B (10), 221023A (5), 160625B (5), 250706B/C (5), 090926A (3).
- GRB 250919A (1): matches in time; position checked only against a coarse 2-degree localization.
- Nova V462 Lupi, 2025 (2), ATel 17249.
- Fermi J1443+7152, new source, May 2026 (5), ATel 17773: matched by name and date only, circular not read.
- 4FGL source NVSS J154442+501711, a BL Lac, 2019 (2): positional match only.
- RA 332.95, Dec +33.21, about Aug 2025, TS 75.2 (1): no counterpart found in a brief search. It fails the rule.
Being within 1 degree of a variable catalogued source is NOT evidence: 72 of 84 tracks are, against 81% of the same tracks
randomly rotated. The planned masking test would have needed that control; it was not needed since nothing passed.

## FROZEN: version 2 passed validation (committed before the unscrambled sky was searched)
- Flare 43, all 1,707 clustered fits finalized: 0 pass. Scrambled skies 101-112: 0 pass (highest TS 70.1).
- Sensitivity from flyby 33: 14 of 400 injected flybys pass, N/ndot = 7.1e-3, 99% limit 647 per pc^3 per yr if nothing
  passes (Poisson error on 14 is about 27%, before systematics). The two tuning skies give 12 and 8.

### The one real run
`discover.py real 0 OUT 1`, then `finalize.py real 0 OUT FIN`. The trailing 1 only raises the cap from 400 to 1,200
candidate tracks per tier, as in the flare and flyby skies; the scrambled skies stayed under 400 after the cut.

### Interpretation, fixed in advance
- Rule: TS > 75, r1 > 30, gof < 40. Passing fits in one cluster count once.
- A passing cluster is a *candidate*, not a discovery. Simulated flares were single bursts, so repeated flaring by real
  sources is an untested background.
- Test for each: delete photons within 1 degree of every 4FGL-DR4 source with Variability_Index > 24.7 or an AGN class
  (bll, fsrq, bcu, agn, rdg, any case), and rescore the same track. TS < 30 left: attributed to catalogued sources.
  Otherwise: unexplained, needing an independent analysis before any claim.
- The limit counts every passing cluster, attributed or not (99% Poisson upper limits: 4.61 for 0, 6.64 for 1, 8.41 for 2).
- 647 assumes the real sky is as searchable as a scrambled one. After the run, the flyby-33 population is injected into
  the unscrambled sky and the efficiency remeasured. The final limit uses that number. If a tier hits the 1,200 cap,
  that is reported.
- Everything with TS > 75 is summarised, pass or fail. No rule changes after this commit.

## Outcome of version 1: FAILED validation (24 Dec 2026)
Finalizing all 1,699 flare-42 fits, 3 passed (two flares; the random audit of 400 had shown 0). Criterion 1 fails, so
the real sky was not searched. In each leak the fit puts the explosion just after a flare, so the flare passes as the
final brightening, and noise along the rest of the track supplies r1 = 19-26. Scrambled skies alone reach r1 of 35-44.
Flyby 32 also gave N/ndot = 5.1e-3 (10 flybys), against 8.7e-3 (17) on the tuning sky.
Scrambled sky 105 reached TS 68.2, close to the bar of 70.

## Version 2 (tuned on pairs 1 and 2; committed before pair 3 was generated)
TS > 75, r1 > 30, gof < 40. Validation is as in version 1 but on new skies flare 43 and flyby 33, with every clustered
flare fit finalized, plus scrambled skies 101-112. Same go/no-go criteria. Sensitivity is quoted from flyby 33.
This is the last planned rework: if version 2 leaks, the search as designed is reported as not ready.

Everything below is version 1 as originally committed.

Status: **provisional, not frozen.** The unscrambled sky has not been searched. This file was committed before any
result from the validation pair (flyby 32, flare 42) existed.

## Rule (chosen on simulated pair 1: flyby 31, flare 41, scrambled skies 101-104)
A candidate from `discover.py` + `finalize.py` is a detection only if, after polishing:
- TS > 70 (scrambled-sky maxima so far: 60.5, 64.5, 59.0, 60.1)
- r1 > 15 (TS left after deleting the best 1-degree stretch of path)
- gof < 40 (largest excess of arrived over predicted signal in any time window)

On pair 1 this keeps 17 injected flybys (32 have TS > 65 before the flare tests), N/ndot = 8.7e-3, and passes
0 of 400 randomly audited flare-sky fits. The full set was 1,597 fits, so 0 of 400 only bounds leaks at about 12 (95%).
The sample was also used to choose the rule, so 17 is slightly optimistic.

## Validation (pair 2, not used for tuning)
Go only if both hold:
1. No flare-sky fit passes, with **all** clustered fits of flare 42 finalized, not only the random audit of 400.
2. No scrambled sky among 101-112 has a candidate that passes.
Otherwise the real sky stays unsearched and the rule is reworked on fresh simulations.
Sensitivity is quoted from flyby 32, not flyby 31.

## Real sky
Set `"frozen": true` in `FROZEN.json`, commit, run once, report every candidate with TS > 50 whether or not it passes.
If nothing passes, the 99% limit is 4.61 / (N/ndot); at the pair 1 value that is about 530 per pc^3 per yr,
weaker than LHAASO's 181.
