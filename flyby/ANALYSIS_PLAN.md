# Discovery search: analysis plan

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
