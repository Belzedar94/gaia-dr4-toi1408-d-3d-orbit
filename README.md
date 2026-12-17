# TOI-1408 d | What a rise in 2027 could tell us

**P2 revision 3, 17 December 2026, local review copy.** At mid-2027 the split-TRES short orbit predicts a median rise of 236 m/s from 2024.45. The fitted cubic predicts 241 m/s. A measured rise could challenge declining long orbits while leaving a trend viable. Freeze the competing predictions at the observing times and verify the instrument tie before interpreting the change.

The proposed **B · E2 · [OBJ]** applies to a conditional constraint on an already reported companion and its observing test. A unique orbit, mass or orientation remains E1. The comparison across branches awaits independent review of v3.

Read the [scientific report](SCIENTIFIC_REPORT.md), especially [the velocity experiment](SCIENTIFIC_REPORT.md#10-a-velocity-experiment-that-can-fail), [data provenance](DATA_PROVENANCE.md), [adversarial checks](RED_TEAM_AUDIT.md) and [replay record](REPLAY_AUDIT.md). The calculations require no sibling directory, web service or cached posterior.

## What changed in v3

- The [14,224 refits](tables/profile_restarts.csv) cover 204 fixed-period cells and 17 short searches. Each [profile](tables/orbit_profiles.csv) takes the largest refitted likelihood. Split B7.3 reaches ℓ = −1293.8839993 at Ω ≈ 0°. Shared ground-only B40 reaches ℓ = −1045.401320. Both improve on the previous constrained fits.
- For comparison with the audit, `delta_ll` subtracts `reference_R2_short_ll`, reconstructed from the same data. **Use `delta_ll_vs_best_short` for within-v3 comparisons.** Optimizing the short reference also improves its fit. Split B7.3 gives −34.176762 and −34.183366 respectively. Both round to −34.18.
- The [B40 support table](tables/B40_angular_support.csv) covers twelve 30° sectors for each of `split` and `FF_split`. Both samplers perturb ω★ over the full turn and correct the weights for the angular proposal. All sectors have valid samples in each of four replicates. The full 49 yr, 150° test point has positive proposal density in both.
- [Predictions](tables/predictive_rv.csv) pair each orbital window with matching fixed-clock quadratic and cubic point estimates. [Coefficients](tables/trend_rivals.csv) use years from 2021.5. The trend estimates have no uncertainty interval here.

## Reproduce from minimal inputs

In an empty work directory copy only the complete `data/` directory and `scripts/verify_offline.py` at their original relative paths. Use the Python 3.12.0 Windows AMD64 environment in [environment_manifest.json](environment_manifest.json) with [these package versions](requirements_pinned.txt). From that work directory run

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:PYTHONHASHSEED = '0'
& 'C:\Users\djime\Documents\ChatGPT\Claudestronomy 2\.venv\Scripts\python.exe' -B -W error::RuntimeWarning scripts/verify_offline.py --bundle-dir .
```

The verifier uses nine worker processes and fixed random streams. Allow several minutes. Its first pass validates input syntax and consistency. It reconstructs the series, controls and spectra, fits models, simulates and renders, then validates all JSON again. In an existing copy it checks [input hashes](inputs_manifest.json) before replacing the generated products. Compare all 33 generated files to the output hashes in [REPLAY_AUDIT.md](REPLAY_AUDIT.md). The five Markdown documents and [whole-package manifest](manifest.sha256) are authored review material. The manifest covers every file except itself. Exact rendering was tested in the recorded environment only.

## Guide to the tables

| Question | Start here |
|---|---|
| What entered each fit? | [Row ledger](tables/rv_ledger.csv), [counts](tables/rv_reconciliation.csv), [TRES spectra](tables/tres_calibration.csv), [transit means](tables/al_transit_gls.csv), [outer RVs](tables/rv_outer_series.csv) |
| Could the signal be a trend or a star? | [Orbit profiles](tables/orbit_profiles.csv), [trend rivals](tables/trend_rivals.csv), [stellar alternatives](tables/luminous_profiles.csv), [summary](verification_summary.json) |
| Which errors depend on the assumed period? | [Intervals](tables/conditional_intervals.csv), [joint MAP](tables/joint_MAP.csv), [importance diagnostics](tables/importance_diagnostics.csv), [replicates](tables/replicates.csv), [draws](tables/orbital_draws.csv) |
| What failed? | [Held exposures](tables/holdout_posterior.csv), [blind target](tables/blind_target.csv), [all simulations](tables/blind_injections.csv), [rates](tables/blind_rates.csv) |
| What can a new season decide? | [42 forecasts](tables/predictive_rv.csv) give latent and noisy RV differences with a common reference. |

`joint` uses the complete MRT and RVS with one TRES zero point. `split` adds a separate early offset. `ground` drops RVS only. `FF` adds the 18 eligible FFOREST velocities. `drop` removes the early TRES pair, `white` removes block covariance, `osc_free` changes the clocks and releases inner coefficient priors, `cRV` changes the clock for c, `status` keeps only nominal RVS statuses and `hold` reserves the 67 later ground observations. The same names combine these choices. In `joint_MAP.csv` the numbered velocity coefficients follow alphabetical series order, then the optional TRES step, then the six inner basis terms in report §4. Blank CSV cells denote an inapplicable quantity. Original archive strings are preserved.

## Figure guide

1. [Astrometry and velocities](figures/fig1_toi1408_d_astrometry_and_rv_orbit.png). A shared-zero-point example. The dashed segment lies outside the astrometric baseline. Sky dots are model positions at transit epochs. Actual AL measurements enter through their projections. Blue diamonds identify the 67 recovered velocities.
2. [Conditional posteriors](figures/fig2_toi1408_d_bayesian_posteriors_and_sensitivity.png). Separate colours identify node families. Circles and crosses distinguish marginal medians and joint maxima. The cumulative curves compare a lower bound with the full directed angle. In panel d, thin and thick intervals show the central 95% and 68% for simulated HARPS-N differences. Crosses give the latent orbital change at the joint MAP. Triangles give the two fixed-clock trends.
3. [Imaging and proper motion](figures/fig3_toi1408_d_luminous_binary_veto_and_ao.png). Shading identifies the uncalibrated inner region. Two nearly coincident low-mass solutions lie inside it. The ellipses belong to individual releases with overlapping epochs.
4. [Controls and blind recovery](figures/fig4_toi1408_d_empirical_null_controls_and_injection_recovery.png). Crosses retain misses, rings flag weak intervals or fits, and the shaded region gives the unresolved comparison. The target lies inside that region.

No external release, priority registration or observer contact forms part of this package.

