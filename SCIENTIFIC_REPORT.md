# TOI-1408 d | An orbital constraint and a test for 2027

**17 December 2026 | Local P2, revision 3 | Proposed B · E2 · [OBJ] for the conditional measurement.** The existence of a single shared orbit with a specific mass and orientation remains at E1.

## 1. What the observations decide

The 700 Gaia DR4 along-scan (AL) measurements establish curvature. The complete 520 ground velocities and 34 valid Gaia RVS velocities admit a short three-dimensional orbit with a primary semiamplitude near 200 m/s. Its period and mass depend on whether two early TRES velocities share the late zero point. When their zero point floats, independently curved sky and velocity tracks compete with the shared orbit. Two families of long orbits also survive. A new measurement of the change in velocity from the 2024 baseline tests the short-period interpretation directly. At mid-2027 the split short orbit predicts a median rise of 236 m/s. A fitted cubic predicts 241 m/s. A rise alone cannot distinguish the two.

The contribution is a joint 1D-AL and complete ground-RV constraint on an **already reported companion**, with an explicit calibration experiment, alternative fits and frozen predictions. This addresses Peter Gao's hot-Jupiter-companion search and David Nataf's nearby-host search through the same system at about 140 pc. Both are SkyDex /hunts. All numbers refer to the host Gaia DR4 2275130045974715904. The two search contexts provide no additional evidence.

### Credit and limits of novelty

| Prior record | What was already known |
|---|---|
| [Korth et al. 2024, §3.3, p. 6](https://arxiv.org/pdf/2407.17798#page=6) | Tentative Keplerian near 2530 d, K = 195 ± 4 m/s, mass scale 14.6 ± 0.3 M_Jup and e = 0.35 ± 0.02, sensitive to the early TRES pair. The predicted DR4/DR5 signature was 0.364 mas. |
| [Baluev 2026, Table 2, p. 18](https://arxiv.org/pdf/2610.02434#page=18) | Explicitly named companion d. With circular motion and imposed coplanarity at i = 82.21°, the mass was 48 (+∞/−25) M_Jup and P = 6600 (+∞/−2500) d. The missing upper limits matter. |
| [ESA Gaia DR4, nss_acceleration_astro](data/archive/acc.csv) | JerkColour, significance 19.13, solution 4329405996008423489. The archive already identified astrometric curvature. The two-body orbit and exoplanet candidate queries in this snapshot were empty. |
| [Espinoza-Retamal et al. 2026](https://arxiv.org/pdf/2612.06423) | Joint DR4 and velocity analysis in 17 transiting hot-Jupiter systems. A difference of line-of-sight inclinations sets a lower bound. Inferring a population distribution and measuring a particular inner node are different problems. |
| [SkyDex outer giants](https://github.com/macrogrants/skydex/blob/13dab0b9bd1ec89c7ee23ef0e6d87d5fea751b32/findings/gaia-dr4-hot-jupiter-outer-giant-companions.md), [target row](https://github.com/macrogrants/skydex/blob/13dab0b9bd1ec89c7ee23ef0e6d87d5fea751b32/findings/code/gaia-dr4-hot-jupiter-outer-giant-companions/vetted_hj_accelerators.csv) and [known-host census](https://github.com/macrogrants/skydex/blob/13dab0b9bd1ec89c7ee23ef0e6d87d5fea751b32/findings/code/gaia-dr4-known-planet-hosts-census/census_hosts.csv) | TOI-1408 was already RV_TREND_CONFIRMED, significance 19.13, 78 transits after the multi-peak cut, Δχ² about 394 and a 13.03 M_Jup minimum scale at 5 AU. The census lists JerkColour. Our AGIS selection keeps 79 transits. |

The [search log and data provenance](DATA_PROVENANCE.md) specify dates, alias coverage and unsuccessful queries. This analysis claims neither discovery nor naming priority.

## 2. Recovering the velocity baseline

The MRT reader follows the table delimiter and parses three numeric fields plus the entire remaining label. It accepts both sides of any calendar boundary. [Series reconciliation](tables/rv_reconciliation.csv) checks raw = used + excluded, with the maximum BJD and reasons. [Every exposure](tables/rv_ledger.csv) can be traced to the input. All **520/520** rows from 11 labelled RV series (including hardware/calibration splits) enter the main fit, through BJD **2460480.62579708**. The restored rows comprise 32 HARPS-N, 29 McD HJST, five TRES and one SOFIE.

**Historical failed prediction.** On the 67 omitted measurements the frozen v1 short solution in [R1 §4.1](../ASTRA_AUDIT_TOI1408_D_R1.md) gave χ² = **304.53**. HARPS-N contributed 220.36, McD HJST 82.69, TRES 1.44 and SOFIE 0.04. Those were extrapolations with fixed fitted offsets and jitters, without the parameter covariance of a predictive distribution. The scalar is retained as historical evidence. The new retrospective forecast below uses a separately refitted model and keeps those data out of its training fit.

[Galazutdinov et al. 2023, Table 1](https://arxiv.org/pdf/2309.03009#page=2) supplies a separate sensitivity experiment. Of 19 FFOREST velocities the flagged in-transit BJD 2459798.36145 is excluded. The other 18 receive their own intercept and noise scale. All four ground selections can be examined with RVS or with RVS completely removed. Ground-only here refers to the velocities. All comparisons retain the same 700 AL samples unless explicitly described as a control.

**The TRES clock and velocity scale.** The campaign often called “2020” comprises two UTC observations on **2019-12-06 and 2019-12-13**. After a gap of about 550 d there are 16 observations in 2021 to 2024. [Independent extraction](tables/tres_calibration.csv) of 18 reduced ExoFOP spectra uses 26 orders, barycentric corrections, a common log-wavelength scale and a June 2024 reference. The correlation with the tabulated velocities is 0.988. The early pair spans 421 versus 366 m/s. Mean differences relative to June are about +85 and +87 m/s for the early pair and 2021, respectively. Template shape, extraction and barycentric conventions can all affect this comparison. It checks the variability and scale without establishing the stability of an absolute zero point. We therefore allow a free early offset with a common TRES jitter, retain a shared-offset control and remove the early pair in a further test.

## 3. Astrometric sign, covariance and controls

For scan angle ψ the model is **AL = Δα* sin ψ + Δδ cos ψ**. East includes cos δ. Times in Julian years from J2017.5 are (obs_time_tcb + obs_time_bary_corr)/(31557600 × 10⁹) − 7.5. The verifier re-solves the [fresh HD 209458 control](data/gaia_dr4_epoch_astrometry_hd209458_cal.csv) before fitting the target. For 616 CCD observations it obtains χ² = 688.397 versus 688.387 in the archive, parallax 20.74996 versus 20.75012 mas and proper motion (+29.7354, −17.9221) mas/yr. The signed solution fixes the convention. The catalogue derivatives and their significance do not enter the orbit fit.

The formal design has columns sin ψ, cos ψ, parallax factor, t sin ψ and t cos ψ. Acceleration adds the two projections multiplied by t²/2. Jerk adds t³/6. The respective χ² values are 1207.279, 800.853 and 794.404. The acceleration vector is (−0.13331, +0.04738) mas/yr² with correlation −0.196. Using its full 2 by 2 covariance C gives the joint Wald radius √(aᵀ C⁻¹ a) = √406.425 = **20.16**. With the fit residual scores summed by transit, a sandwich covariance and the finite-sample multiplier (79/78)(699/693), the radius is **18.65**. These radii describe a two-parameter contrast. Neither is a survey false-alarm probability.

[Leaving one transit out](tables/al_leave_transit_out.csv) keeps the training gain above 361.9, with positive held-out gain in 63 of 79 tests. The largest Δχ² among [16 selected comparison stars](tables/empirical_null_controls.csv) is 8.76. The largest among [500 transit-level residual sign flips](tables/block_null.csv) is 11.46. Both checks concern acceleration alone. Selection for quiet controls and symmetry assumed by the flips limit their interpretation.

## 4. Model and fair comparisons

**Shared dynamics.** Use years, AU, solar masses and epoch JD 2451545.0 + 17.5 × 365.25. We fit (ln P, ln a₁, e, ω★, M₀, Ω, cos i). E solves E − e sin E = M₀ + 2πt/P. Let x = cos E − e and y = √(1 − e²) sin E, u = x cos ω★ − y sin ω★ and v = x sin ω★ + y cos ω★. With Ω measured from north through east the barycentric position of the primary in AU is

- East = a₁ (u sin Ω + v cos i cos Ω)
- North = a₁ (u cos Ω − v cos i sin Ω)
- Away = a₁ v sin i.

The receding velocity is the time derivative of Away times 4740.47046 m/s per AU/yr. Parallax is a **single** fitted coefficient multiplying the tabulated parallax factor plus the AL projection in AU. Its conditional variance follows from that column after projecting out the linear sky terms. We retain the determinant and draw the coefficient. The relative semimajor axis is [(M★ + m) P²]^(1/3) and a₁ is m/(M★ + m) times that axis. We invert this equation with 1047.5655 Jupiter masses per solar mass. Simultaneously adding π to Ω and ω★ leaves the sky coordinates invariant and reverses the outer RV. The verifier checks this symmetry, the RV derivative and the variable-projection Jacobian. The maximum discrepancies on the symmetry check are below 7 × 10⁻¹⁷ AU and 3 × 10⁻¹³ m/s.

**Inner signal.** [Korth et al., pp. 8 and 9](https://arxiv.org/pdf/2407.17798#page=8) motivate Gaussian mean clocks. The periods are 4.424703 ± 0.000001 and 2.19592 ± 0.00002 d. The midtimes are 2458740.8584 ± 0.0002 and 2458739.845 ± 0.002 BJD. Inclinations are **82.4 ± 0.2° for b** and **82.6 ± 0.3° for c**. The design for each planet scales by sin i relative to its nominal value. For b use −sin φ, cos φ, sin 2φ, cos 2φ, and for c use −sin φ and cos φ. The six regularizing means are (192, 0, 0, 0, 2.45, 0) m/s with widths (35, 16, 12, 12, 5, 5) m/s. These are working assumptions. Korth's spectra overlap the present data, so agreement with their amplitudes supplies no independent confirmation.

The profiles hold the clocks at their means. Posterior calculations vary the six clock and inclination parameters independently and integrate a common phase for anti-correlated 138 d sinusoidal displacements in the phase numerators (+8 minutes for b and −8 hours for c). This is an externally constrained proxy. It omits a full interacting transit-time solution, clock covariances and inner astrometric reflexes. Extrapolating the osculating periods 4.42587 and 2.16640 d as constant clocks with free coefficients and white noise recovers 7.320 yr and 16.42 M_Jup. HARPS-N jitter then rises to 30.1 m/s from 4.68 m/s for the correlated mean-clock model. A separate 2.1613 d c-clock test gives 7.317 yr and 15.34 M_Jup. The nominal mass prior is Gaussian, M★ = 1.312 ± 0.009 M_sun. The wider test uses the same standard-normal draws with width 0.040 M_sun. The dark-orbit likelihood in a₁ coordinates does not use this prior to force a period.

**Noise.** Within each group the covariance is diag(σ² + (1 − f)j²) + f j² 11ᵀ. A ground group is one series on one floor(BJD) night with f = 0.45. AL uses one transit with f = 0.20. RVS has f = 0. The white sensitivity sets both fractions to zero. This model permits within-night and within-transit correlations. It leaves activity over many nights and common drift across instruments unmodelled. We use 55 equally spaced log jitter values separately per series, from 1.5 to 400 m/s on the ground, 8 to 1200 m/s for RVS and 0.002 to 0.30 mas for AL. The noise fractions are scenarios. The amplitudes are uncertain. The code whitens these blocks exactly, handles linear offsets by QR and alternates the nonlinear fit with grid maximization including the noise determinant.

**Competing curves.** The null for a common orbit allows independent east and north accelerations and an unconstrained quadratic RV drift about 2021.5. A second rival adds sky jerk and permits a cubic drift. Each row below holds dates, selection, noise family, inner signal and offsets fixed across model choices while refitting their nuisance parameters. ΔBIC ≈ Δk ln N − 2 Δℓ is orbit minus rival, with N the actual CCD and RV count, Δk = 3 and 0 respectively. ℓ includes the inner regularization. Negative values favour an orbit. This is a ranking diagnostic with correlated data, grid noise parameters and poorly identified orbits. It cannot provide model probabilities.

## 5. What changes when the calibration changes

The tables use the best refitted short solution between 5.5 and 9 yr in each selection. A25 and B40 are the changes in maximized log likelihood at fixed 25 and 40 yr relative to that same selection's **v3 short maximum**. Step means early minus late TRES in m/s. A dash fixes it to zero. The right columns compare the short fit with each polynomial rival.

**Search and reference.** We refit the orbit, linear terms and 55-level jitter scales for every start before ranking the results. At each of six periods and in each of 17 selections, we cross three eccentricity, phase and tilt tracks with nodes 0°, 1°, 90°, 179° and 180° for B, and those same angles plus 180° for A. Additional starts include nearly circular and highly eccentric orbits, both directions of motion, adjacent periods and alternative noise vectors. We challenge the best fit with joint grid changes, then with adjacent levels for each noise scale and a tighter nonlinear solve. The [restart ledger](tables/profile_restarts.csv) records the starting parameters, grid indices, parent and final ℓ of 14,224 fits, including the 17 free-period short searches. Each [profile row](tables/orbit_profiles.csv) takes the largest refitted ℓ for its cell. A finite search can still miss a mode.

For direct comparison with Round 2, `delta_ll` subtracts the reproduced `reference_R2_short_ll`. The column `delta_ll_vs_best_short` subtracts the new maximum and supplies the tables here. The original starting prescription is recomputed from the measurements. It also keeps the short and tight importance proposals, retrospective prediction and blind simulation design fixed. All reported profile and MAP forecasts use the revised fits.

| Sample | Ground | RVS | P yr | M_Jup | Step | Δℓ A25 | Δℓ B40 | ΔBIC Q | ΔBIC C |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| joint | 520 | 34 | 7.224 | 15.30 | - | -4.00 | -17.74 | -36.38 | -42.40 |
| ground | 520 | 0 | 7.641 | 15.84 | - | -1.68 | -15.77 | -31.54 | -45.87 |
| split | 520 | 34 | 7.164 | 15.21 | 19.7 | -2.61 | -2.17 | 0.90 | -8.54 |
| split_ground | 520 | 0 | 7.634 | 15.83 | 1.2 | -0.85 | -2.43 | 6.73 | -10.07 |
| FF | 538 | 34 | 7.243 | 15.33 | - | -3.91 | -17.82 | -36.15 | -42.44 |
| FF_ground | 538 | 0 | 7.676 | 15.90 | - | -1.60 | -15.90 | -31.37 | -45.90 |
| FF_split | 538 | 34 | 7.180 | 15.24 | 20.6 | -2.56 | -2.28 | 1.00 | -8.68 |
| FF_split_ground | 538 | 0 | 7.665 | 15.89 | 2.0 | -0.79 | -2.52 | 6.73 | -10.12 |
| drop | 518 | 34 | 7.164 | 15.21 | - | -2.61 | -2.16 | 0.93 | -8.50 |
| white_split | 520 | 34 | 7.085 | 15.13 | 11.8 | -2.76 | -1.29 | 3.09 | -5.44 |

The split sample with RVS exposes the node dependence directly. The following masses use the nominal stellar mass. Both optimizations use exactly 1254 observations.

| Fixed P yr | Ω A ° | M A in M_Jup | Δℓ A | Step A | Ω B ° | M B in M_Jup | Δℓ B | Step B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7.3 | 289.4 | 15.39 | -0.01 | 18.3 | 0.0 | 29.98 | -34.18 | 594.6 |
| 10 | 288.1 | 19.21 | -1.38 | 40.0 | 97.4 | 59.69 | -24.48 | 1284.2 |
| 15 | 287.3 | 24.74 | -2.15 | 83.9 | 110.8 | 27.21 | -5.75 | -233.2 |
| 25 | 287.1 | 31.02 | -2.61 | 102.4 | 110.1 | 33.87 | -2.77 | -245.9 |
| 40 | 287.1 | 35.89 | -3.03 | 111.8 | 109.6 | 40.03 | -2.17 | -254.5 |
| 80 | 287.0 | 41.42 | -3.51 | 120.2 | 108.9 | 47.14 | -2.06 | -263.0 |

The split B7.3 solution reaches Ω ≈ 0° with a +594.6 m/s step. Starting from the referee's 1° orbit with the original jitter grid gives ℓ = −1351.396755 before the orbital refit and −1293.88399985 afterward. The highest value is **−1293.88399929**. That is Δℓ = −34.176762 against the R2 short reference (−1259.70723708) and −34.183366 against the stronger v3 short fit (−1259.70063344). Both round to −34.18. The 10 yr B solution is interior at Ω = 97.36° and e = 0.922, with an even larger offset. Neither is competitive with the short A fit.

Shared ground-only B40 reaches ℓ = −1045.401320 at Ω ≈ 0°. Its Δℓ is −15.765408 against R2 and −15.769574 against v3. In the split sample with RVS, B40 survives at the cost of a TRES step near −255 m/s. The independent re-extraction gives no evidence for such a step but cannot calibrate it away. B improves again at 80 yr, exposing the period boundary. No upper credible limit for the full system follows from the scan.

With split TRES the v3 short profile has e = 0.373, i = 87.26°, Ω = 289.49°, K = 199.97 m/s and a₁ = 0.04469 AU. The formal conditional error on the +19.7 m/s step is 31.2 m/s, before orbit uncertainty. The FFOREST zero points are −5803.18 and −5810.26 m/s in the two split fits with and without RVS. Removing the two valid RVS status-8 records changes the common-zero-point period to 7.169 yr. [All 221 profiles](tables/orbit_profiles.csv) and [34 trend fits](tables/trend_rivals.csv) report their own sample sizes. Absolute likelihoods from different selections are never differenced here.

**Retrospective check.** The frozen R2 training procedure on 453 ground velocities and 34 RVS with the common TRES calibration gives P = 6.536 yr and m = 13.60 M_Jup. The v3 multi-start holdout profile instead peaks at 6.488 yr. We preserve the earlier prediction rule to keep the test comparable. The [fixed prediction](tables/late_holdout.csv) has χ² = 210.52. [Posterior predictions](tables/holdout_posterior.csv) cover 63/67 individually at nominal 95%, yet the squared distance with the estimated full predictive covariance is 107.18 on 67 coordinates (row ESS 385, block ESS 128). Shared offsets and phase errors can move many points together. The distance warns against treating individual coverage as evidence of calibrated forecasts. The historical failure was known when designing this analysis. The clocks and coefficient priors draw on Korth, whose full analysis used these spectra. This check is retrospective even though the reserved velocities were omitted from the refit.

## 6. Conditional posterior and numerical stability

The dark model uses uniform measures in ln P, ln a₁, e, cos i and angles, flat astrometric and instrumental intercepts, and discrete uniform log jitter. The fit bounds are 2.5 to 80 yr, 0.002 to 6 AU, 0.00001 to 0.93 eccentricity and |cos i| < 0.99995. The named profiles use multiple starts and adjacent-period continuation on both nodes. The blind search in §9 also recovers the short family. Its distinct search rule gives a slightly lower maximum. Each posterior window follows one local family. Both ω★ and mean anomaly have a full turn of support. Ω extends ±90° from the reference node, a different condition from the fixed hemispheres in §5. The tight 7.0 to 7.6 yr experiment is nested inside the short window.

We use four independent importance replicates. A 13-knot track in ln P guides Student-t proposals with nine degrees of freedom in the transverse coordinates, including ln(a₁ sin i) and a triangular correction for curvature. We re-evaluate the nonlinear likelihood, analytically integrate the linear coefficients with their determinants and draw them back conditionally. Noise and timing-phase draws use tempered proposals with the proposal density divided out. The SOFIE proposal includes a 25% broader component. Each block shares clocks, timing phase and noise amplitudes across 44 orbit proposals.

**B40 angular support.** In both split samples, a periodic grid at 5° spacing follows the fit in ω★. We choose one of twelve 30° sectors with probabilities (4, 20, 30, 12, 8, 6, 3, 3, 3, 3, 4, 4)% in ascending order from zero. A uniform perturbation from −15° to +15° around its centre gives the angle modulo a turn. We evaluate the conditional five-dimensional Student proposal at that angle and subtract ln q(ω★) from the log weight. The angular density in radians is sector probability divided by π/6. The prior stays uniform. Interpolation joins the 355° and 0° knots. No second angle cut discards the far side.

Each B40 run attempts 211,200 proposals across 4,800 blocks. [Angular diagnostics](tables/B40_angular_support.csv) show valid draws in every sector in every replicate. The smallest density is 0.05730 rad⁻¹. At 150° the density is 0.11459 rad⁻¹ in both samples. Evaluating the full seven-coordinate proposal at the referee's 49 yr, 150° orbit gives log densities +13.636 and +13.626 for split and FF_split. These numbers test support only. The former gap from 145° to 350° receives 46,719 and 46,422 valid draws, carrying 0.0471% and 0.0422% of the respective conditional weights.

The table separates the [local joint MAP](tables/joint_MAP.csv) in the chosen coordinates from weighted marginal medians and **central 95% conditional intervals**. A MAP at an edge describes that restricted window. [Full quantiles](tables/conditional_intervals.csv) include 16th and 84th percentiles. [Covariances](tables/posterior_covariance.csv) and [4096 resampled draws per window](tables/orbital_draws.csv) describe dependencies. Resampling does not increase the effective count.

| Sample and window | Bounds yr | MAP P yr | MAP M_Jup | P yr | M_Jup | i ° | Ω ° |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| joint short | 5.5 to 9.0 | 7.21 | 15.33 | 7.45 [6.35, 8.87] | 15.78 [14.12, 18.10] | 87.6 [74.1, 102.6] | 289.2 [284.0, 294.8] |
| split short | 5.5 to 9.0 | 7.15 | 15.26 | 7.51 [6.37, 8.87] | 15.92 [14.15, 18.15] | 87.4 [72.7, 102.8] | 289.3 [284.0, 295.5] |
| split A10 | 9.0 to 12.0 | 9.00 | 17.86 | 9.95 [9.03, 11.81] | 19.56 [17.72, 22.38] | 87.0 [68.7, 106.6] | 288.7 [281.7, 295.3] |
| split A15 | 12.0 to 20.0 | 12.00 | 21.81 | 13.93 [12.07, 19.27] | 24.19 [21.70, 28.65] | 86.7 [67.2, 108.7] | 288.2 [278.0, 298.1] |
| split A25 | 20.0 to 32.0 | 20.00 | 28.49 | 23.15 [20.11, 31.14] | 30.65 [28.00, 34.39] | 87.2 [68.0, 106.3] | 287.7 [274.8, 299.7] |
| split A40 | 32.0 to 50.0 | 32.00 | 33.87 | 37.24 [32.18, 48.97] | 35.67 [32.87, 39.13] | 87.3 [69.7, 107.0] | 287.3 [273.3, 301.1] |
| split B40 | 32.0 to 50.0 | 50.00 | 42.75 | 39.49 [32.32, 49.40] | 42.15 [36.24, 58.52] | 85.5 [56.7, 114.0] | 109.1 [97.3, 118.8] |
| split_ground short | 5.5 to 9.0 | 7.73 | 16.02 | 7.79 [6.48, 8.92] | 16.25 [14.30, 18.25] | 87.9 [72.9, 102.8] | 289.1 [283.6, 294.8] |
| FF_split short | 5.5 to 9.0 | 7.17 | 15.29 | 7.50 [6.37, 8.89] | 15.89 [14.16, 18.35] | 87.6 [72.5, 103.6] | 289.4 [283.7, 295.4] |
| FF_split_ground short | 5.5 to 9.0 | 7.76 | 16.08 | 7.75 [6.47, 8.92] | 16.23 [14.30, 18.29] | 87.9 [72.8, 103.1] | 289.2 [283.4, 294.8] |
| FF_split A25 | 20.0 to 32.0 | 20.00 | 28.53 | 23.16 [20.11, 31.15] | 30.67 [28.06, 34.59] | 87.2 [67.3, 106.1] | 287.5 [273.0, 299.7] |
| FF_split B40 | 32.0 to 50.0 | 50.00 | 42.72 | 39.82 [32.41, 49.34] | 42.20 [36.18, 57.94] | 85.3 [57.1, 114.1] | 109.1 [97.3, 118.4] |
| split tight | 7.0 to 7.6 | 7.15 | 15.26 | 7.29 [7.01, 7.58] | 15.58 [14.75, 16.58] | 87.8 [73.4, 102.2] | 289.4 [284.0, 295.0] |
| split_ground A25 | 20.0 to 32.0 | 32.00 | 34.25 | 23.71 [20.15, 31.37] | 31.08 [28.21, 35.03] | 88.2 [68.6, 106.3] | 288.0 [274.0, 301.1] |

For split short, widening M★ gives 15.92 [14.03, 18.25] M_Jup. Parallax is 7.1250 [7.1126, 7.1380] mas. Jitters are 0.0355 [0.0073, 0.0515] mas for AL, 5.76 [3.43, 7.85] m/s for HARPS-N and 89 [10, 394] m/s for RVS. The TRES step has median +14.5 and interval [−84.8, +120.9] m/s. The inferred step is substantially less precise than its error conditional on fixed orbital elements.

**Convergence within a window.** For normalized weights w, ESS = 1/Σw². We repeat the calculation after summing weights within each nuisance block. Four independent random streams per window test Monte Carlo stability. The [replicate estimates](tables/replicates.csv) and [diagnostics](tables/importance_diagnostics.csv) include the smallest of the two tail ESS values for each quantity. Chain diagnostics such as R-hat do not apply to these independent importance runs. Split short has 5439 effective rows and 671 effective blocks, maximum block weight 0.94%. The four medians span 0.074 yr, 0.10 M_Jup and 1.07° in i. The span for the mid-2027 outer velocity is 25 m/s, material for a precise observing test. Split A25 has 5089 rows and 562 blocks.

**Full-turn B40 diagnostics.** For each quantity the table gives the smaller effective size of its two outer 2.5% tails. Median spans are the largest minus smallest of four replicate medians.

| Sample | Valid | Row ESS | Block ESS | Largest block | Mass tail ESS | Inclination tail ESS | P span yr | Mass span M_Jup | i span ° | 2027.50 outer RV span m/s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| split | 202186 | 3786 | 1240 | 0.70% | 43.5 | 24.0 | 0.74 | 0.51 | 2.10 | 1.18 |
| FF_split | 202086 | 3751 | 619 | 2.97% | 169.3 | 21.4 | 0.49 | 0.42 | 2.10 | 2.73 |

The [paired sensitivity check](RED_TEAM_AUDIT.md) removes the previously missing arc from the same weighted draws. Restoring it changes the mid-2027 outer RV median by less than 0.005 m/s in both samples. Individual permitted orbits there can predict a rise of over 100 m/s. The small median shift describes the current conditional weights and does not exclude those orbits.

**Limit of convergence.** Across all 14 windows the lowest block ESS is 273 for FF_split_ground short. The weaker inclination tail in split A15 still has effective size about 10. Several window MAPs land on boundaries. Treat these tails as indicative. No weights between windows, overall interval, odds or global convergence claim are justified.

## 7. Three-dimensional geometry

The directed mutual inclination satisfies

**cos i_mut = cos i_b cos i_d + sin i_b sin i_d cos(Ω_b − Ω_d).**

Both sines are nonnegative on [0, π]. Replacing the cosine of the node difference by 1 yields an upper bound cos(i_d − i_b) on the right. Arccos is decreasing, hence **i_mut ≥ |i_d − i_b|**. For nonpolar orbits equality requires matching nodes modulo 2π. All other nodes give a strictly greater angle.

For every weighted pair of inclinations we integrate Ω_b uniformly over [0, 2π). The conditional CDF at θ equals arccos(clip[(cos θ − cos i_b cos i_d)/(sin i_b sin i_d), −1, 1])/π. We average these CDFs with the orbital weights and invert the result. For split short, |i_d − i_b| has median 6.27° and 95% interval [0.28°, 20.42°]. The **actual node-marginalized i_mut** has median **89.67°**, 68% interval [30.14°, 148.48°] and 95% interval **[8.60°, 169.12°]**. Choosing the reflected transit inclination 180° − i_b gives 90.33° [10.88°, 171.40°]. The wide angle distribution follows directly from the unmeasured inner node. Its central value provides no evidence for a polar configuration. No formation pathway can be inferred.

## 8. Luminous alternatives at the imaging epoch

We fit the same AL and RV observations with primary velocity and a signed photocentre multiplier 1 − β/B, where B = m/(M★ + m) and β = F₂/(F₁ + F₂) in G. The [fixed-mass fits](tables/luminous_profiles.csv) include compact 4 to 10 AU and extended 2.5 to 160 yr searches, a dwarf grid and a dark 0.60 M_sun remnant. The RV assumption can fail for a bright blended secondary. For **2022-09-08 UT**, JD 2459830.5 at the precision of the imaging metadata, we compute the projected **relative** separation from each dark orbit draw and each stellar profile. We use the [Keck curve](data/exofop_keck_nirc2_kcont_contrast.tbl) only over its tabulated nonzero domain. Interior to 60 mas it provides no limit. The relative separation is the projected primary displacement times parallax divided by B. The short split orbit gives 11.28 [6.57, 15.10] mas.

| Split model | P in yr | Δℓ vs short | Separation in mas | Predicted ΔKs | Curve ΔKcont | Interpretation |
|---|---:|---:|---:|---:|---:|---|
| 0.08 M_sun, extended | 160 | −4.14 | 53.26 | 7.99 | unavailable | Inside the blind region, period at boundary |
| 0.15 M_sun, compact | 17.03 | −10.07 | 66.57 | 6.08 | 2.59 | Too faint |
| 0.30 M_sun, extended | 64.88 | −4.59 | 94.76 | 4.63 | 3.46 | Too faint |
| 0.50 M_sun, extended | 160 | −18.43 | 116.49 | 3.33 | 4.14 | Brighter than the nominal limit |
| 1.20 M_sun, extended | 160 | −4.05 | 81.83 | 0.33 | 3.06 | Strong imaging tension for this fit |

We compare BP−RP, G−Ks, J−H, H−Ks and Ks−W1 to a G-normalized 6117 K primary plus the secondary, carrying shared-band covariance and colour floors (0.05, 0.08, 0.05, 0.05, 0.05) mag. Ks−W1 is about +0.052 ± 0.029 and W1−W3 is −0.026 ± 0.029 mag. Relative colour χ² changes by +0.01 for 0.08 M_sun, +0.25 for 0.30 and +4.62 for 0.80. A similar-colour twin can hide in a normalized SED. Ks as a proxy for Kcont, extinction, metallicity, age, blending and azimuthal sensitivity limit this test. The colours and image are contextual checks, outside the orbit likelihood.

DR3 RUWE is 0.877. DR4 source RUWE is missing. Its source IPD multi-peak fraction is zero while the all-source AGIS record gives RUWE 1.106 and 1% multi-peak (one transit). The distinct DR4 NSS fit has RUWE 0.966 and 574 good AL observations in its own selection. The DR4 NSS and DR3 five-parameter proper motions differ by (−0.16731, +0.10041) mas/yr. Figure 3 shows each marginal covariance ellipse. The observations overlap in time and the models differ. The covariance of the difference would be C₃ + C₄ − C₃₄ − C₃₄ᵀ. The cross term is unavailable. Neither a proper-motion significance based on independence nor a second acceleration constraint is used. A low-mass star inside the AO limit remains possible.

## 9. Blind recovery, interval coverage and rival selection

The target and each of 150 artificial systems pass through the same `blinded` estimator. It receives only observations, fixed design information and a sampling seed. Truth is joined after the fit. There are no truth-based starts, period bounds, stops, branch choices or retries. The 2048-point scrambled Sobol screen covers 2.5 to 80 yr, both node families and orbital phases, with additional emphasis along both directions of the measured acceleration. An approximate regressed scale ranks starts. Two per hemisphere in each of five period bins give 20 local refinements, followed by full jitter refits of up to four distinct finalists. This finite search can miss modes. For exact comparison with R2, the injection generator uses the original split short design recomputed from the data. The blind target has D = +0.91, while the named multi-start short profile gives +0.90. Both are unresolved.

Each trial uses the actual 700 AL, 520 ground and 34 RVS sampling, formal errors, fitted inner amplitudes, randomized clocks and timing phase, a Gaussian TRES step with 60 m/s width and block-correlated errors. Each fitted jitter is multiplied by exp(0.10 Z) with independent standard normal Z. The simulated inclinations are uniform in 55° to 125°, eccentricity in 0.12 to 0.62 and the three angles uniform in a full turn. Short trials span 6.4 to 8.2 yr and 12 to 24 M_Jup. Long trials cycle through 15, 20, 25 and 40 yr at 25 to 60 M_Jup. Stellar trials span 7 to 40 yr with 0.08, 0.15, 0.30 or 0.50 M_sun and the dwarf light correction. The blind fit assumes a dark secondary. Strong trend trials independently scale the fitted sky curvature and RV quadratic by factors between 0.85 and 1.15. Quiet trials contain no outer signal.

Let D be the larger of the two orbit-minus-trend BIC differences. We classify a successful fit with D ≤ −6 as orbital, D ≥ 6 as favouring a trend and the rest as unresolved. A trend preference in quiet trials simply means that the polynomial fits beat the orbit. Recovery also requires P and mass each within 25%, node within 30° modulo a turn and i within 15°. An alias fails the period test. A branch error crosses the 10 yr boundary.

| Injected, 30 each | Orbit | Trend | Unresolved | Recovered | Aliases | Wrong branch | Wrong node by >90° |
|---|---:|---:|---:|---:|---:|---:|---:|
| Short | 30 | 0 | 0 | 29 | 1 | 1 | 0 |
| Long | 8 | 15 | 7 | 3 | 18 | 6 | 5 |
| Luminous | 23 | 6 | 1 | 20 | 7 | 1 | 1 |
| Independent trend | 0 | 30 | 0 | n/a | n/a | n/a | n/a |
| Quiet | 0 | 27 | 3 | n/a | n/a | n/a | n/a |

Even the simple gain threshold of 50 over no outer signal admits all 30 strong trends. Comparing against independent trends rejects those specific mimics, with a two-sided exact 95% upper limit of 11.6% on the orbital false-positive fraction in this experiment. One stellar trial is classified as an orbit below 80 M_Jup. The recovery fractions have exact binomial 95% intervals of 82.8% to 99.9% for short, 2.1% to 26.5% for long and 47.2% to 82.7% for stellar. Generator and estimator share a noise family. These are finite design tests with small counts, without population weighting.

**Interval coverage.** The selected local window has half-width min(0.35, 4.5 σ_lnP) in log period from the fitted Jacobian, truncated at the search limits. Two streams of 48 blocks times 36 draws are retried with 96 times 48 at row ESS below 45 or block ESS below 8. Acceptance for the separate quality subset is at least 30 rows and six blocks effectively. The table counts all trials including misses, then shows the quality subset separately. The three entries in each column are P, mass and i respectively.

| Injected | Nominal 68%, out of 30 | Nominal 95%, out of 30 | ESS subset | Nominal 95% in subset |
|---|---|---|---:|---|
| Short | 18, 20, 18 | 27, 27, 29 | 30 | 27, 27, 29 |
| Long | 7, 10, 16 | 13, 17, 25 | 27 | 11, 17, 23 |
| Luminous | 14, 15, 19 | 21, 23, 26 | 29 | 21, 23, 26 |

The optimizer reported no failed final solves. Five long trials reached a search limit. The [full trial ledger](tables/blind_injections.csv) and [rates with exact intervals](tables/blind_rates.csv) preserve failures of identification and weak intervals. Coverage tests the blind **selected** local interval, a different conditioning rule from the fixed windows in §6. The poor coverage of long periods is a reason to keep competing branches explicit. For the [real target](tables/blind_target.csv), D = +0.91. The result is **unresolved**, even though a short fit is easy to find.

## 10. A velocity experiment that can fail

The observable is the change in the host's receding velocity relative to **Julian year 2024.45**, in m/s, after removal of b and c on the same instrumental system. Epochs use a Julian year of 365.25 d from J2000. All rows here use split TRES with the complete 520 ground velocities and 34 RVS. Orbital entries are posterior medians [2.5th, 97.5th percentile]. The 7.0 to 7.6 yr experiment isolates the often-quoted steep, short template. It is selected by period.

**Outer velocity and competing trends.** The orbital intervals include covariance with clocks, noise, offsets and astrometry. The final column gives the mid-2027 change at the fixed-clock orbital profile and at the joint MAP, in that order. The last two rows are point extrapolations of the independent RV trends with the clocks fixed at their means. They carry no posterior interval. For each curve subtract its value at 2024.45, using slope × t + quadratic × t² + cubic × t³ with t in years from 2021.5. The [trend coefficients](tables/trend_rivals.csv) include a zero cubic term for the quadratic.

| Window yr | 2026.99 | 2027.50 | 2028.00 | Profile and MAP, 2027.50 |
| --- | ---: | ---: | ---: | ---: |
| short (5.5 to 9.0) | +77.9 [-73.0, +377.6] | +235.7 [-57.8, +383.7] | +307.2 [-12.4, +384.1] | +340.2, +348.2 |
| tight (7.0 to 7.6) | +132.9 [+24.0, +255.1] | +310.8 [+174.7, +379.7] | +370.1 [+345.0, +391.5] | +340.2, +348.2 |
| A10 (9.0 to 12.0) | -86.4 [-108.3, -50.4] | -92.3 [-123.7, -34.1] | -90.3 [-136.7, +6.2] | -91.7, -52.0 |
| A15 (12.0 to 20.0) | -97.3 [-106.3, -88.3] | -111.7 [-123.0, -100.3] | -124.3 [-138.1, -110.2] | -112.5, -110.9 |
| A25 (20.0 to 32.0) | -94.4 [-100.7, -88.2] | -108.2 [-115.7, -100.8] | -120.8 [-129.3, -112.3] | -108.0, -110.6 |
| A40 (32.0 to 50.0) | -91.5 [-97.3, -85.9] | -104.6 [-111.3, -98.0] | -116.3 [-124.0, -108.9] | -104.7, -106.7 |
| B40 (32.0 to 50.0) | -37.7 [-61.4, -2.2] | -36.5 [-66.0, +8.5] | -33.8 [-69.1, +20.7] | -43.2, -49.4 |
| Quadratic trend | +27.2 | +61.2 | +103.8 | Fixed-clock fit |
| Cubic trend | +151.4 | +240.6 | +350.3 | Fixed-clock fit |

**Posterior predictive observations.** We simulate a HARPS-N measurement on each of two independent nights, with median formal error 3.87 m/s per observation, sampled jitter, and remaining inner velocity error after subtracting the median predicted inner difference. All dates share one synthetic noisy reference. A constant offset cancels. This assumes a stable instrument and no additional season-to-season changes. The last column gives the central 68% interval at mid-2027.

| Window yr | 2026.99 | 2027.50 | 2028.00 | 68% in 2027.50 |
| --- | ---: | ---: | ---: | ---: |
| short (5.5 to 9.0) | +79.2 [-76.8, +380.4] | +234.9 [-60.3, +389.8] | +307.8 [-14.3, +392.3] | +9.0, +366.3 |
| tight (7.0 to 7.6) | +133.9 [+22.0, +256.8] | +310.6 [+174.9, +385.3] | +369.7 [+337.7, +399.4] | +236.7, +359.8 |
| A10 (9.0 to 12.0) | -86.1 [-116.0, -46.4] | -91.2 [-130.0, -30.5] | -90.0 [-142.1, +7.4] | -112.5, -62.6 |
| A15 (12.0 to 20.0) | -97.6 [-120.3, -75.3] | -111.6 [-134.8, -88.5] | -124.7 [-148.9, -99.8] | -123.1, -100.3 |
| A25 (20.0 to 32.0) | -94.7 [-116.5, -73.8] | -108.4 [-130.6, -86.7] | -120.7 [-143.6, -99.0] | -119.1, -97.4 |
| A40 (32.0 to 50.0) | -91.5 [-113.4, -71.2] | -104.3 [-126.6, -83.1] | -116.4 [-138.2, -95.7] | -115.3, -93.7 |
| B40 (32.0 to 50.0) | -36.6 [-71.0, +3.9] | -35.8 [-73.7, +12.2] | -33.6 [-75.9, +24.8] | -55.8, -12.8 |

The [prediction ledger](tables/predictive_rv.csv) includes FFOREST, ground-only fits, the two matched trends and both internal quantiles for all 42 forecasts. The [joint draws](tables/orbital_draws.csv) retain covariance across epochs. With FFOREST the B40 outer change at 2027.50 is −37.2 [−67.7, +5.1] m/s. The simulated observation is −36.5 [−74.5, +10.0] m/s. The large shift between the MAP and median in the broad short window reflects phase uncertainty and the period prior. The quoted precision allows numerical comparison. Section 6 gives the larger Monte Carlo uncertainty.

**Observing recommendation.** Recover the June 2024 HARPS-N spectra and a stable comparison star on the same reduction scale. Obtain six to ten distinct nights around each of 2026.99, 2027.50 and 2028.00 where visibility permits, sampling both 4.42 d and 2.20 d phases over at least two weeks. Keep individual uncertainties near 5 m/s or better. Check CCF shape, bisectors, activity, templates, simultaneous wavelength references and instrument interventions. Refresh transit timings and exclude in-transit measurements. If the instrument changed, establish a zero-point bridge with standards and overlap before comparing epochs. The reference at 2024.45 is a model evaluation. Use the actual 2024 exposure times when making the comparison.

**Discriminating power.** A sustained rise above +175 m/s by 2027.50 challenges the declining long-period branches. The cubic can mimic a rise. It gives +240.6 m/s in mid-2027 and +350.3 m/s in early 2028, close to the broad short prediction. A decline near −110 m/s would challenge the tight short family. The broader short interval still includes some declines.

Before inspecting new velocities, verify the instrument tie and freeze the orbital draws and both trend predictions at the actual exposure times. Propagate the shared reference covariance across epochs. A verified tie makes the test interpretable, but even a perfectly calibrated rise may fit the cubic. Retain outcomes outside all listed intervals. Longer astrometry, repeated high-resolution imaging or direct TRES standards could further test the alternatives. The inner node needs an independent measurement.

## 11. Scope of the proposed grade

**B · E2 · [OBJ]** applies to an internally reproduced object-level constraint and a falsifiable follow-up question. Independent epochs and instruments, matched searches, adverse tests and the replayable reduction establish the measurement and its sensitivity. A unique geometric orbit would justify reconsidering A. Today a freely calibrated trend is competitive, long periods have poor coverage and faint companions can evade imaging. The stronger interpretation of a single identified orbit, mass or orientation remains an E1 candidate. The existing discoveries and the two hunt contexts do not increase that grade. The [adversarial review](RED_TEAM_AUDIT.md) is internal. Round 2 accepted the split short conditional geometry and its forecasts. The revised comparison across branches awaits independent review of v3. No registration or publication is implied.
