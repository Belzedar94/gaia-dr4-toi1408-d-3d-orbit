# TOI-1408 d v3 | Offline replay record

The submission and both input-only replays used the project interpreter, `-B` and `-W error::RuntimeWarning` with `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `PYTHONHASHSEED=0`. The [README](README.md) records the exact command, including `scripts/verify_offline.py --bundle-dir .`. The [environment](environment_manifest.json) records the nine workers and software versions.

## Three independent processes

Each cold job started under `D:\Claudestronomy_Cache\toi1408_d_v3` in a new directory containing only [59 data files](inputs_manifest.json) and the verifier. Each process had a separate temporary directory and Matplotlib configuration outside its bundle. The launcher checked all 60 input hashes before and after each run. It started coldB only after coldA completed and matched. The comparison covered every byte of 25 CSV tables, four PNGs, three generated JSON files and one pinned requirements file. All three copies and stdout agree without normalization. The five Markdown documents and package manifest are separate review materials.

| Run | Start UTC | Seconds | Exit code | Stderr bytes | Matching products |
|---|---|---:|---:|---:|---:|
| submitted | 2026-12-17T18:58:43.975765+00:00 | 212.88 | 0 | 0 | 33/33 |
| coldA | 2026-12-17T19:02:18.584337+00:00 | 219.19 | 0 | 0 | 33/33 |
| coldB | 2026-12-17T19:05:58.423207+00:00 | 208.89 | 0 | 0 | 33/33 |

For a set digest, sort by relative path with forward slashes. Concatenate each lowercase SHA-256, two ASCII spaces, the path and one LF. Take SHA-256 over those UTF-8 bytes. These values apply to all three runs.

- Verifier `7f67aba0b5db6948787afb2d8f8bd13208f02488a341c6f99a0631f26ed2b6d4`
- Input set `02b10f24bb4286d7b3285789532d3e435c4c78ba3b4db4cff9756e547f6e9c1f`
- Generated set `626de6b6ff2376e82a27d0391276a1018effd64935f20a5720a6c12c035448bc`
- Stdout `9841704bd74af8ed2cbc6684487cbe79a3b167ef180d1417e4b0b61b362771ff`
- Empty stderr `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855`

## Numerical review outside the reduction

- A fixed-width parse matched all 520 MRT records in the ledger. Only BJD 2459798.36145 of the 19 FFOREST rows was excluded. The ledgers, holdout tables, blind target, 150 injections and 94 rate rows reproduce the v2 bytes.
- Separate block Cholesky whitening, least squares and true-anomaly RVs reproduced all 221 exported likelihoods within 9 × 10⁻¹¹. The largest parallax and TRES step discrepancies were below 7 × 10⁻¹⁴ mas and 2.1 × 10⁻¹⁰ m/s. All [14,224 refits](tables/profile_restarts.csv) returned positive stop codes. Each reported cell equals the maximum over its ledger.
- During development 3,468 Latin-hypercube and baseline fits, 5,389 additional phase, tilt and baseline fits and 5,304 noise restarts challenged the profile search. These checks used other starts with the same fitting algorithm. They informed the final search, including high-eccentricity B10. Comparing all 14,161 values with the final table found no improvement above 10⁻⁹. This finite numerical check cannot prove global optimality.
- Each of the 24 [angular rows](tables/B40_angular_support.csv) contains valid proposals from all four streams. The angular density integrates to one for each sample. Each separate full-turn rerun reproduced its reported ESS within relative tolerance 10⁻⁷ before testing the old angular restriction on identical draws.
- True-anomaly propagation of all 57,344 stored draws reproduced the three outer velocity changes to within 1.2 × 10⁻⁹ m/s. Across the 42 forecasts, central 95% endpoints and medians estimated from the 4,096 resamples per window differed from the full weighted values by at most 4.10 m/s. The reported intervals use the full weights. Both polynomial differences in every row agree with direct evaluation of the fitted coefficients within 2 × 10⁻¹³ m/s.
- Strict parsing with `parse_constant=reject` passed all five JSON files. AST inspection found 16 import roots, zero network imports and zero ignored-warning filters. The package has no bytecode or Python cache directories. The UTF-8 text, figure labels and PNG metadata contain neither U+2013 nor U+2014.
- The pre-build inventories still match all 47 v1 files and all 97 v2 files. Their manifest SHA-256 values remain `bd208fbba62f6222d9758e6492596f5728e31365688d4a401102c3adf2758763` and `16495d82f13675d34a6eab704e3ce89e53be4c20e4633a9ff2b92babfc066828`.

## Visual review

I inspected each rendered PNG at 3600 × 2400, 1800 × 1200 and 600 × 400 pixels. I found no clipped labels, overlapping text, cropped intervals or legends covering data. The measured quiet areas were 79.8%, 82.0%, 83.0% and 80.2% respectively.

1. The solid and extrapolated arcs remain distinct. All error-bar endpoints fit in the RV panels. The restored late observations and both residual tails are visible.
2. The two 40 yr comparison symbols remain distinguishable by shape where the data coincide. The B40 tail, 80 Jupiter mass reference and angle curves fit their axes. The +61 and +241 m/s trend labels occupy separate rows below the orbital intervals.
3. The 60 mas threshold and the B40 interval are visible. The nearly coincident faint companion projections remain at their actual coordinates. The two proper-motion labels clear the ellipses.
4. The misses, weak-fit rings, aliases and the unresolved target in the shaded band remain visible. The key stays below the panels.

## Per-file SHA-256 in all three runs

| Relative path | SHA-256 |
|---|---|
| `environment_manifest.json` | `a135aa23d4102a32c8ee85d9ff94c39534ef68515cadeff64a4c79f642877bd2` |
| `figures/fig1_toi1408_d_astrometry_and_rv_orbit.png` | `5672391f096967216ca5419cc0091f9f3aed413c3cbf2dee7083fd590f68b7aa` |
| `figures/fig2_toi1408_d_bayesian_posteriors_and_sensitivity.png` | `a80ca65681c6723c362eb06e24c1ec3e3531bc9f68e1bb94b2280225c0116f2f` |
| `figures/fig3_toi1408_d_luminous_binary_veto_and_ao.png` | `814b93941a07baf5c5a542317d603c12be7daa6e59dbe8e46711e57790d0e850` |
| `figures/fig4_toi1408_d_empirical_null_controls_and_injection_recovery.png` | `dd073aa8d87fb77ee15675aca579f0e1b84488a8ad039266b10cf199da81cc5b` |
| `inputs_manifest.json` | `25fb0f500bc814fd6468d95b67026f550fd97864affdbe94e94eab1029eed096` |
| `requirements_pinned.txt` | `9157a10ec7eaa55cb4db71b2fbb972a8c1cfe2f317317956539976e7b05cfa27` |
| `tables/B40_angular_support.csv` | `d8bc3ec809b95e22ff2329e2bcaa13c7eed1d1d67a78f0e059c32ec57bc993a4` |
| `tables/al_leave_transit_out.csv` | `ca96dddf8804d85f22309254fcdc8a380a7b2da0dc8a6593277d0de0773d66c8` |
| `tables/al_transit_gls.csv` | `ab5c96852677b14e2f0ccf7bd2b8499612d2b4b9da489e6ba47df13e4516444a` |
| `tables/blind_injections.csv` | `c1cd9886669b48af18f6d251cbadf9552b7be80c97df32e99bc0b5d0c843668b` |
| `tables/blind_rates.csv` | `6171c46d266a59a5793b53b175ca17e8bb622a4b14c80610e0bcf9bb3fc4abee` |
| `tables/blind_target.csv` | `9a2fbd0f21a04ea4cc819aabb2d5fc57ad91da34962976403f29d835fe56c0b3` |
| `tables/block_null.csv` | `36d43aa0ee22180b41148217f34e536c354e5fce8675a2a721154091dfad69a7` |
| `tables/conditional_intervals.csv` | `b24bb64e52a4fd772742ac318bd386cfe4f795811e89fe54efc1ddff540c81fb` |
| `tables/empirical_null_controls.csv` | `652e66bce9a5f634672edb3be8ae157127bbf3a37c7507874f7cb2d6a8fc07fc` |
| `tables/holdout_posterior.csv` | `4a871f81d33cfe1585a024440e719e2ad73386865a92729b5f4e59a2d9f243b5` |
| `tables/importance_diagnostics.csv` | `298a29539aba34ff423dbdb9d26bd8d165013f7e598cf4b0d30a8c305d45f9b4` |
| `tables/joint_MAP.csv` | `5c67289563c46dda2ba04774d3fd9e7a43267a42621c7260520b519b231db708` |
| `tables/late_holdout.csv` | `abdb49ca53068493985bf85b6693b0d3cebfdc9b258b86aab774db02d5764ac5` |
| `tables/luminous_profiles.csv` | `3862a7c5b24c30d5ef28dd2ce95efdfcb85e6c90d6af4d0862672225e30cc1ba` |
| `tables/orbit_profiles.csv` | `bf1e1e334966a34a152db13afea8ec6bd2eda7e30f9f5b6d9dc8f585205d669f` |
| `tables/orbital_draws.csv` | `80c39d0589adf7e4b0ff566b814f68089add9bde6e0dedd1b775afa69391b1de` |
| `tables/posterior_covariance.csv` | `60d32c1166464cc69a8c1ea3119622d2e3d51823abc6ed515e87e23b4bd4657d` |
| `tables/predictive_rv.csv` | `126baf51acf7373b75e0599e2f7fb1285351e00f787a232855c85499f7f261d3` |
| `tables/profile_restarts.csv` | `0d02e39a638cfb351f1b753232cb7663939fbd5b1fe389c89058c1ff8cb84fa7` |
| `tables/replicates.csv` | `1625bf32d4a7e76fcb774ba747657681319947ea2b7ba7e1be10378490413552` |
| `tables/rv_ledger.csv` | `cf2f127c5c241b8f78db8d013c608855b30d84c5124ed27c4407fa7d412b0080` |
| `tables/rv_outer_series.csv` | `db7984d2cfed3cb8994d7455c23e29ec51d318308fcb9ab25babaa4683769c7d` |
| `tables/rv_reconciliation.csv` | `5e32025685e24d0e5269eb137757f8b832c044a92a684feef0c2f43b74fff0a9` |
| `tables/trend_rivals.csv` | `6e7a558e020997457ff229da8d658c1527d1610cfbe24951f9173580570c5668` |
| `tables/tres_calibration.csv` | `3245e61a3f785128580cc8230e03dadd92d0aaa40fbb60239796c15fc85203cf` |
| `verification_summary.json` | `c3a725dbe8e22847be008aa1451568c86e804a92ce6aa39a972e547075062036` |
