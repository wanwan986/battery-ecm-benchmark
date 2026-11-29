# Field dictionary

Paths are relative to the root of the repository. The run tables are written by `code/r1_driver.m`, the tables in `certify/` by `analysis/r1_certify.m`, and the two tables in `results/` by `analysis/r1_rawtest.m` and `analysis/r1_evalwindow.m`.

## 0. Conventions

**Text format**
- Tables written by MATLAB (run tables, `certify/`, `results/`): every field is double-quoted; numbers are written with up to 17 significant digits (`%.17g`); in the run tables and in `certify/`, non-finite numbers are written `nan`.
- Truth values are `true`/`false`; vectors are `;`-separated lists.
- `bundles/bundle_manifest.csv` is a plain CSV file without quotes.
- Some columns must be read as text; see Notes (f).

**Parameter vector and admissible set**
- **Candidate vector `x`** (the point at which the objective is evaluated; for the optimizers run through `code/proxy/`, the point after the mapping from [-100, 100]): log10[R0, R1, C1, R2, C2] for the two-branch model; 3 entries for one branch, 7 for three branches.
- **Search box:** log10 R0 in [-4, -1]; log10 R_j in [`R_branch_lb_log10`, -1]; log10 C_j in [1, 5].
- **Phenotype:** the parameters the model is simulated with, decoded from `x`. First `x` is clipped to the box and R = 10^x.
  - Under `repair`: τ_j = R_j·C_j is raised to τ_min (or lowered to τ_max = 5·10^4 s) by setting C_j = τ_j/R_j. τ is assigned exactly, and branches are sorted by ascending τ.
  - Under `soft`: there is no projection and τ_j = R_j·C_j. Branches are sorted only for the two configurations that minimise the block-robust objective (PA_RDEx_dynamic_blockrobust and PA_RDEx_dynamic_hybrid_lsq).
- **All error and penalty columns of the run tables are computed from the phenotype decoded from `best_x`.**

**Model and state of charge**
- Model: V[k] = OCV(clip(z[k], 0, 1)) + R0·i[k] + Σ_j v_j[k], with v_j[k] = a·v_j[k-1] + (1-a)·R_j·i[k-1], a = exp(-Δt_k/τ_j) and v_j[1] = 0.
- Counted SOC: z[k] = z[k-1] + i[k-1]·Δt_k/(3600·Q), not clipped, with z[1] = clip(soc0, 0, 1).
- Current is positive for charge; a negative Δt is treated as 0.

**Training window, penalty and objectives**
- **Masked training samples:** training samples whose unclipped counted SOC is ≥ `mask_soc_min`; all samples when no mask is set.
- **Plausibility penalty P_range** = max(0, 1.5 - min V̂)² + max(0, max V̂ - 5.0)² + max(0, -0.05 - z_min)² + max(0, z_max - 1.05)².
  - V̂ and z are taken over the masked training samples.
  - The voltage terms are in V²; the SOC terms are dimensionless and do not depend on the parameters.
- **Physical penalty** = P_range and, under `soft`, the decode penalty in addition (column `physical_penalty`).
- **Base objective** = RMSE over the masked training samples + 10 × physical penalty.
- **Block-robust objective** = mean + 0.5·SD + 0.25·max of the RMSEs of `block_K` consecutive blocks of the masked training error, + 10 × physical penalty.
  - SD is MATLAB `std`, normalised by K-1.
  - Block edges are round(linspace(1, n+1, K+1)), after a circular shift of the error sequence.

**Evaluations, seeds, panels and cells**
- **One evaluation** = one call of the optimizer's objective, i.e. one simulation of the training record; for `lsqnonlin` and the local stage of the hybrid this includes the finite-difference evaluations.
- **Seeds:** runs with the same cell, temperature and seed are paired across configurations and arms.
- **Panels** (`launch/r1_launch.py`, where they are named `PANEL4`, `TRIO` and `ALGS11`):
  - panel4 = Original_RDEx, PA_RDEx_dynamic_blockrobust, PA_RDEx_dynamic_hybrid_lsq, lsqnonlin_reference;
  - trio = Original_RDEx, lsqnonlin_reference, PA_RDEx_dynamic_blockrobust;
  - all11 = all eleven configurations.
- **Cells:** 59294, 59485, 59861, 60129, 60195, 60644, 59627, 59690, 60031, 60403, 60710.
- **Held-out error of the article:** `mean_test_rmse`.

## 1. Arm identifiers (folders in `runs/`)

An arm is the reference pipeline or one variant of it. The arms are defined in `launch/r1_launch.py` (`campaign_arms`), the defaults in `code/r1_driver.m` (`complete_config`).

| arm | what differs from P | configurations | cells × temperatures | rows |
|---|---|---|---|---|
| P | reference pipeline: projection onto the admissible set (`repair`), τ_min 0.2 s, R_j ≥ 1e-4 Ω, no mask, 600 evaluations, two-branch model, block_K 8, no shift, no noise, training record `b_<cell>_<temp>_1C_dec.mat` (1C pulses, median interval 1.0 s) | all11 | 11 × 3 | 10,890 |
| A1_soft | `constraint_mode` soft: no projection; the time-constant window enters as an exterior penalty | panel4 | 11 × 3 | 3,960 |
| A2_tau0p02, A2_tau1, A2_tau2 | τ_min = 0.02 s, 1 s, 2 s | panel4 | 11 × 3 | 3,960 each |
| A2_Rlb1e-6 | lower bound of the branch resistances 1e-6 Ω (log10 -6); the R0 bound is unchanged | panel4 | 11 × 3 | 3,960 |
| A3_soc05 | objective and plausibility penalty use only training samples with counted SOC ≥ 0.05 | panel4 | 11 × 3 | 3,960 |
| A3_soc10 | same with SOC ≥ 0.10 | panel4 | 11 × 40 °C only | 1,320 |
| A4_C3 | training record is the C/3-pulse record, thinned (`*_C3_dec.mat`) | panel4 | 11 × 3 | 3,960 |
| A5_raw | training record is the 1C-pulse record as stored, median interval 0.1 s (`*_1C_raw.mat`) | trio | 11 × 3 | 2,970 |
| A6_fes6000 | budget of 6000 evaluations | Original_RDEx only | 11 × 3 | 990 |
| M_1rc, M_3rc | one-branch / three-branch model | trio | 11 × 3 | 2,970 each |
| N_gauss1mV, N_gauss5mV | Gaussian noise with SD 1 mV / 5 mV added to the training voltage; one realisation per seed position, shared by the configurations | panel4 | 59294 × 3 | 360 each |
| N_quant1mV | training voltage rounded to multiples of 1 mV | panel4 | 59294 × 3 | 360 |
| B_K6, B_K10 | block-robust objective with 6 / 10 blocks | PA_RDEx_dynamic_blockrobust | 59294 × 25, 40 °C | 60 each |
| B_K8m25, B_K8p25 | 8 blocks; error sequence circularly shifted by -0.25 / +0.25 block lengths | PA_RDEx_dynamic_blockrobust | 59294 × 25, 40 °C | 60 each |

The 20 arms hold 51,150 rows in 424 tables. The sensitivity run (`sensitivity/runs/S_rules/`, 3,960 rows in 33 tables) has the settings of P on panel4, with the optimizer file `sensitivity/RDEx.m`; its tables have the same columns.

## 2. Values of `algorithm`

Defined in `code/r1_driver.m` (`alg_spec`). The optimizer implementations are loaded from `code/algorithms/cec2025/` and `code/algorithms/cec2017/` (the second folder and the implementations of RDE and mLSHADE-RL are not included; see `THIRD_PARTY.md`). Every configuration except the two PA_RDEx ones minimises the base objective. The algorithms, their references and the sources of their implementations are listed in `THIRD_PARTY.md`.

**Optimizers run through the interface functions of `code/proxy/`.** The optimizer searches [-100, 100]^d; each point is mapped linearly onto the box and clipped.

- **Original_RDEx** (tier 2025_champion): RDEx on the base objective; the baseline of the article.
- **PA_RDEx_dynamic_blockrobust** (physics_aware_rdex): the same RDEx on the block-robust objective.
- **RDE**, **L_SRTDE**, **mLSHADE_LR** (2025_champion): the optimizers with these entry functions.

**Hybrid and least squares**

- **PA_RDEx_dynamic_hybrid_lsq** (physics_aware_hybrid):
  - RDEx runs on the block-robust objective for min(360, max_fes) evaluations.
  - `lsqnonlin` then minimises the base-objective residual from the global best point (projected onto the admissible set under repair), with at most max_fes - 360 evaluations and iterations and tolerances of 1e-10.
  - The local point is kept if its base objective is ≤ that of the global best.
- **lsqnonlin_reference** (deterministic_reference):
  - MATLAB `lsqnonlin` (default algorithm) within the box.
  - Residual [e_mask/s; 10·√P], where s = max(SD of the masked measured training voltage, 1e-3 V).
  - MaxFunctionEvaluations = MaxIterations = max_fes; FunctionTolerance = StepTolerance = 1e-10.
  - Start point: log10[0.0015, 0.0008, 1000, 0.0012, 12000] (one branch: [0.0015, 0.001, 2000]; three branches add [0.001, 50000]), plus 0.04 × box width × N(0,1) from the seed, clipped, and projected under repair.

**Optimizers called with the box and the counted objective**

- **JSO, L_SHADE, LSHADE_SPACMA** (2017_classic): the optimizers with these entry functions.
- **PSO_basic** (simple_baseline): swarm size min(40, max(12, ⌊max_fes/12⌋)), inertia 0.72, c1 = c2 = 1.49, positions clipped to the box; stops after max_fes evaluations.

## 3. Run tables `runs/<arm>/<arm>__cell<id>__<temp>.csv`

One row per configuration and seed. All rows have status `ok`.

| column | unit | meaning |
|---|---|---|
| arm_id | text | arm identifier, equal to the folder name |
| cell_id | id | cell identifier |
| temp_label | text | 10C, 25C or 40C |
| temp_c | °C | nominal test temperature |
| algorithm | text | identification configuration (Section 2) |
| tier | text | group label of the configuration; see Notes (e) |
| seed | integer | seed of `rng(seed,'twister')`, set just before the run; for lsqnonlin it also draws the start point. Seeds are 198001-198030 for cells 59294, 59485, 59861, 60129, 60195, 60644 and 300001-300030 for the other five |
| model | text | model_1rc, model_2rc or model_3rc |
| objective_kind | text | objective the optimizer minimises: `base` or `pa_blockrobust` (Section 0). For the hybrid, the objective of its global stage |
| objective_mode | text | `clean` in every row: the objectives are computed from the training record only |
| constraint_mode | text | `repair`: projection onto τ_j ≥ τ_min. `soft` (A1_soft): no projection; the decode penalty is added |
| tau_min | s | lower bound of the branch time constants; τ_max = 5e4 s is fixed and not written |
| R_branch_lb_log10 | log10 Ω | lower bound of log10 R_j for the branch resistances; R0 keeps -4 |
| mask_soc_min | – | training-window threshold on the unclipped counted SOC; empty = all samples |
| max_fes | count | evaluation budget passed to the optimizer (the hybrid splits it at 360) |
| block_K | count | number of blocks of the block-robust objective |
| block_shift_frac | block lengths | the masked error sequence is circularly shifted by round(frac·n/K) samples before blocking |
| noise_kind | text | `none`; `gauss`: v + σ·randn; `quant`: round(v/q)·q. Applied to the training voltage only; test records are unchanged |
| noise_param | V | σ (gauss) or quantisation step q (quant); 0 when there is no noise |
| noise_seed | integer | 310000 + 1000·(index of the noise arm) + position of the seed in the seed list (1-30). Seeds the Gaussian draw; computed but unused for quant; `nan` without noise |
| status | text | `ok`, or `failed` if the optimizer raised an error |
| final_objective | V (objective value) | objective (`objective_kind`) at `best_x` as reported. Interface optimizers and PSO: lowest value over all counted evaluations. JSO, L_SHADE, LSHADE_SPACMA: the optimizer's returned best. lsqnonlin and hybrid: one extra evaluation at the returned point |
| train_rmse | V | RMSE over **all** training samples, phenotype at `best_x`. In N_ arms the measured voltage is the noisy one |
| train_rmse_obj | V | the same RMSE over the **masked** training samples |
| n_train | count | samples in the training record |
| n_mask | count | samples in the masked window |
| drive_short_rmse, drive_mid_rmse, drive_long_rmse | V | RMSE over all samples of each held-out drive-cycle record of the bundle, at the 2 s interval |
| mean_test_rmse | V | arithmetic mean of the three drive-cycle RMSEs |
| max_voltage_error | V | largest absolute error over the samples of the three drive-cycle records; training samples are not included |
| physical_penalty | V² and dimensionless (mixed) | penalty term of the objective at `best_x`: P_range on the masked window, plus under soft the decode penalty. The decode penalty is the squared relative ordering violation (configurations that do not sort), Σ max(0, τ_min - τ_j)² in s², and Σ max(0, τ_j - τ_max)²/τ_max² |
| admissible | true/false | R0, R_j, C_j > 0, every τ_j in [τ_min, τ_max] (compared without tolerance) and finite training predictions. Always true under repair |
| range_penalty_all | V² and dimensionless (mixed) | P_range with voltage and SOC extrema over all training samples and the three test records |
| legacy_physical_penalty | mixed | soft-constraint runs (A1_soft): decode penalty of the run's own decode + `range_penalty_all`. `na` in every repair-mode run |
| legacy_feasible | true/false/na | soft-constraint runs: true if the decode is feasible (positive parameters, every τ_j in the window, and nondecreasing τ for the configurations whose decode does not sort the branches), `legacy_physical_penalty` < 1e-9, and the training predictions are finite. `na` in every repair-mode run |
| pred_min_v, pred_max_v | V | minimum / maximum model voltage over all training samples and the three test records |
| actual_evals | count | evaluations charged to the optimizer. lsqnonlin: residual calls. Hybrid: global + local. Excludes the acceptance and final evaluations. It can exceed max_fes; see Notes (b) |
| runtime_sec | s | time from just before the optimizer starts to just after the final evaluation |
| n_metric_calls | count | calls of the objective evaluator during the run. Equals `actual_evals` for most configurations, +1 for lsqnonlin (final evaluation) and +3 for the hybrid (2 acceptance + 1 final) |
| n_repair_evals | count | those calls in which the projection changed at least one τ; 0 under soft |
| n_range_penalty_evals | count | those calls in which P_range > 0 |
| repaired_final | true/false | the projection changes at least one τ at `best_x`, i.e. the candidate vector has R_j·C_j outside [τ_min, τ_max]. Always false under soft |
| start_projected | true/false | lsqnonlin: the start was moved by the projection. Hybrid: the local start (the global best) was moved. `false` for all other configurations |
| lsq_exitflag | MATLAB code | `lsqnonlin` exit flag for lsqnonlin and the hybrid's local stage, `nan` otherwise. Values present: 3, 1, 2, 0 (0 = iteration or evaluation limit) |
| lsq_iterations | count | `lsqnonlin` output.iterations |
| lsq_obs_iters | count | output-function calls in state `iter` (the start point plus each iteration); equals `lsq_iterations` + 1 in every row where both are recorded. Recorded for lsqnonlin_reference and the hybrid under repair, `nan` otherwise |
| lsq_obs_in_plateau | count | iterates whose candidate vector has log10 R_j + log10 C_j < log10 τ_min for some branch |
| lsq_obs_first_plateau | index | 1-based index (1 = start point) of the first such iterate; `nan` if none |
| lsq_obs_last_in_plateau | true/false | the last iterate is in that region; `false` where not recorded |
| hybrid_global_evals | count | evaluations of the global stage; 360 in every row of the hybrid, `nan` otherwise |
| hybrid_local_evals | count | residual evaluations of the local stage |
| hybrid_local_accepted | true/false | the local point was kept; `false` for non-hybrid configurations |
| hybrid_base_global, hybrid_base_local | V | base objective at the global-stage best and at the local-stage result. Under soft constraints this objective penalises the branch order, whereas the row's other columns use the sorted decode of the block-robust configuration, so the kept value can differ from train_rmse_obj + 10 × physical_penalty in A1_soft |
| threads | count | computational threads of the MATLAB process; 1 in every row |
| f_first | V (objective value) | first entry of the best-so-far trace, i.e. the objective of the first evaluation; for the hybrid, of the global stage |
| conv_10, conv_20, …, conv_100 | V (objective value) | best-so-far objective after ≤ 10 %, …, 100 % of max_fes evaluations. Hybrid: trace of the global stage only (block-robust objective), so checkpoints beyond 360 evaluations (conv_70-conv_100 at 600) are `nan`. For lsqnonlin the trace includes finite-difference evaluations |
| best_x | log10 Ω / log10 F | the candidate vector `x` at the reported solution, `;`-separated, before projection and sorting. Interface optimizers: best evaluated point, after the mapping onto the box. lsqnonlin: returned point. Hybrid: accepted point |
| phen_R0 | Ω | R0 of the phenotype decoded from `best_x` |
| phen_R | Ω | branch resistances, in ascending-τ order (repair; soft block-robust). In A1_soft rows of Original_RDEx and lsqnonlin they keep the `best_x` order, which can be unsorted |
| phen_C | F | branch capacitances in the same order; under repair, C_j = τ_j/R_j after projection |
| phen_tau | s | branch time constants in the same order; under repair max(τ_min, R_j·C_j) capped at τ_max; under soft R_j·C_j |
| code_hash | 16 hex digits | first 16 hex digits of a SHA-256 over every file of the code folder and every bundle at run time (`launch/r1_launch.py`, `source_manifest`). Every row of the 20 arms holds the same value; a run made with this repository writes another one (README) |
| config_digest | 16 hex digits | first 16 hex digits of a SHA-256 over the settings of the arm and the job (cell, temperature, bundle, seeds) (`launch/r1_launch.py`, `config_digest`) |
| bundle | text | file name in `bundles/` of the bundle used |
| blocker | text | for failed runs: MATLAB error identifier and message; otherwise empty |

## 4. `certify/` tables (`analysis/r1_certify.m`)

**Which runs.** One row per lsqnonlin_reference or hybrid run under repair. A1_soft, A6_fes6000 and the B_* arms have no rows. The 16 tables have the same header and hold 18,030 rows in total: 1,980 for each of P, A2_tau0p02, A2_tau1, A2_tau2, A2_Rlb1e-6, A3_soc05 and A4_C3, 990 for each of A5_raw, M_1rc and M_3rc, 660 for A3_soc10 and 180 for each of the three N_ arms. The division of the arms over the files carries no meaning; the column `arm_id` names the arm of a row, and the tables are read together.

**How the rows are computed**
- **"Returned point":** log10 of the run's **phenotype** (`phen_R0`, `phen_R`, `phen_C`), i.e. after projection and sorting. It is not `best_x`.
- **Evaluator:** the model without projection or decode penalty (`constraint_mode` none in `code/r1_driver.m`). The base objective here is the masked RMSE + 10·P_range.
- **Noise arms:** the training voltage is regenerated with the run's noise seed.

| column | unit | meaning |
|---|---|---|
| arm_id, cell_id, temp_label, algorithm, seed | – | keys copied from the run row |
| code_hash, config_digest | – | copied from the run row |
| analysis_revision | text | \<bytes\>-\<Adler-32 in hex\> of the file `r1_certify.m` that wrote the table |
| tau_min | s | τ_min of the arm |
| status_certificate | text | `polished`: fmincon exit flag ≥ 1, `chi_polished_v` ≤ 1e-5 V, constraint violation ≤ 1e-9, f_base not increased (tolerance 1e-12), P_range zero at both points, not a junction. `not_converged`: anything else that was polished. `vanishing_branch`: a branch would need C_j > 1e5 F (or R_j < τ_min/1e5 Ω); no polish. `junction`: the polished point has a branch with C at its ceiling and τ at the bound |
| n_tau_at_bound | count | branches of the returned phenotype with τ_j ≤ τ_min·10^0.001 |
| returned_check | text | classification of the returned point: stationary (χ ≤ 1e-5 V), not_stationary, not_assessed_junction, not_assessed_penalty (P_range > 0), or vanishing_branch |
| returned_stationary | true/false | `returned_check` = stationary |
| chi_returned_v | V | criticality χ = max(-gᵀd) over moves d with \|d_i\| ≤ 1 decade that stay in the box and keep log10 R_j + log10 C_j ≥ log10 τ_min. g is the central-difference gradient (step 1e-4 decade) of the base objective; χ is computed exactly by vertex enumeration |
| kkt_returned_v_per_decade | V/decade | ∞-norm of g - Nλ, with λ ≥ 0 by non-negative least squares over the constraints within 1e-6 decade of their limits |
| kkt_comp_returned_v | V | max of λ·slack over those constraints |
| lambda_tau_returned | V/decade | multipliers of the time-constant constraints, one per branch (returned order); `nan` where a constraint is not active |
| slopes_v_per_decade | V/decade | for each branch at the bound: one-sided slope (f(x + h·e_C) - f(x))/h along log10 C_j with h = 1e-3 decade from the returned point. `nan` if the step would leave the C box; empty if no branch is at the bound |
| min_slope | V/decade | minimum of those slopes; `nan` if no branch is at the bound |
| f_base_returned, f_base_polished | V | base objective at the returned and at the polished point |
| dF_base | V | f_base_returned - f_base_polished |
| sse_returned, sse_polished | dimensionless | Σ over the masked samples of (e/s)² + 100·P_range, with s = max(SD of the masked measured voltage, 1e-3 V); this is the sum of squares of the run's own lsqnonlin residual |
| dSSE | dimensionless | sse_returned - sse_polished |
| penalty_returned, penalty_polished | V² (+ SOC terms) | P_range at the returned and at the polished point |
| train_rmse_obj_run_table | V | copied from the run table |
| remap_error | V | \|train_rmse_obj recomputed at the returned point - run-table value\| |
| mean_test_rmse_run_table | V | copied from the run table |
| mean_test_rmse_returned, mean_test_rmse_polished | V | mean of the three drive-cycle RMSEs at the returned and at the polished point |
| drive_short_polished, drive_mid_polished, drive_long_polished | V | per-cycle RMSE at the polished point |
| polish_evals | count | fmincon funcCount, i.e. objective evaluations including finite differences; `nan` without polish |
| polish_exitflag | MATLAB code | exit flag of fmincon (SQP, ≤ 600 evaluations, ≤ 200 iterations, OptimalityTolerance 1e-9, StepTolerance 1e-12, ConstraintTolerance 1e-10, central differences) on the SSE with box and linear τ constraints, started from the returned point. -99 if fmincon raised an error |
| polish_firstorderopt_solver | SSE per decade | fmincon `output.firstorderopt` for the SSE objective |
| chi_polished_v | V | χ at the polished point after clipping to the box |
| kkt_polished_v_per_decade | V/decade | KKT residual at the polished point |
| kkt_comp_polished_v | V | KKT complementarity gap at the polished point |
| constraint_violation_polished | decades | max(0, lb - x, x - ub, log10 τ_min - (log10 R_j + log10 C_j)) at the polished point |
| lambda_tau_solver | SSE per decade | fmincon `lambda.ineqlin` of the τ constraints, one per branch (returned order) |
| lambda_tau_polished | V/decade | multipliers of the τ constraints at the polished point (returned order) |
| polished_tau_at_bound | true/false | some polished τ_j ≤ τ_min·10^0.001 |
| vanishing_branch_max_voltage | V | `vanishing_branch` rows only: largest R_j among branches with C_j > 1e5 F, times max \|I\| of the training record; `nan` otherwise |
| pol_R0 | Ω | R0 of the polished phenotype |
| pol_R | Ω | branch resistances of the polished phenotype, sorted by ascending τ |
| pol_C | F | capacitances of the polished phenotype, same order |
| pol_tau | s | time constants of the polished phenotype, same order. For `vanishing_branch` rows, the returned phenotype is written in all four `pol_*` columns |
| polished_x | log10 Ω / log10 F | polished point as log10[R0, R1, C1, R2, C2] in the returned phenotype's branch order (not re-sorted); the returned point when there was no polish |

## 5. `results/rawtest_P_all.csv` and `results/evalwindow_P_all.csv`

One row per run of arm P. Both writers use the run's phenotype and the simulator of the driver.

### `rawtest_P_all.csv` (`analysis/r1_rawtest.m`)

| column | unit | meaning |
|---|---|---|
| arm_id, cell_id, temp_label, algorithm, seed | – | keys of the run row |
| code_hash, config_digest | – | copied from the run row |
| analysis_revision | text | \<bytes\>-\<Adler-32 in hex\> of the file `r1_rawtest.m` that wrote the table |
| drive_short_rmse_raw, drive_mid_rmse_raw, drive_long_rmse_raw | V | RMSE over all samples of each drive-cycle record at its stored sampling (median interval 0.1 s), with SOC counted at that sampling from the same initial SOC |
| mean_test_rmse_raw | V | mean of the three |
| mean_test_rmse_decimated | V | `mean_test_rmse` of the run table (2 s records), copied |
| n_short, n_mid, n_long | count | samples of the records at the stored sampling |

### `evalwindow_P_all.csv` (`analysis/r1_evalwindow.m`)

| column | unit | meaning |
|---|---|---|
| arm_id, cell_id, temp_label, algorithm, seed | – | keys of the run row |
| code_hash, config_digest | – | copied from the run row |
| analysis_revision | text | \<bytes\>-\<Adler-32 in hex\> of the file `r1_evalwindow.m` that wrote the table |
| mean_test_rmse_recomputed | V | mean of the three full-record RMSEs recomputed on the bundle's 2 s records; equal to the run-table value in all rows |
| mean_test_rmse_run_table | V | copied from the run table |
| drive_short_rmse_soc05, drive_mid_rmse_soc05, drive_long_rmse_soc05, mean_test_rmse_soc05 | V | RMSE over the samples of each record whose unclipped counted SOC is ≥ 0.05, and the mean of the three |
| drive_short_rmse_soc10, drive_mid_rmse_soc10, drive_long_rmse_soc10, mean_test_rmse_soc10 | V | the same with SOC ≥ 0.10 |
| n_short, n_short_soc05, n_short_soc10, n_mid, n_mid_soc05, n_mid_soc10, n_long, n_long_soc05, n_long_soc10 | count | samples of each record: all, SOC ≥ 0.05, SOC ≥ 0.10 |

## 6. `bundles/bundle_manifest.csv` and bundle variables

### `bundle_manifest.csv`

One row per bundle (99 bundles); `bundle_manifest.json` holds the same rows. HPPC stands for hybrid pulse power characterization, the pulse test of the data set from which the training records are taken.

| column | unit | meaning |
|---|---|---|
| bundle | text | `b_<cell>_<temp>_<excitation>_<sampling>.mat` |
| cell | id | cell |
| temp | text | 10c, 25c or 40c |
| excitation | text | `1C` or `C3`: pulse current of the training record |
| sampling | text | `dec`: every k-th sample with k = round(1.0 s / median stored interval), last sample kept. `raw`: as stored, after dropping non-finite samples and sorting by time |
| hppc_folder | text | first eight characters of the folder identifier of the pulse test in the data set |
| raw_file | text | file name of the pulse test in the data set |
| raw_sha256 | hex | SHA-256 of that file |
| bundle_sha256 | hex | SHA-256 of the bundle file |
| n | count | training samples |
| duration_s | s | last minus first time |
| dt_median_s, dt_min_s, dt_max_s | s | median / min / max sampling interval |
| i_min_a, i_max_a | A | min / max current (positive = charge) |
| n_c3_pulse_samples | count | samples with current in (-21, -17) A |
| v_min, v_max | V | min / max measured voltage |
| soc0 | – | initial SOC: inverse interpolation of the first voltage on the open-circuit-voltage curve, limited to [0, 1] |
| capacity_ah | Ah | capacity used for coulomb counting |
| soc_min | – | minimum unclipped counted SOC over the record |
| n_soc_ge_0p05, n_soc_ge_0p10 | count | samples with counted SOC ≥ 0.05 / ≥ 0.10: the window sizes of A3_soc05 / A3_soc10, which the driver compares with its own count |

### Variables of a bundle

Vectors are 1 × n doubles; text is char.

| variable | unit | meaning |
|---|---|---|
| source_name, source_doi, article_doi | text | name and DOIs of the data set (`CALB_L148N58A_Mendeley`, 10.17632/ycx459r5c3.2, 10.1016/j.dib.2025.111301) |
| cell_id | text | cell |
| temperature_c | °C | nominal temperature |
| capacity_ah_from_c20_discharge | Ah | capacity Q used for coulomb counting |
| ocv_soc, ocv_voltage | –, V | open-circuit-voltage curve with 401 points on SOC 0:0.0025:1, interpolated linearly at clip(SOC, 0, 1) |
| drive_short_\*, drive_mid_\*, drive_long_\* (each: time_s, current_a, voltage_v, temperature_c, soc0, folder_id, condition_label) | s, A, V, °C, –, text, text | held-out drive-cycle records: the stored record thinned with a 2 s target interval, last sample kept. Time starts at 0; soc0 is the initial SOC used for counting; folder_id is the folder identifier in the data set, which identifies the test; condition_label is a text label of the short, the mid and the long cycle (`DV_short_US06_like`, `DV_mid_WLTP_or_UDDS`, `DV_long_WLTP_or_UDDS`) |
| hppc_train_time_s, hppc_train_current_a, hppc_train_voltage_v, hppc_train_temperature_c | s, A, V, °C | training record from the fields `Times`, `CurrentA`, `VoltageV` and `TempC` of the data set. Non-finite samples dropped, sorted, time shifted to start at 0, then thinned or kept as stored |
| hppc_train_soc0 | – | as manifest `soc0` |
| hppc_train_folder_id | text | as manifest `hppc_folder` |
| hppc_train_condition_label | text | `HPPC_1Cpulse` or `HPPC_C3pulse` |

## Notes for users of the tables

**(a) `false` can mean "does not apply".** In the run tables, `false` in these columns also stands for "does not apply":
- `start_projected`: configurations other than lsqnonlin_reference and the hybrid;
- `lsq_obs_last_in_plateau`: configurations other than lsqnonlin_reference and the hybrid, and all soft-constraint runs;
- `hybrid_local_accepted`: configurations other than the hybrid;
- `repaired_final`: soft-constraint runs, which have no projection.

**(b) `actual_evals` can exceed `max_fes`.** In the 20 arms:
- mLSHADE_LR uses 690-738 evaluations (all its runs);
- Original_RDEx and PA_RDEx_dynamic_blockrobust use 601 with the one- and three-branch models (all runs of M_1rc and M_3rc);
- lsqnonlin_reference uses up to 606 with the two-branch model (648 of 9,510 runs) and up to 608 with the three-branch model (693 of 990);
- PA_RDEx_dynamic_hybrid_lsq uses up to 606 (1,423 of 8,520 runs).

What `conv_100` and `final_objective` then mean:
- `conv_100` is the best value within the first `max_fes` evaluations.
- For the interface optimizers, `final_objective` is the best value over all evaluations, so it can be lower than `conv_100`.
- For lsqnonlin_reference, `final_objective` is the objective at the returned point, which can lie slightly below or above `conv_100`.
- For the hybrid, the `conv_*` columns stop with the global stage, and `final_objective` is the block-robust objective at the accepted point.

**(c) Tolerance of the time-constant bound in A1_soft.** `admissible` compares τ_j with τ_min without tolerance; in A1_soft, 823 of 3,960 runs are not admissible. The degeneracy map of the article counts a solution as outside the bound when τ_j is more than 1e-3 decade below τ_min, so the two counts differ.

**(d) Branch order in the certify tables.**
- `polished_x`, `lambda_tau_returned`, `lambda_tau_solver` and `lambda_tau_polished` list the branches in the order of the returned phenotype.
- `pol_R`, `pol_C` and `pol_tau` are re-sorted by ascending τ of the polished point.
- Where the polish reversed the order of the two time constants, the two orders differ.

**(e) `tier` is a group label.** The column is a label used by the driver and is not a statement about competition results.
- `2025_champion` marks the optimizers after the 2024 and 2025 competition entries: Original_RDEx, RDE, L_SRTDE and mLSHADE_LR, loaded from `code/algorithms/cec2025/`.
- `2017_classic` marks JSO, L_SHADE and LSHADE_SPACMA, loaded from `code/algorithms/cec2017/`.
- The other values (`physics_aware_rdex`, `physics_aware_hybrid`, `deterministic_reference`, `simple_baseline`) and the parts `PA_` and `dynamic` of configuration names are names only. The baseline of the article is `Original_RDEx`.

**(f) Columns to read as text:** `code_hash`, `config_digest` and `analysis_revision` in the tables, and `hppc_folder` in the bundle manifest. Some values consist of digits only, and some look like numbers in exponent notation (for example the `hppc_folder` value `33e75578`); a CSV reader that guesses types changes them.
