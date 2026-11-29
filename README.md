# Identification of battery equivalent-circuit models on eleven public cells: code, records and run tables

This repository accompanies the article

> *The identification pipeline decides whether method rankings for battery equivalent-circuit models transfer across temperature: a factor-toggle benchmark study on eleven public lithium-ion cells*

It contains the identification code, the records it was run on, and the table of every identification run of the article (51,150 runs: 10,890 of the reference pipeline, from eleven identification configurations, eleven cells, three temperatures and 30 seeds, and 40,260 of the variants of the factor-toggle test).

## Contents

| Path | What it holds |
|---|---|
| `code/` | The identification driver `r1_driver.m` (model, training objectives, constraint handling, the eleven configurations), the interface between the optimizers and the battery objective (`proxy/`), and two optimizer implementations (`algorithms/`, see `THIRD_PARTY.md`). |
| `launch/r1_launch.py` | The definition of every run of the article (reference pipeline and variants) and the launcher that starts them. |
| `bundles/` | The records as used by the runs: for each cell and temperature the training record (1C or C/3 pulses, thinned to 1 s or as stored at 0.1 s), the three held-out drive cycles, the open-circuit-voltage curve and the capacity. `bundle_manifest.csv` lists them. |
| `runs/` | One table per arm (the reference pipeline or one of its variants), cell and temperature, with one row per run: settings, returned parameters, training error, held-out error on each drive cycle, and the number of model evaluations used. |
| `analysis/` | Three MATLAB functions that evaluate the returned solutions: the first-order check of the least-squares and hybrid solutions (`r1_certify.m`), and the held-out error on parts of the test records (`r1_evalwindow.m`) and on the test records at 0.1 s (`r1_rawtest.m`). |
| `certify/`, `results/` | The tables written by these three functions for the runs of the article. |
| `sensitivity/` | The sensitivity run of Appendix A.1 of the article: the baseline optimizer with two rules restored (`RDEx.m`) and the tables of its runs. |
| `tests/r1_selftest.m` | Self-test of the driver. |
| `docs/FIELDS.md` | Meaning and unit of every column of the tables. |
| `THIRD_PARTY.md` | Sources and licences of the optimizer codes. |

## Names used in the tables

| In the article | In the tables and the code |
|---|---|
| reference pipeline | arm `P` |
| variant of the pipeline (factor-toggle test) | arm; column `arm_id` and the folders of `runs/` (`docs/FIELDS.md`, Section 1) |
| identification configuration | column `algorithm` |
| baseline | `Original_RDEx` |
| block-robust, hybrid, least squares | `PA_RDEx_dynamic_blockrobust`, `PA_RDEx_dynamic_hybrid_lsq`, `lsqnonlin_reference` |
| held-out error (the evaluation metric) | column `mean_test_rmse`, in volts |

## Data source

All measurements come from the public characterization data set of CALB L148N58A cells: Fasolato, Blasuttigh, Galuppini and Raimondo, *A dataset for large prismatic lithium-ion battery cells (CALB L148N58A): comprehensive characterization and real-world driving cycles*, Mendeley Data, version 2, DOI 10.17632/ycx459r5c3.2, licensed CC BY 4.0; described in Data in Brief, DOI 10.1016/j.dib.2025.111301. The bundles in this repository are derived from it: the records were sorted by time and thinned as described in the article (the files marked `raw` keep the stored sampling) and stored together with the open-circuit-voltage curve and the capacity of the same cell and temperature. `bundles/bundle_manifest.csv` names the file of the data set from which each training record was built.

## Requirements

- MATLAB R2024a with the Optimization Toolbox; the two optimizer files under `code/algorithms/` also call `normrnd` of the Statistics and Machine Learning Toolbox.
- Python 3 for the launcher (standard library only).

## Repeating the identification runs

From the root of the repository:

```
python launch/r1_launch.py plan
python launch/r1_launch.py campaign <processes> [arm ...]
```

`plan` prints the arms with their settings and numbers of runs and starts nothing. `campaign` writes the configuration files to `launch/configs/campaign/` and starts MATLAB processes that run `code/r1_driver.m`; without arm names it starts every arm. The runs of the article took about 25 hours of computing time in total, 17 of them for arm `A5_raw` (column `runtime_sec`). The launcher calls `matlab`; if MATLAB is not on the search path, enter its full path in the line `MATLAB = ...` of the launcher.

Work on a copy of the repository: the driver replaces the run tables of the jobs it runs, and it writes a completion record (`.done`) next to each table and a log for every process. Every run uses one computational thread and sets its own seed, so a repeated run with the same MATLAB release is expected to return the same row apart from the run time and the code hash (`docs/FIELDS.md`, Section 3).

With the code in this repository, every variant of the factor-toggle test can be run, and six of the eleven configurations of the reference pipeline. Arm `P` is complete only with the five optimizer implementations that are not redistributed here (`THIRD_PARTY.md`): without them the driver writes the rows of these five configurations with the status `failed`.

## Evaluating the returned solutions

In MATLAB, from the root of the repository:

```
setenv('R1_ROOT', pwd); addpath('code'); addpath('analysis');
r1_certify('A2_tau1,A2_tau2', 'check')     % first-order check       -> certify/certify_check.csv
r1_evalwindow('check', '')                 % states of charge >= 5 % and >= 10 % -> results/evalwindow_P_check.csv
r1_rawtest('check', '')                    % test records at 0.1 s   -> results/rawtest_P_check.csv
```

The first argument of `r1_certify` lists the arms to check. The second argument of the other two functions limits them to some cells (for example `'59294,59485'`); when it is empty they evaluate all cells. `r1_rawtest` reads, for every cell and temperature, a file `bundles_rawtest/rawtest_<cell>_<temp>.mat` (temperature written as `10c`, `25c` or `40c`) that holds the variables of the bundle of that cell and temperature (`docs/FIELDS.md`, Section 6), with the three drive-cycle records at their stored sampling in place of the 2 s records. These files take 270 MB and are not part of the repository.

## Self-test of the driver

```
matlab -nojvm -batch "setenv('R1_ROOT', pwd); addpath('code'); addpath('tests'); r1_selftest"
```

The self-test checks the simulator, the two training objectives, the projection onto the admissible set, the training window and the least-squares residual. On one data bundle, the self-test perturbs the held-out voltage, current and initial state of charge. It checks that the objective values and residuals at the sampled parameter points stay the same and that each available configuration returns the same parameter vector. This last part runs every configuration whose optimizer implementation is in the code folder, six of the eleven with this repository, and names the others at the end of its output.

## Sensitivity run

`sensitivity/RDEx.m` is the optimizer file of the baseline with two rules restored to those of the competition code (Appendix A.1 of the article), and `sensitivity/runs/S_rules/` holds the tables of the 3,960 runs made with it: baseline, block-robust, hybrid and least squares under the settings of the reference pipeline. To repeat the run, work on a copy of the repository, put this file in place of `code/algorithms/cec2025/RDEx_SOP/RDEx.m`, add the line

```
arms.append(arm("S_rules", PANEL4, make_jobs(CELLS, T3)))
```

to `campaign_arms()` in `launch/r1_launch.py`, before `return arms`, and start `python launch/r1_launch.py campaign <processes> S_rules`. The tables are written to `runs/S_rules/` and can be compared with those in `sensitivity/runs/S_rules/`.

## Relation to the runs of the article

The run tables, the bundles and the tables in `certify/` and `results/` are the files on which the article is based. The launcher defines the runs of the article only, and the self-test leaves out the configurations whose implementation is not included. The columns `code_hash` and `analysis_revision` identify the files with which a table was written, so runs and evaluations made with this repository write other values in these two columns.

## Licence and citation

The code written for the study is released under the MIT License (`LICENSE`). The two optimizer files under `code/algorithms/` and `sensitivity/RDEx.m` are distributed under the GNU General Public License, version 3 (`THIRD_PARTY.md`); the MIT License does not cover them. The run tables and the tables in `certify/` and `results/` are released under CC BY 4.0. The bundles are derived from the data set named above, which is licensed CC BY 4.0; cite the data set when you use them. When you use this repository, please cite the article.
