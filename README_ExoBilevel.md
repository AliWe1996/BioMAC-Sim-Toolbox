# Exoskeleton controller optimisation

Bilevel optimisation of ankle exoskeleton controllers, based on the BioMAC-Sim-Toolbox.
The outer loop searches the parameters of a Bézier torque profile (Bayesian optimisation
or CMA-ES). The inner loop solves a gait optimal control problem with IPOPT and returns
the simulated metabolic cost.

The question behind the current work: does a controller optimised for one person perform
better than one optimised for the whole group?

The code started as part of the MSc thesis *Individual Exoskeleton Controller Optimisation
Using Bilevel Optimisation and Optimal Control* (D. Rathnayaka, FAU, 2026) and was extended
for a paper.

## Report

**[BiExo working report (PDF)](BiExo%20working%20report.pdf)**, 23 December 2026, describes the
experiments, every step of the analysis, the results, the limitations and the next steps. It
is an internal working report and has not been peer reviewed.

## Current state

As of the report of 23 December 2026:

- **Main result** (seven participants, peak torque 1.0 Nm/kg): compared with walking with the
  unpowered exoskeleton, the simulated metabolic cost fell by 16.1 % with the default
  controller, 23.3 % with the group controller and 25.1 % with the personal controllers.
- **Benefit of personalisation:** 1.8 percentage points over the group controller (95 % CI
  1.1 to 2.6). Across all six final runs it was between 0.6 and 1.8 points.
- **These savings are model predictions.** Metabolic cost was not measured in this cohort. In
  an earlier cohort, the simulations matched the measured group mean, but not the individual
  savings.
- **Hardware data** (controllers of the thesis pipeline): the predicted changes in ankle motion did not agree with the measured
  ones for most participants.

Open points for the code and simulations:

- The time-based and angle-based comparison (`v3tb*`, `v3ab*`) has no leave-one-out and no
  cross-evaluation yet.
- The onset angle is read at 15 % of the gait cycle, although the documentation says 30 %.
  This still has to be checked on the hardware.
- Both validation solves failed for one participant of the earlier cohort (B1).

### Analysis steps and code

The step numbers are those of the report. All scripts are in `paper_runs/`.

| Step | Variant | Question | Scripts | Status |
|---|---|---|---|---|
| 1 | `v1` | Repair of the thesis pipeline (missing exoskeleton mass) | `stage1_baselines.m`, `run_stages234.m` | Sensitivity record only |
| 2 | | Why were the predicted savings low? | `stage6_sensitivity.m`, `stage7_ig_params.m`, `stage8_wreg.m`, `stage9_biorob_cohort.m`, `stage10_biorobstyle_thesis.m` | Done |
| 3 | `v2` | Refined inner loop, shape parameters only | `run_v2.m` | Supplement; baseline for step 4 |
| 4 | `v3fix` | Shape and timing at 1.0 Nm/kg | `run_v3fix.m`, `run_ms.m`, `run_ms_finalize.m` | **Main result** |
| 5 | `v3mus` | Individualised muscle parameters | `run_v3mus.m`, `run_ms.m`, `run_ms_finalize.m` | Robustness check |
| 6 | `v3tb054`, `v3tb065`, `v3ab054`, `v3ab065` | Time-based against angle-based control | `run_pc.m` | Done, see open points |
| 7 | | Looser tracking (P2, P4, P6) | `test_tracking.m` | Pilot |
| Validation | `v2` settings | Comparison with measured savings in the earlier cohort | `stage11_biorob_final.m` | Done, B1 missing |

The variant `v3` (`run_v3.m`) contains an error in the torque extrapolation and was replaced
by `v3fix`. The result folders named in the report are not part of this repository.

## Code

| Path | Content |
|---|---|
| `ExampleScripts/+BiExoPaper` | Functions of the paper pipeline; all settings and variants are in `config.m` |
| `paper_runs/` | Paper pipeline: `run_*.m` start complete runs, `stage*.m` are the single steps, `*.py` make the figures |
| `ExampleScripts/+BIOROB2024` | Thesis pipeline, see below |
| `ExampleScripts/+StableBilevel` | Variant with a two-parameter search and a shared initial design |
| `repeatSolveNoiseTest.m` | Repeated inner-loop solves from perturbed initial guesses |
| `src/model/gait2dc/@Gait2dc_HumoAnkle` | 2D gait model with ankle exoskeleton |
| `src/problem/@Collocation_Humotech` | Optimal control problem with exoskeleton dynamics |

Changes to the toolbox itself:

- `Gait2dc.setExtraMass` stores additional masses (e.g. of the exoskeleton), so they are
  kept when the model is initialised again.
- `Collocation` replaces NaN and infinite constraint values with large numbers instead of
  stopping in the debugger. This applies to all simulations on this branch.

## Requirements

- MATLAB with IPOPT, see [README.md](README.md)
- Statistics and Machine Learning Toolbox, Parallel Computing Toolbox
- For the figures: Python 3 with numpy, pandas, scipy and matplotlib

## Data

Participant data and results are not included in this repository. Please contact the
authors about access. The scripts expect these folders:

| Folder | Content | Used by |
|---|---|---|
| `data/ExoBilevel` | Tracking data of P1 to P7 | Thesis pipeline, paper variant `v1`, `+StableBilevel` |
| `data/ExoBilevel_sd` | The same data, with standard deviations for normalising the tracking | Paper variants `v2` and `v3*` |
| `data/BIOROB24` | Data of an earlier study, for validation | `stage9_biorob_cohort.m`, `stage11_biorob_final.m` |
| `results_final` | Results of the thesis pipeline | Paper variants `v1` and `v2`, `reproduceLoggedCosts.m` |

The file names per participant are listed in `ExampleScripts/+BiExoPaper/config.m`.
Values measured per participant (torque, ankle motion, ratings) are replaced by `NaN` in
`config.m`, `make_figures.py` and `make_figures_metabolic.py`. Fill them in locally if you
need these comparisons.

## Running the paper pipeline

The variant is set with the environment variable `BIEXO_VARIANT` and written to its own
results folder. The run scripts set it themselves. Create `paper_runs/logs` first, then
start a run in MATLAB:

```matlab
run('paper_runs/run_v2.m')      % v2: baselines, needed by all v3 variants
run('paper_runs/run_v3fix.m')   % timing-based controller at 1 Nm/kg
run('paper_runs/run_v3mus.m')   % the same with individual muscle parameters
run('paper_runs/run_ms.m')      % multi-start evaluation of v3fix and v3mus
run('paper_runs/run_ms_finalize.m')   % final solutions and figure data for v3fix and v3mus
run('paper_runs/run_pc.m')      % comparison at 0.54 and 0.65 Nm/kg
```

On macOS, `paper_runs/launch.sh run_v2` runs a script in the background. It expects MATLAB
R2025b in `/Applications`. Runs take a long time, but they can be continued: finished jobs
are skipped. The number of parallel workers is set with `BIEXO_NWORKERS` (default 7). For a
short test with two participants, set `BIEXO_TEST=1`.

Always start the scripts as a whole. Running single sections in the editor does not work,
because the scripts find the repository from their own location.

## Thesis pipeline

| Script in `ExampleScripts/+BIOROB2024` | Purpose |
|---|---|
| `Runmain_BO_P2.m`, `runBilevel_BO_P2.m` | Main script and outer loop with Bayesian optimisation |
| `runMain_P2.m`, `runBilevel_P2.m` | Main script and outer loop with CMA-ES |
| `bilevelInnerSolve.m` | Inner loop, used by both |
| `runMain_final_P1.m` | Final simulations: no exoskeleton, unpowered, default and optimised controller |

The participant is selected with the file names and the result folder at the top of each
script. The random seed is set with `rngSeed` in the outer-loop scripts.

In the thesis pipeline, the exoskeleton mass is lost when the initial guess is loaded. The
paper pipeline corrects this; see the notes in `+BiExoPaper/config.m`.
