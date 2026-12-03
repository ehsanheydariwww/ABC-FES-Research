# ABC-FES-Research

Reproducibility repository for Ehsan Heydari’s empirical study of function-evaluation-budget-dependent abandonment thresholds in artificial bee colony (ABC).

## Repository map

| Directory | Contents |
|---|---|
| [Step2_Base_ABC](Step2_Base_ABC/) | Original Python baseline, tests, five functions, 150 archived runs, plots and replay evidence |
| [Step3_FES_ABC](Step3_FES_ABC/) | Implemented schedule and link to the shared C++ source |
| [Step4_Experiments](Step4_Experiments/) | C++17 engines, analysis scripts, raw results, traces, plots and reproducibility instructions |
| [Step5_Final_Results](Step5_Final_Results/) | Index of manuscript-supporting data and SAL sensitivity supplement |

## Reproduce

From the repository root, install Python dependencies and use a GCC/g++ compiler supporting C++17 and OpenMP for the main experiments. On Windows, use an appropriate GCC environment.

```bash
python -m pip install -r requirements.txt
cd Step2_Base_ABC
python -m unittest discover -s tests -v
python src/run_experiments.py --runs 3 --cycles 100 --output quick_demo
# Original full settings (separate output):
python src/run_experiments.py --runs 30 --cycles 2000 --colony-size 20 --seed-start 100 --output new_full_run
cd ../Step4_Experiments
python run.py --mode quick --threads 4
python run.py --mode full --threads 4
python run_iap.py --threads 4 --primary-root reproduced_full
```

Quick runs are smoke tests only. The original Python stage is cycle-limited; the C++ study uses exactly 40,000 objective evaluations per run. See the experiment README for the detailed settings and limitations. Reproduced results are written separately from archived results when using the commands above. Exact numerical reproduction across compilers and environments is not guaranteed.

## Archived study scope

- Primary: 12 configurations × 30 problem settings × 30 seeds = 10,800 runs.
- IAP supplement: 900 runs; combined main comparison: 11,700 runs and 468 million evaluations.
- SAL sensitivity: 540 records, 480 additional unique runs after accounting for 60 overlapping records.
- The 30 settings comprise 23 classical functions, two engineering problems and five bridge settings matching the original Python benchmarks.

The original Python baseline has 150 separate historical runs. The FES-dependent concept has prior art; the study evaluates a specific decreasing schedule. ABC achieved the best aggregate rank in the ABC-inclusive study; the main FES hypotheses were not confirmed. See the experiment README and manuscript for caveats.

## Archive integrity

Run `python verify_archive.py` from this directory to check archived run counts, seed coverage, budget and file hashes. It does not rerun optimization. `SHA256SUMS.txt` covers the files provided in this archive.

## Publication and rights

The original Step 2 GitHub repository is separate and is not modified by this package. The complete manuscript is not published here. No software or data license is asserted; the author must review rights and choose whether to add a license before publishing. The repository URL should be added to the manuscript only after publication and verification.
