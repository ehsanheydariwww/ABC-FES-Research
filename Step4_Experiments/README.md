# Evaluation-budget-dependent abandonment limits in ABC

Reproducibility materials for an empirical study of a decreasing function-evaluation-based abandonment threshold in a common ABC engine. The study does **not** claim that FES-dependent limits are a new general concept: Wang et al. (2023) already used an increasing FES-dependent limit in SaMABC. This repository evaluates the opposite, decreasing direction while holding the common ABC search engine fixed.

## Reproduce
Requires Python 3, GCC/g++ with C++17 and OpenMP.
```bash
python -m pip install -r requirements.txt
python run.py --mode quick --threads 4
python run.py --mode full --threads 4
python run_iap.py --threads 4 --primary-root reproduced_full
```
Quick is a smoke test only. The primary comparison contains 10,800 runs (12 configurations × 30 problem settings × 30 seeds). IAP-ABC adds 900 runs. Together, the 13-configuration joint comparison contains 11,700 runs and 468 million objective evaluations. A separate SAL sensitivity sweep contains 540 records (two Griewank settings × three W values × three delta values × 30 seeds); 60 records exactly repeat the primary SAL-ABC settings, so the sweep adds 480 distinct runs. Counting unique experiments across all components gives 12,180 runs and 487.2 million objective evaluations. New output is written separately. See run.py and run_iap.py for options.

## Files
- `src/experiment.cpp`: common ABC engine and objective definitions.
- `src/iap.cpp`: extracted individual-abandonment component from Chen et al. (2023), DOI: 10.3390/rs15174312; not the full OABC method.
- `src/analyze.py` and `src/analyze_iap.py`: statistical analysis and plots.
- `results/all_runs.csv` and `results/traces.csv`: primary comparison data.
- `results/sal_sensitivity.csv` and `results/sal_sensitivity_summary.csv`: separate SAL sensitivity sweep.
- `supplemental/results/sal_sensitivity_stats.csv`: paired Wilcoxon comparisons against the reference SAL setting, with Holm correction.
- `supplemental/results/iap_runs.csv` and `iap_traces.csv`: additional IAP data.
- `results/problems.csv`: exact dimensions, bounds and reference values.
- `figures/` and `supplemental/figures/`: plots.

DIV-ABC is a study-defined control. IAP is not a global diversity-based limit. ABC achieved the lowest aggregate rank; none of the central FES hypotheses was confirmed. Raw zeros are recorded numerical zeros.

No license is asserted in this archive; the author must review rights and choose a license before public publication. All data, references and manuscript claims require author verification before submission.
