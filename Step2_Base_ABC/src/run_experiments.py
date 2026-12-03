"""Run ABC on 5 benchmark functions; export reproducible CSV and graphs."""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from abc_optimizer import abc_optimize
from benchmarks import BENCHMARKS


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument('--runs', type=int, default=30)
    parser.add_argument('--cycles', type=int, default=2000)
    parser.add_argument('--colony-size', type=int, default=20)
    parser.add_argument('--seed-start', type=int, default=100)
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    if args.runs < 1:
        parser.error('--runs must be at least 1')
    folder = args.output
    (folder / 'results').mkdir(parents=True, exist_ok=True)
    (folder / 'figures').mkdir(parents=True, exist_ok=True)
    detailed = []
    summaries = []
    history = {}
    for bench in BENCHMARKS:
        print(f'{bench.name}: {args.runs} runs × {args.cycles} cycles', flush=True)
        vals = []
        traces = []
        nfe = []
        for r in range(args.runs):
            seed = args.seed_start + r
            result = abc_optimize(
                bench.objective, bench.dimension, (bench.low, bench.high),
                colony_size=args.colony_size, cycles=args.cycles, seed=seed,
            )
            vals.append(result.best_value)
            traces.append(result.convergence)
            nfe.append(result.evaluations)
            detailed.append(dict(function=bench.name, seed=seed, dimension=bench.dimension,
                                 best_value=result.best_value, evaluations=result.evaluations,
                                 scout_resets=result.scout_resets))
        vals = np.asarray(vals)
        stack = np.stack(traces)
        mean_trace = np.mean(stack, axis=0)
        history[bench.name] = stack
        summary = dict(function=bench.name, dimension=bench.dimension, runs=args.runs,
                       cycles=args.cycles, colony_size=args.colony_size,
                       bound_low=bench.low, bound_high=bench.high,
                       mean=float(vals.mean()), std=float(vals.std(ddof=1)) if args.runs > 1 else 0.0,
                       best=float(vals.min()), worst=float(vals.max()),
                       mean_evaluations=float(np.mean(nfe)),
                       paper_mean=bench.paper_mean if bench.original else None,
                       paper_std=bench.paper_std if bench.original else None,
                       comparable_paper_table=bench.original)
        summaries.append(summary)

        fig, ax = plt.subplots(figsize=(8, 5))
        ax.semilogy(np.arange(args.cycles + 1), np.maximum(mean_trace, 1e-16), linewidth=1.7)
        ax.set(title=f'ABC convergence | {bench.name} | {args.runs} independent runs',
               xlabel='Cycle', ylabel='Mean global-best objective (log scale)')
        ax.grid(alpha=0.25)
        fig.tight_layout()
        fig.savefig(folder/'figures'/f'{bench.name.lower()}_convergence.png', dpi=160)
        plt.close(fig)
        np.savetxt(folder/'results'/f'{bench.name.lower()}_traces.csv',
                   np.column_stack((np.arange(args.cycles + 1),stack.T)),
                   delimiter=',', header='cycle,' + ','.join(f'seed_{args.seed_start+i}' for i in range(args.runs)), comments='')
        print('   mean=', summary['mean'], 'std=', summary['std'],flush=True)

    for name, rows in [('all_runs.csv', detailed), ('summary.csv', summaries)]:
        with (folder / 'results' / name).open('w', encoding='utf8', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    with (folder / 'results' / 'run_settings.json').open('w', encoding='utf8') as f:
        json.dump(dict(runs=args.runs, cycles=args.cycles, colony_size=args.colony_size,
                       seed_start=args.seed_start, tested=[x.name for x in BENCHMARKS],
                       original_report='Karaboga TR06 (2005)'),f,indent=2)
    print('Saved summaries to', folder / 'results' / 'summary.csv',flush=True)


if __name__ == '__main__':
    main()
