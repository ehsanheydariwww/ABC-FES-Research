# Step 3 — FES-ABC

The proposed experimental schedule changes only the global abandonment threshold of the shared ABC engine. With N = 10 food sources, dimension D, L0 = N × D, used evaluations FEs and budget B, the implemented rule is `max(1, lround(L0 * (1 - alpha * min(1, FEs/B))))`, evaluated after the employed and onlooker phases, before the scout decision. Alpha is 0.25, 0.50 or 0.75. `lround` rounds halfway cases away from zero. The same source contains the original ABC, SAL, DIV and fixed-limit controls.

- [Actual implementation](../Step4_Experiments/src/experiment.cpp)
- [Run instructions](../Step4_Experiments/README.md)
- [Problem definitions](../Step4_Experiments/results/problems.csv)

This is an empirical comparison of a decreasing schedule, not a claim that FES-based adaptation is unprecedented. DIV-ABC is a study-defined control, and IAP is a component-level comparison, not a published global adaptive limit.
