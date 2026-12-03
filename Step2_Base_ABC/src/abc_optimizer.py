"""Readable implementation of the basic Artificial Bee Colony (ABC) method.

The algorithmic phases match Karaboga, TR06 (2005), section III.
Specific implementation decisions not uniquely specified by the original
pseudocode (fitness transform, coordinate perturbation, probability sampling,
clipping at search bounds) are documented in README.md.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Callable
import numpy as np


@dataclass
class ABCResult:
    best_position: np.ndarray
    best_value: float
    convergence: np.ndarray  # global best-so-far after each cycle, including cycle 0
    evaluations: int
    scout_resets: int


def _fitness(values: np.ndarray) -> np.ndarray:
    """Standard positive fitness transformation for minimization objectives."""
    values = np.asarray(values, dtype=float)
    return np.where(values >= 0, 1.0 / (1.0 + np.maximum(values, 0.0)), 1.0 + np.abs(values))


def abc_optimize(
    objective: Callable[[np.ndarray], float],
    dimension: int,
    bounds: tuple[float, float],
    *,
    colony_size: int = 20,
    cycles: int = 2000,
    limit: int | None = None,
    seed: int = 100,
) -> ABCResult:
    """Minimize a function with equal numbers of employed and onlooker bees.

    One food source per employed bee; at most one abandoned source reset
    by a scout each cycle. Global best is protected from scout resets.
    """
    if dimension < 1 or colony_size < 4 or colony_size % 2 or cycles < 1:
        raise ValueError('dimension>=1, even colony_size>=4, cycles>=1 required')
    low, high = bounds
    if not np.isfinite([low, high]).all() or low >= high:
        raise ValueError('bounds must be finite with low < high')
    n_food = colony_size // 2
    if limit is None:
        limit = n_food * dimension
    if limit < 1:
        raise ValueError('limit must be positive')

    rng = np.random.default_rng(seed)
    food = rng.uniform(low, high, size=(n_food, dimension))
    values = np.array([objective(x) for x in food], dtype=float)
    evaluations = n_food
    if not np.all(np.isfinite(values)):
        raise ValueError('objective produced a non-finite value')
    failures = np.zeros(n_food, dtype=np.int64)
    best_idx = int(np.argmin(values))
    best_value = float(values[best_idx])
    best_position = food[best_idx].copy()
    convergence = np.empty(cycles + 1)
    convergence[0] = best_value
    resets = 0

    def try_neighbor(i: int) -> None:
        nonlocal evaluations
        # k is selected uniformly from all other food sources.
        k = int(rng.integers(0, n_food - 1))
        if k >= i:
            k += 1
        j = int(rng.integers(0, dimension))
        phi = float(rng.uniform(-1, 1))
        candidate = food[i].copy()
        candidate[j] = np.clip(food[i, j] + phi * (food[i, j] - food[k, j]), low, high)
        candidate_value = float(objective(candidate))
        evaluations += 1
        if not np.isfinite(candidate_value):
            raise ValueError('objective produced a non-finite value')
        if candidate_value < values[i]:
            food[i] = candidate
            values[i] = candidate_value
            failures[i] = 0
        else:
            failures[i] += 1

    for cycle in range(1, cycles + 1):
        # 1. Employed bee search
        for i in range(n_food):
            try_neighbor(i)
        # 2. Roulette-wheel source selection for onlookers
        fitness = _fitness(values)
        probabilities = fitness / np.sum(fitness)
        for _ in range(n_food):
            selected = int(rng.choice(n_food, p=probabilities))
            try_neighbor(selected)
        # 3. One scout may replace the most exhausted source
        abandoned = int(np.argmax(failures))
        if failures[abandoned] >= limit:
            food[abandoned] = rng.uniform(low, high, dimension)
            values[abandoned] = float(objective(food[abandoned]))
            evaluations += 1
            failures[abandoned] = 0
            resets += 1
        # 4. Preserve global best-so-far (elitist reporting, not elite insertion)
        current_best = int(np.argmin(values))
        if values[current_best] < best_value:
            best_value = float(values[current_best])
            best_position = food[current_best].copy()
        convergence[cycle] = best_value

    return ABCResult(best_position, best_value, convergence, evaluations, resets)
