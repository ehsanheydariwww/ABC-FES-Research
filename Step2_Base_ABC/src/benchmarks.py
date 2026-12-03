"""Five standard continuous minimization test functions.

The first three definitions, dimensions, and domains follow Karaboga TR06 (2005).
Ackley and Griewank are supplementary tests, not reported by the TR06 paper.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Callable
import numpy as np


@dataclass(frozen=True)
class Benchmark:
    name: str
    dimension: int
    low: float
    high: float
    objective: Callable[[np.ndarray], float]
    paper_mean: float | None = None
    paper_std: float | None = None
    original: bool = False


def sphere(x: np.ndarray) -> float:
    return float(np.sum(np.square(x)))


def rosenbrock(x: np.ndarray) -> float:
    return float(np.sum(100 * (x[1:] - x[:-1] ** 2) ** 2 + (1 - x[:-1]) ** 2))


def rastrigin(x: np.ndarray) -> float:
    return float(10 * x.size + np.sum(x * x - 10 * np.cos(2 * np.pi * x)))


def ackley(x: np.ndarray) -> float:
    return float(-20 * np.exp(-0.2 * np.sqrt(np.mean(x**2))) - np.exp(np.mean(np.cos(2 * np.pi * x))) + 20 + np.e)


def griewank(x: np.ndarray) -> float:
    i = np.arange(1, x.size + 1)
    return float(1 + np.sum(x * x) / 4000 - np.prod(np.cos(x / np.sqrt(i))))


BENCHMARKS = [
    Benchmark('Sphere', 5, -100.0, 100.0, sphere, 4.45e-17, 1.13e-17, True),
    Benchmark('Rosenbrock', 2, -2.048, 2.048, rosenbrock, 0.002234, 0.002645, True),
    Benchmark('Rastrigin', 10, -600.0, 600.0, rastrigin, 4.68e-17, 2.64e-17, True),
    Benchmark('Ackley', 10, -32.768, 32.768, ackley),
    Benchmark('Griewank', 10, -600.0, 600.0, griewank),
]
