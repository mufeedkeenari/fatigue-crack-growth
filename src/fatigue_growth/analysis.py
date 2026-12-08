"""Grid alignment and grouped evaluation for fatigue crack growth data."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

FloatArray = NDArray[np.float64]


@dataclass(frozen=True)
class PairedTrace:
    position_mm: FloatArray
    rate_um_cycle: FloatArray
    intensity_mpa_sqrt_m: FloatArray
    method: str
    outside_support: int


def align_by_position(growth: ArrayLike, intensity: ArrayLike) -> PairedTrace:
    """Pair two (position, measurement) tables without extrapolation.

    Preserve original row pairing on identical grids, including repeats.
    On other grids average duplicate intensity nodes before interpolation.
    Retain row order from the growth table.
    """
    growth, intensity = [np.asarray(table, dtype=float) for table in (growth, intensity)]
    if any(table.ndim != 2 or table.shape[1] != 2 or not len(table)
           or not np.isfinite(table).all() for table in (growth, intensity)):
        raise ValueError("Each table must have two finite columns and at least one row.")
    positions, rates = growth.T
    nodes, delta_k = intensity.T
    if np.array_equal(positions, nodes):
        return PairedTrace(positions.copy(), rates.copy(), delta_k.copy(), "shared grid", 0)
    nodes, inverse, counts = np.unique(nodes, return_inverse=True, return_counts=True)
    if len(nodes) < 2:
        raise ValueError("Interpolation requires two distinct intensity positions.")
    averaged = np.bincount(inverse, weights=delta_k) / counts
    supported = (positions >= nodes[0]) & (positions <= nodes[-1])
    x = positions[supported]
    return PairedTrace(x, rates[supported], np.interp(x, nodes, averaged),
                       "linear interpolation", int((~supported).sum()))


def nominal_edge_intensity(position_mm: FloatArray, peak_force_kn: float) -> FloatArray:
    """Mode-I range for a straight single-edge crack in a finite-width plate."""
    ratio = position_mm / 50
    shape = 1.12 - 0.231 * ratio + 10.55 * ratio**2 - 21.72 * ratio**3 + 30.39 * ratio**4
    stress_range_mpa = 0.9 * peak_force_kn * 1000 / (50 * 4)
    return stress_range_mpa * np.sqrt(np.pi * position_mm / 1000) * shape


def regression_data(trace: PairedTrace, peak_force_kn: float, window_mm: tuple[float, float]):
    """Build log-rate response and three Paris-type model designs."""
    x, growth, local_k = trace.position_mm, trace.rate_um_cycle, trace.intensity_mpa_sqrt_m
    keep = (x >= window_mm[0]) & (x <= window_mm[1]) & (growth > 0) & (local_k > 0)
    x, growth, local_k = x[keep], growth[keep], local_k[keep]
    if not len(x):
        raise ValueError("No positive paired observations in the analysis window.")
    ones = np.ones_like(x)
    nominal = np.column_stack([ones, np.log(nominal_edge_intensity(x, peak_force_kn) / 25)])
    measured = np.column_stack([ones, np.log(local_k / 25)])
    hole = np.maximum(0, 1 - np.abs(x - 25) / 5)
    designs = {
        "nominal_edge": nominal,
        "source_local": measured,
        "source_local_plus_position": np.column_stack([measured, hole]),
    }
    return np.log(growth), designs


def leave_one_lab_out(observations):
    """Fit and score every model with equal weight per lab and trace within lab."""
    by_lab = defaultdict(list)
    for trace_id, (lab, response, design) in observations.items():
        by_lab[lab].append((trace_id, response, design))
    if len(by_lab) < 2:
        raise ValueError("At least two laboratories are needed.")

    models = next(iter(observations.values()))[2]
    results = {name: {"labs": {}} for name in models}
    for held_out, test in by_lab.items():
        training = [(y, x, len(group)) for lab, group in by_lab.items() if lab != held_out
                    for _, y, x in group]
        target = np.concatenate([y / np.sqrt(count * len(y)) for y, _, count in training])
        for name, result in results.items():
            design = np.vstack([x[name] / np.sqrt(count * len(y)) for y, x, count in training])
            coefficient, _, rank, _ = np.linalg.lstsq(design, target, rcond=None)
            if rank != design.shape[1]:
                raise ValueError(f"Rank-deficient model {name} when holding out lab {held_out}.")
            traces = {}
            for trace_id, y, x in test:
                residual = x[name] @ coefficient - y
                traces[trace_id] = {"n": len(y), "log_rmse": float(np.sqrt(np.mean(residual**2))),
                                    "mean_log_error": float(residual.mean())}
            rmse = float(np.sqrt(np.mean([item["log_rmse"]**2 for item in traces.values()])))
            result["labs"][held_out] = {
                "log_rmse": rmse, "coefficients": coefficient.tolist(), "traces": traces,
            }
    for result in results.values():
        result["log_rmse"] = float(np.sqrt(np.mean([
            lab["log_rmse"]**2 for lab in result["labs"].values()
        ])))
    return results
