"""Reusable solvers for linear radioactive decay chains."""

from __future__ import annotations

from typing import Iterable, List, Sequence, Tuple

import numpy as np


def _as_float_list(values: Sequence[float]) -> List[float]:
    return [float(v) for v in values]


def _rhs(y: Sequence[float], lam: Sequence[float]) -> List[float]:
    m = len(lam)
    dy = [0.0] * (m + 1)
    dy[0] = -lam[0] * y[0]
    for i in range(1, m):
        dy[i] = lam[i - 1] * y[i - 1] - lam[i] * y[i]
    dy[m] = lam[m - 1] * y[m - 1]
    return dy


def be_step(y: Sequence[float], h: float, lam: Sequence[float], clip_nonnegative: bool = True) -> List[float]:
    out = [0.0] * len(y)
    out[0] = y[0] / (1.0 + h * lam[0])
    for i in range(1, len(lam)):
        out[i] = (y[i] + h * lam[i - 1] * out[i - 1]) / (1.0 + h * lam[i])
    out[len(lam)] = y[len(lam)] + h * lam[len(lam) - 1] * out[len(lam) - 1]
    if clip_nonnegative:
        out = [max(0.0, v) for v in out]
    return out


def be_simulate(
    checkpoints: Sequence[float],
    lam: Sequence[float],
    y0: Sequence[float],
    h_max: float,
    h_small: float | None = None,
    t_small_end: float | None = None,
    clip_nonnegative: bool = True,
) -> Tuple[List[Tuple[float, List[float]]], int]:
    t = float(checkpoints[0])
    y = _as_float_list(y0)
    out = [(t, y[:])]
    steps = 0

    for target in checkpoints[1:]:
        target = float(target)
        while t < target - 1e-15:
            h_cap = float(h_max)
            if h_small is not None and t_small_end is not None and t < t_small_end:
                h_cap = min(h_cap, float(h_small))
            h = h_cap if (t + h_cap) <= target else (target - t)
            y = be_step(y, h, lam=lam, clip_nonnegative=clip_nonnegative)
            t += h
            steps += 1
        out.append((t, y[:]))

    return out, steps


A1, A2, A3, A4, A5 = 0.25, 0.375, 12.0 / 13.0, 1.0, 0.5
B10 = 0.25
B20, B21 = 3.0 / 32.0, 9.0 / 32.0
B30, B31, B32 = 1932.0 / 2197.0, -7200.0 / 2197.0, 7296.0 / 2197.0
B40, B41, B42, B43 = 439.0 / 216.0, -8.0, 3680.0 / 513.0, -845.0 / 4104.0
B50, B51, B52, B53, B54 = -8.0 / 27.0, 2.0, -3544.0 / 2565.0, 1859.0 / 4104.0, -11.0 / 40.0
CS0, CS2, CS3, CS4 = 25.0 / 216.0, 1408.0 / 2565.0, 2197.0 / 4104.0, -0.2
C0, C2, C3, C4, C5 = 16.0 / 135.0, 6656.0 / 12825.0, 28561.0 / 56430.0, -9.0 / 50.0, 2.0 / 55.0


def _rkf45_step(y: Sequence[float], h: float, lam: Sequence[float]) -> Tuple[List[float], List[float]]:
    k1 = _rhs(y, lam)
    y2 = [y[i] + h * (B10 * k1[i]) for i in range(len(y))]
    k2 = _rhs(y2, lam)

    y3 = [y[i] + h * (B20 * k1[i] + B21 * k2[i]) for i in range(len(y))]
    k3 = _rhs(y3, lam)

    y4 = [y[i] + h * (B30 * k1[i] + B31 * k2[i] + B32 * k3[i]) for i in range(len(y))]
    k4 = _rhs(y4, lam)

    y5 = [y[i] + h * (B40 * k1[i] + B41 * k2[i] + B42 * k3[i] + B43 * k4[i]) for i in range(len(y))]
    k5 = _rhs(y5, lam)

    y6 = [y[i] + h * (B50 * k1[i] + B51 * k2[i] + B52 * k3[i] + B53 * k4[i] + B54 * k5[i]) for i in range(len(y))]
    k6 = _rhs(y6, lam)

    y4th = [y[i] + h * (CS0 * k1[i] + CS2 * k3[i] + CS3 * k4[i] + CS4 * k5[i]) for i in range(len(y))]
    y5th = [y[i] + h * (C0 * k1[i] + C2 * k3[i] + C3 * k4[i] + C4 * k5[i] + C5 * k6[i]) for i in range(len(y))]
    err = [y5th[i] - y4th[i] for i in range(len(y))]
    return y5th, err


def rkf45_simulate(
    checkpoints: Sequence[float],
    lam: Sequence[float],
    y0: Sequence[float],
    rtol: float = 1e-6,
    atol: float | Sequence[float] = 1e-10,
    h0: float | None = None,
    h_min: float = 1e-18,
    h_max: float | None = None,
    clip_nonnegative: bool = True,
) -> Tuple[List[Tuple[float, List[float]]], int]:
    t = float(checkpoints[0])
    y = _as_float_list(y0)
    out = [(t, y[:])]
    accepted = 0

    if isinstance(atol, (list, tuple)):
        atol_v = [float(v) for v in atol]
    else:
        atol_v = [float(atol)] * len(y)

    if len(atol_v) != len(y):
        raise ValueError("atol length must match state dimension")

    h = (1e-3 / max(lam)) if h0 is None else float(h0)

    for target in checkpoints[1:]:
        target = float(target)
        while t < target - 1e-15:
            if t + h > target:
                h = target - t
            if h_max is not None:
                h = min(h, float(h_max))
            h = max(h, h_min)

            y5, err = _rkf45_step(y, h, lam)
            err_norm = 0.0
            for i in range(len(y)):
                sc = atol_v[i] + rtol * max(1.0, abs(y[i]))
                err_norm = max(err_norm, abs(err[i]) / sc)

            if err_norm <= 1.0:
                t += h
                y = [max(0.0, v) for v in y5] if clip_nonnegative else y5
                out.append((t, y[:])) if target - t < 1e-15 else None
                accepted += 1
                factor = 5.0 if err_norm == 0.0 else max(0.2, min(5.0, 0.9 * (err_norm ** -0.2)))
                h *= factor
            else:
                factor = max(0.1, min(0.5, 0.9 * (err_norm ** -0.25)))
                h *= factor
                if h < h_min:
                    raise RuntimeError("RKF45 step size underflow")

        if out[-1][0] < target - 1e-12:
            out.append((t, y[:]))

    return out, accepted


def analytic_chain(times: Iterable[float], lam: Sequence[float], y0: Sequence[float]) -> np.ndarray:
    m = len(lam)
    n = m + 1
    a = np.zeros((n, n), dtype=float)

    a[0, 0] = -lam[0]
    for i in range(1, m):
        a[i, i - 1] = lam[i - 1]
        a[i, i] = -lam[i]
    a[m, m - 1] = lam[m - 1]

    vals, vecs = np.linalg.eig(a)
    vecs_inv = np.linalg.inv(vecs)
    y0v = np.asarray(y0, dtype=float)

    out = []
    for t in times:
        exp_diag = np.exp(vals * float(t))
        y = vecs @ (exp_diag * (vecs_inv @ y0v))
        y = np.real_if_close(y, tol=1000)
        out.append(np.asarray(y, dtype=float))

    return np.vstack(out)


def compute_abs_errors(numeric: Sequence[Sequence[float]], reference: Sequence[Sequence[float]]) -> np.ndarray:
    num = np.asarray(numeric, dtype=float)
    ref = np.asarray(reference, dtype=float)
    if num.shape != ref.shape:
        raise ValueError("numeric and reference shapes must match")
    return np.abs(num - ref)
