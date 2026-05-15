"""Predefined chain configurations used by the final notebooks."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence, Tuple


@dataclass(frozen=True)
class ChainCase:
    name: str
    title: str
    lam: Tuple[float, ...]
    y0: Tuple[float, ...]
    checkpoints: Tuple[float, ...]
    time_unit: float
    time_unit_name: str
    be_h_max: float
    be_h_small: Optional[float]
    be_t_small_end: Optional[float]
    rtol: float
    atol: float


MINUTE = 60.0
HOUR = 3600.0
DAY = 86400.0
YEAR = 365.25 * DAY


FINAL_CASES = {
    "cs137_chain": ChainCase(
        name="cs137_chain",
        title="Cs-137 -> Ba-137m -> Ba-137 (stable)",
        lam=(7.280248168919498e-10, 0.004526823279518974),
        y0=(10000.0, 0.0, 0.0),
        checkpoints=(
            0.0,
            60.0,
            153.12,
            600.0,
            3600.0,
            86400.0,
            2592000.0,
            31557600.0,
            788940000.0,
            1577880000.0,
            2366820000.0,
            3155760000.0,
        ),
        time_unit=YEAR,
        time_unit_name="yr",
        be_h_max=DAY,
        be_h_small=10.0,
        be_t_small_end=3.0 * HOUR,
        rtol=1e-5,
        atol=1e-10,
    ),
    "po218_chain": ChainCase(
        name="po218_chain",
        title="Po-218 -> Pb-214 -> Bi-214 -> Po-214 (stable)",
        lam=(0.003787689511256532, 0.00043106167945270227, 0.0005864189344838793),
        y0=(10000.0, 0.0, 0.0, 0.0),
        checkpoints=(0.0, 60.0, 120.0, 300.0, 600.0, 1800.0, 3600.0, 7200.0, 14400.0),
        time_unit=MINUTE,
        time_unit_name="min",
        be_h_max=1.0,
        be_h_small=None,
        be_t_small_end=None,
        rtol=1e-8,
        atol=1e-10,
    ),
    "th230_chain": ChainCase(
        name="th230_chain",
        title="Th-230 -> Ra-226 -> Rn-222 -> Po-218 -> Pb-214 (stable)",
        lam=(2.9138377189745456e-13, 1.3727817953518829e-11, 2.0982180755947176e-06),
        y0=(10000.0, 0.0, 0.0, 0.0),
        checkpoints=(
            0.0,
            60.0,
            156.0,
            600.0,
            3600.0,
            86400.0,
            2592000.0,
            31557600.0,
            788940000.0,
            1577880000.0,
            2366820000.0,
            3155760000.0,
            31556952000.0,
        ),
        time_unit=YEAR,
        time_unit_name="yr",
        be_h_max=DAY,
        be_h_small=30.0,
        be_t_small_end=3.0 * HOUR,
        rtol=1e-6,
        atol=1e-10,
    ),
}
