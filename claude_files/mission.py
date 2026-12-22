"""mission.py: the little that the pipeline needs to know about the telescope a light curve came from (P92).

Deliberately small (Rae, 2026-12-15 and 2026-12-21: try the small version, don't over-commit). A record holds only the mission
name, its known systematic periods and its sector length. Cadence is measured from each light curve, because it varies within
a mission; noise, populations and flux columns are left out on purpose.

Each loader puts its record on the light curve it returns (``PreprocessedLightCurve.mission``). Plain arrays have none, so
they get ``NO_MISSION``: no known systematic periods. To replace this design, change this file and the ``mission``
arguments in ``ml_features.py`` and ``benchmarks/scorecard.py``; nothing else reads it.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class MissionConfig:
    """What is known about a mission.

    name : short label, a key of MISSIONS.
    systematic_periods : periods (days) the instrument or orbit is known to imprint. Fundamental periods only: a consumer that
        also cares about fractions and multiples applies its own factors (ml_features.SYSTEMATIC_PERIOD_FACTORS).
    sector_days : length of one observing stretch (days), the unit of the ``n_sectors_observed`` feature.
    """
    name: str
    systematic_periods: tuple = ()
    sector_days: float = 27.4


# TESS: 13.7 d is the spacecraft orbit (data downlink gaps and scattered-light ramps repeat on it); a sector is two orbits.
TESS = MissionConfig("TESS", systematic_periods=(13.7,), sector_days=27.4)
# Roman Galactic Bulge survey: one season of the WG6 grid is 71 d (docs/WG6_REFERENCE.md). No systematic period is known yet.
ROMAN = MissionConfig("Roman", systematic_periods=(), sector_days=71.0)
# Plain arrays. sector_days only sets the unit of n_sectors_observed; it stays 27.4 so that values match older tables.
NO_MISSION = MissionConfig("none")

MISSIONS = {m.name: m for m in (TESS, ROMAN, NO_MISSION)}


def get_mission(name) -> MissionConfig:
    """The record for a mission name; NO_MISSION for None, NaN or an empty name. Unknown names raise KeyError."""
    if name is None or name != name or name == "":
        return NO_MISSION
    return MISSIONS[name]
