"""neighbour_settings.py: what the neighbour check (`neighbour_check.py`) needs to know about a telescope and a light-curve source (P180).

Only that check reads this file; the pipeline does not, and `mission.py` stays small (Rae, 2026-12-23). Two kinds of record:

- ``Mission``: pixel size and how a star's light spreads. True for every light curve from that telescope.
- ``Source``: how one light-curve product was made: its columns, its aperture, where the background was measured.

An entry that is unknown is ``None``. The check then answers "not checked" and says which entry is missing; it never borrows another mission's value.
No contamination distance is stored here: distances are calculated per star (``neighbour_check.could_produce``).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional


@dataclass(frozen=True)
class Mission:
    """name; pixel size (arcsec); light spread: "tess_prf" (the measured TESS models) or the FWHM of a round Gaussian in arcsec; where the numbers come from."""
    name: str
    pixel_arcsec: Optional[float] = None
    light_spread: object = None
    spread_reach_pixels: Optional[float] = None  # light farther out than this from its star is not modelled
    provisional: bool = True
    where_from: str = ""


@dataclass(frozen=True)
class Source:
    """One light-curve product. ``columns``: our name -> column in the file, for time, flux, background, centre_col, centre_row, pointing_col, pointing_row, quality.

    aperture : "mask" (an image of flagged pixels in the file) or None when the pixels used are not given per star.
    aperture_bit, background_bit : the values that mark aperture and background pixels in that image.
    background_in_aperture : True when the background column is the total already subtracted from the aperture's flux, in the same unit.
    faintest_tested : magnitude (the telescope's band) down to which the check may be used; fainter stars read "not checked".
    """
    name: str
    mission: str
    columns: dict = field(default_factory=dict)
    aperture: Optional[str] = None
    aperture_bit: Optional[int] = None
    background_bit: Optional[int] = None
    background_in_aperture: Optional[bool] = None
    faintest_tested: Optional[float] = None
    provisional: bool = True
    where_from: str = ""


MISSIONS = {m.name: m for m in (
    Mission("TESS", 21.0, "tess_prf", 6.0, provisional=False,
            where_from="light spread: SPOC PRF models at MAST, 13 x 13 pixels; pixel size: WCS of the light-curve files (0.0054-0.0058 deg)"),
    # Roman numbers wait for real data. 0.105 arcsec is NASA's simulated FWHM in F146 near the centre of the field. A Gaussian has no wings, and the real wings
    # reach far around bright stars, so nothing that depends on far light may be trusted yet: no reach is given, which keeps the check at "not checked".
    Mission("Roman", 0.11, 0.105, None, provisional=True,
            where_from="NASA WFI technical page v1.4 (March 2026), F146 PSF FWHM; pixel size: STScI Roman documentation, Description of the WFI"),
)}

SOURCES = {s.name: s for s in (
    Source("TESS-SPOC", "TESS",
           dict(time="TIME", flux="SAP_FLUX", background="SAP_BKG", centre_col="MOM_CENTR1", centre_row="MOM_CENTR2", pointing_col="POS_CORR1", pointing_row="POS_CORR2", quality="QUALITY"),
           aperture="mask", aperture_bit=2, background_bit=4, background_in_aperture=True, provisional=False,
           faintest_tested=13.5,  # Rae, 2026-12-23: no right signal flagged above this brightness (0 of 24 weak fast rotators), 2 of 16 below it (P181)
           where_from="TESS Science Data Products Description Document Rev F: light-curve columns and aperture mask flags"),
    # QLP flux and background are divided by a level that the file does not give, and its aperture is a ring around the star (header BESTAP), not a mask
    Source("QLP", "TESS", dict(time="TIME", flux="SAP_FLUX", background="SAP_BKG", centre_col="SAP_X", centre_row="SAP_Y", quality="QUALITY"),
           provisional=True, where_from="QLP data product description (MAST), columns 8-11 and header keywords"),
    Source("Roman", "Roman", provisional=True, where_from="no real light curves yet"),
)}


def missing(source: Source, needs=("flux", "background", "centre_col", "centre_row")) -> list:
    """Names of the entries this check needs and does not have for `source`; empty when it can run."""
    m = MISSIONS.get(source.mission)
    out = [f"column {c}" for c in needs if not source.columns.get(c)]
    out += [f"source setting {k}" for k in ("aperture", "aperture_bit", "background_bit", "background_in_aperture") if getattr(source, k) in (None, False)]
    out += ["mission"] if m is None else [f"mission setting {k}" for k in ("pixel_arcsec", "light_spread", "spread_reach_pixels") if getattr(m, k) is None]
    return out
