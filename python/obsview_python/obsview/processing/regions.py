# processing/region.py
"""Geographic region definitions and masking for ObservationData/BinnedData."""
from dataclasses import dataclass, replace
from typing import Dict, Optional
import numpy as np

from ..loading.observationdata import ObservationData
from .binning import BinnedData
from .filtering import apply_filter


@dataclass(frozen=True)
class Region:
    key: str
    title: str                          # used in plot titles
    lat_min: float = -90.0
    lat_max: float = 90.0
    lon_min: Optional[float] = None     # None => all longitudes
    lon_max: Optional[float] = None     # degrees; may wrap the dateline


# GMAO convention: NH 20N-90N, tropics 20S-20N, SH 90S-20S.
REGIONS: Dict[str, Region] = {
    "global":  Region("global",  "Global"),
    "nh":      Region("nh",      "N. Hemisphere",  20.0,  90.0),
    "tropics": Region("tropics", "Tropics",       -20.0,  20.0),
    "sh":      Region("sh",      "S. Hemisphere", -90.0, -20.0),
    # longitude-bounded examples
    "conus":   Region("conus",   "CONUS",          25.0,  50.0, -125.0, -65.0),
    "pacific": Region("pacific", "Pacific",       -30.0,  60.0,  120.0, -100.0),  # wraps 180
}


def get_region(key: str) -> Region:
    try:
        return REGIONS[key]
    except KeyError:
        raise ValueError(f"Unknown region {key!r}; valid: {sorted(REGIONS)}")


def _wrap_lon(lon: np.ndarray) -> np.ndarray:
    """Normalize longitudes to [-180, 180) so 0..360 and -180..180 inputs agree."""
    return ((np.asarray(lon, dtype=float) + 180.0) % 360.0) - 180.0


def region_mask(data: ObservationData, region: Region) -> np.ndarray:
    """Boolean mask of observations inside the region. Fails loudly if the
    data has no coordinates -- a silent empty mask would give an empty plot."""
    if data.lat is None or data.lon is None:
        raise ValueError(
            "Region selection requires lat/lon on ObservationData; the reader "
            "or aggregator did not populate them."
        )
    lat = np.asarray(data.lat, dtype=float)
    mask = (lat >= region.lat_min) & (lat <= region.lat_max)

    if region.lon_min is not None and region.lon_max is not None:
        lon = _wrap_lon(data.lon)
        lo, hi = _wrap_lon(np.array([region.lon_min, region.lon_max]))
        if lo <= hi:
            mask &= (lon >= lo) & (lon <= hi)
        else:                                   # box crosses the dateline
            mask &= (lon >= lo) | (lon <= hi)
    return mask


def apply_region(binned: BinnedData, region: Region) -> BinnedData:
    """
    Restrict a BinnedData to a region. Both the observation arrays AND
    bin_indices are masked so they stay aligned; a boolean mask preserves
    order, so the bin-sorted contiguity that calculate_stats relies on holds.
    """
    if region.key == "global":
        return binned
    m = region_mask(binned.data, region)
    return replace(
        binned,
        data=apply_filter(binned.data, m),
        bin_indices=binned.bin_indices[m],
    )