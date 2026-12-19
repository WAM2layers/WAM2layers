from types import SimpleNamespace

import numpy as np
import xarray as xr

from wam2layers.tracking.core import stabilize_fluxes


def test_no_wind():
    """Without wind, the fluxes should stay 0, and not become NaN."""
    coords = {"latitude": [50.5, 50.0, 49.5], "longitude": [5.0, 5.5, 6.0]}
    no_wind = xr.DataArray(np.zeros((3, 3)), coords)
    F = xr.Dataset(
        {f: no_wind for f in ["fx_upper", "fy_upper", "fx_lower", "fy_lower"]}
    )
    S = xr.Dataset({"s_upper": no_wind + 10, "s_lower": no_wind + 20})
    progress_tracker = SimpleNamespace(track_stability_correction=lambda *args: None)

    stabilize_fluxes(F, S, progress_tracker, SimpleNamespace(timestep=600), t=None)

    for flux in F.values():
        np.testing.assert_array_equal(flux, 0)
