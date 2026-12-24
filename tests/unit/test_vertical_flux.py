import numpy as np
import pytest
import xarray as xr

from wam2layers.tracking.core import calculate_fz

TIMESTEP = 600  # s


def uniform_field(value):
    coords = {"latitude": [50.5, 50.0, 49.5], "longitude": [5.0, 5.5, 6.0]}
    return xr.DataArray(np.full((3, 3), value), coords)


@pytest.mark.parametrize("precip, evap", [(0, 1e-4), (1e-4, 0), (1e-4, 1e-4)])
def test_no_vertical_flux_if_column_is_in_balance(precip, evap):
    """If precipitation and evaporation explain all changes, fz should be 0."""
    fluxes = ["fx_upper", "fy_upper", "fx_lower", "fy_lower"]
    F = xr.Dataset({name: uniform_field(0.0) for name in fluxes})
    F["precip"] = uniform_field(precip)
    F["evap"] = uniform_field(evap)

    # Both layers contain 10 kg m-2 on average, so they produce equal precipitation
    change_upper = -precip / 2 * TIMESTEP
    change_lower = (evap - precip / 2) * TIMESTEP
    S0 = xr.Dataset(
        {
            "s_upper": uniform_field(10 - change_upper / 2),
            "s_lower": uniform_field(10 - change_lower / 2),
        }
    )
    S1 = xr.Dataset(
        {
            "s_upper": uniform_field(10 + change_upper / 2),
            "s_lower": uniform_field(10 + change_lower / 2),
        }
    )

    fz = calculate_fz(F, S0, S1, TIMESTEP, kvf=3)

    np.testing.assert_allclose(fz, 0, atol=1e-12)
