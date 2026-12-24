"""Tests for options of the tracking, by comparing runs that should be equal."""

from pathlib import Path

import numpy as np
import xarray as xr
import yaml

from wam2layers.tracking.backtrack import run_experiment

CONFIG_FILE = Path("tests/test_data/config_rhine.yaml")
INPUT_DIR = Path("tests/test_data/verify_output/preprocessed_data")
INPUT_FILE = "2022-08-31_fluxes_storages.nc"
REGION_FILE = Path("tests/test_data/region_rhine.nc")


def track(output_folder: Path, **options) -> xr.DataArray:
    """Run the Rhine case with other options and return e_track at all output times."""
    config = yaml.safe_load(CONFIG_FILE.read_text())
    config["preprocessed_data_folder"] = str(INPUT_DIR)
    config["output_folder"] = str(output_folder)
    config.update(options)

    config_file = output_folder.with_suffix(".yaml")
    config_file.write_text(yaml.safe_dump(config))
    run_experiment(str(config_file))
    return xr.open_mfdataset(str(output_folder / "backtrack_*.nc")).e_track.load()


def test_periodic_boundary(tmp_path):
    """On a periodic grid, it should not matter at which longitude the data starts."""
    shift = {"longitude": 15}
    (tmp_path / "input").mkdir()
    for source, target in [
        (INPUT_DIR / INPUT_FILE, tmp_path / "input" / INPUT_FILE),
        (REGION_FILE, tmp_path / "region.nc"),
    ]:
        xr.open_dataset(source).roll(shift).to_netcdf(target)

    expected = track(tmp_path / "original", periodic_boundary=True)
    result = track(
        tmp_path / "shifted",
        periodic_boundary=True,
        preprocessed_data_folder=str(tmp_path / "input"),
        tagging_region=str(tmp_path / "region.nc"),
    )

    np.testing.assert_allclose(result, expected.roll(shift), rtol=1e-5, atol=1e-7)
