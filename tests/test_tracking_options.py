"""Tests for options of the tracking, by comparing runs that should be equal."""

from pathlib import Path

import numpy as np
import xarray as xr
import yaml

from wam2layers.tracking.backtrack import run_experiment

CONFIG_FILE = Path("tests/test_data/config_rhine.yaml")
INPUT_DIR = Path("tests/test_data/verify_output/preprocessed_data")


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


def test_restart(tmp_path):
    """Tracking in two parts should give the same result as tracking in one go.

    Backward tracking starts at the end date, so the second part continues from
    halfway to the start of the day.
    """
    halfway = "2022-08-31T12:00"
    expected = track(tmp_path / "one_go")

    track(tmp_path / "two_parts", tracking_start_date=halfway)
    result = track(tmp_path / "two_parts", tracking_end_date=halfway, restart=True)

    np.testing.assert_allclose(result, expected, rtol=1e-5)
