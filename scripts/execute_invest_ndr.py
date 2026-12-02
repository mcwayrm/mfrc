#!/usr/bin/env python
"""Run matched InVEST NDR scenarios from a repository-relative JSON config."""

import argparse
import json
import logging
import math
import subprocess
import tempfile
from pathlib import Path


LOGGER = logging.getLogger(__name__)
SCENARIOS = ("with_family_forest_buffers", "without_family_forest_buffers")
COMMON_PATHS = (
    "biophysical_table_path",
    "dem_path",
    "runoff_proxy_path",
    "watersheds_path",
)
REQUIRED_COMMON_ARGS = (
    "biophysical_table_path",
    "calc_n",
    "calc_p",
    "dem_path",
    "k_param",
    "n_workers",
    "runoff_proxy_path",
    "subsurface_critical_length_n",
    "subsurface_eff_n",
    "threshold_flow_accumulation",
    "watersheds_path",
)


def _resolve_path(root_dir, value, label):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{label} must be a non-empty path.")
    path = Path(value)
    if not path.is_absolute():
        path = root_dir / path
    return path.resolve()


def load_config(config_path, root_dir):
    """Load and validate matched NDR scenario arguments."""
    config_path = Path(config_path)
    if not config_path.is_absolute():
        config_path = root_dir / config_path
    with config_path.open(encoding="utf-8") as config_file:
        config = json.load(config_file)

    if not isinstance(config, dict):
        raise ValueError("NDR configuration must be a JSON object.")
    common = config.get("common")
    scenarios = config.get("scenarios")
    if not isinstance(common, dict) or not isinstance(scenarios, dict):
        raise ValueError("NDR configuration requires common and scenarios objects.")
    missing = sorted(set(REQUIRED_COMMON_ARGS) - set(common))
    if missing:
        raise ValueError("NDR common arguments are missing: " + ", ".join(missing))
    if not isinstance(common["calc_n"], bool) or not isinstance(common["calc_p"], bool):
        raise ValueError("calc_n and calc_p must be JSON booleans.")
    if not common["calc_n"] and not common["calc_p"]:
        raise ValueError("At least one of calc_n or calc_p must be true.")
    parameter_ranges = {
        "k_param": (0, math.inf, False),
        "threshold_flow_accumulation": (0, math.inf, False),
    }
    if common["calc_n"]:
        parameter_ranges.update(
            {
                "subsurface_critical_length_n": (0, math.inf, False),
                "subsurface_eff_n": (0, 1, True),
            }
        )
    for key, (minimum, maximum, inclusive_minimum) in parameter_ranges.items():
        try:
            value = float(common[key])
        except (TypeError, ValueError):
            raise ValueError(f"{key} must be a locally selected numeric value.") from None
        if not math.isfinite(value) or (
            value < minimum if inclusive_minimum else value <= minimum
        ) or value > maximum:
            raise ValueError(f"{key} is outside its valid numeric range.")

    common_args = dict(common)
    for key in COMMON_PATHS:
        common_args[key] = str(_resolve_path(root_dir, common_args[key], key))

    missing_inputs = [
        path for path in (Path(common_args[key]) for key in COMMON_PATHS)
        if not path.is_file()
    ]
    if missing_inputs:
        raise FileNotFoundError(
            "Missing shared NDR input files: "
            + ", ".join(str(path) for path in missing_inputs)
        )

    if set(scenarios) != set(SCENARIOS):
        raise ValueError(
            "scenarios must contain exactly: " + ", ".join(SCENARIOS)
        )

    model_args = {}
    workspaces = set()
    for name in SCENARIOS:
        scenario = scenarios[name]
        if not isinstance(scenario, dict):
            raise ValueError(f"Scenario {name} must be a JSON object.")
        if not {"lulc_path", "workspace_dir"} <= set(scenario):
            raise ValueError(f"Scenario {name} requires lulc_path and workspace_dir.")
        args = dict(common_args)
        args["lulc_path"] = str(
            _resolve_path(root_dir, scenario["lulc_path"], f"{name}.lulc_path")
        )
        args["workspace_dir"] = str(
            _resolve_path(root_dir, scenario["workspace_dir"], f"{name}.workspace_dir")
        )
        args["results_suffix"] = scenario.get("results_suffix", "")
        if not isinstance(args["results_suffix"], str):
            raise ValueError(f"{name}.results_suffix must be a string.")

        lulc_path = Path(args["lulc_path"])
        if not lulc_path.is_file():
            raise FileNotFoundError(f"Missing {name} LULC raster: {lulc_path}")
        workspace = Path(args["workspace_dir"])
        if workspace in workspaces:
            raise ValueError("Each NDR scenario must use a distinct workspace.")
        workspaces.add(workspace)
        if workspace.exists() and (not workspace.is_dir() or any(workspace.iterdir())):
            raise FileExistsError(
                f"Refusing to overwrite a non-empty NDR workspace: {workspace}"
            )
        model_args[name] = args

    if not isinstance(config.get("watershed_id_field"), str) or not config[
        "watershed_id_field"
    ].strip():
        raise ValueError("watershed_id_field must name the shared watershed ID column.")
    if type(config.get("target_year")) is not int:
        raise ValueError("target_year must be an integer.")
    if not 1900 <= config["target_year"] <= 2200:
        raise ValueError("target_year must be between 1900 and 2200.")
    if model_args[SCENARIOS[0]]["lulc_path"] == model_args[SCENARIOS[1]]["lulc_path"]:
        raise ValueError("The with-buffer and counterfactual LULC rasters must differ.")
    return config, model_args


def run(config_path, root_dir):
    config, model_args = load_config(config_path, root_dir)
    executable = config.get("invest_executable")
    if executable is not None:
        executable = _resolve_path(root_dir, executable, "invest_executable")
        if not executable.is_file():
            raise FileNotFoundError(f"Missing InVEST executable: {executable}")
    else:
        try:
            import natcap.invest.ndr.ndr
        except ModuleNotFoundError as error:
            if error.name == "natcap":
                raise RuntimeError(
                    "InVEST is not installed in this Python environment. "
                    "Install natcap.invest or configure invest_executable."
                ) from error
            raise

    for name in SCENARIOS:
        LOGGER.info("Running InVEST NDR scenario: %s", name)
        if executable is not None:
            with tempfile.TemporaryDirectory(prefix="invest-ndr-") as temp_dir:
                parameter_path = Path(temp_dir) / "parameters.invest.json"
                parameter_path.write_text(
                    json.dumps({
                        "args": model_args[name],
                        "model_name": "natcap.invest.ndr.ndr",
                        "invest_version": "UNKNOWN",
                    }),
                    encoding="utf-8",
                )
                subprocess.run(
                    [str(executable), "run", "ndr", "-d", str(parameter_path)],
                    check=True,
                )
        else:
            natcap.invest.ndr.ndr.execute(model_args[name])
        workspace = Path(model_args[name]["workspace_dir"])
        suffix = model_args[name]["results_suffix"]
        suffix = f"_{suffix}" if suffix else ""
        outputs = (
            workspace / f"watershed_results_ndr{suffix}.gpkg",
            workspace / f"watershed_results_ndr{suffix}.shp",
        )
        if not any(path.is_file() for path in outputs):
            raise RuntimeError(
                f"NDR completed without a watershed results vector in {workspace}."
            )
    LOGGER.info("Both matched InVEST NDR scenarios completed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        default="data/water-quality/ndr-config.json",
        help="JSON configuration path, relative to the repository root by default.",
    )
    arguments = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    root_dir = Path(__file__).resolve().parent.parent
    run(arguments.config, root_dir)


if __name__ == "__main__":
    main()
