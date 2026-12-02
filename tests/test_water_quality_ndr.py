import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]
MODULE_SPEC = importlib.util.spec_from_file_location(
    "execute_invest_ndr", ROOT / "scripts" / "execute_invest_ndr.py"
)
ndr_runner = importlib.util.module_from_spec(MODULE_SPEC)
MODULE_SPEC.loader.exec_module(ndr_runner)


class NdrConfigTests(unittest.TestCase):
    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary_directory.name)
        input_directory = self.root / "inputs"
        input_directory.mkdir()
        for name in ("biophysical.csv", "dem.tif", "runoff.tif", "watersheds.gpkg",
                     "current.tif", "counterfactual.tif"):
            (input_directory / name).touch()
        self.config = {
            "target_year": 2024,
            "watershed_id_field": "ws_id",
            "common": {
                "biophysical_table_path": "inputs/biophysical.csv",
                "calc_n": True,
                "calc_p": True,
                "dem_path": "inputs/dem.tif",
                "k_param": "2",
                "n_workers": "-1",
                "runoff_proxy_path": "inputs/runoff.tif",
                "subsurface_critical_length_n": "150",
                "subsurface_eff_n": "0.5",
                "threshold_flow_accumulation": "1000",
                "watersheds_path": "inputs/watersheds.gpkg",
            },
            "scenarios": {
                "with_family_forest_buffers": {
                    "lulc_path": "inputs/current.tif",
                    "workspace_dir": "results/current",
                },
                "without_family_forest_buffers": {
                    "lulc_path": "inputs/counterfactual.tif",
                    "workspace_dir": "results/counterfactual",
                },
            },
        }
        self.config_path = self.root / "ndr-config.json"
        self.write_config()

    def tearDown(self):
        self.temporary_directory.cleanup()

    def write_config(self):
        import json

        self.config_path.write_text(json.dumps(self.config), encoding="utf-8")

    def test_loads_matched_scenarios_with_distinct_workspaces(self):
        _, scenarios = ndr_runner.load_config(self.config_path, self.root)
        current = scenarios["with_family_forest_buffers"]
        counterfactual = scenarios["without_family_forest_buffers"]
        self.assertEqual(current["dem_path"], counterfactual["dem_path"])
        self.assertNotEqual(current["lulc_path"], counterfactual["lulc_path"])
        self.assertNotEqual(current["workspace_dir"], counterfactual["workspace_dir"])

    def test_rejects_missing_model_inputs(self):
        (self.root / "inputs" / "runoff.tif").unlink()
        with self.assertRaises(FileNotFoundError):
            ndr_runner.load_config(self.config_path, self.root)

    def test_refuses_to_reuse_nonempty_workspace(self):
        workspace = self.root / "results" / "current"
        workspace.mkdir(parents=True)
        (workspace / "existing-output.txt").touch()
        with self.assertRaises(FileExistsError):
            ndr_runner.load_config(self.config_path, self.root)

    def test_rejects_missing_nutrient_calculation(self):
        self.config["common"]["calc_n"] = False
        self.config["common"]["calc_p"] = False
        self.write_config()
        with self.assertRaises(ValueError):
            ndr_runner.load_config(self.config_path, self.root)

    def test_rejects_uncalibrated_model_parameters(self):
        self.config["common"]["k_param"] = "REPLACE_WITH_CALIBRATED_K"
        self.write_config()
        with self.assertRaisesRegex(ValueError, "k_param"):
            ndr_runner.load_config(self.config_path, self.root)

    def test_runs_workbench_with_separate_parameter_sets(self):
        import json

        executable = self.root / "invest.exe"
        executable.touch()
        self.config["invest_executable"] = str(executable)
        self.write_config()
        calls = []

        def run_model(command, check):
            self.assertTrue(check)
            self.assertEqual(command[:3], [str(executable), "run", "ndr"])
            parameters = json.loads(Path(command[4]).read_text(encoding="utf-8"))
            self.assertEqual(parameters["model_name"], "natcap.invest.ndr.ndr")
            args = parameters["args"]
            calls.append(args)
            workspace = Path(args["workspace_dir"])
            workspace.mkdir(parents=True)
            (workspace / "watershed_results_ndr.gpkg").touch()

        with mock.patch.object(ndr_runner.subprocess, "run", side_effect=run_model):
            ndr_runner.run(self.config_path, self.root)
        self.assertEqual(len(calls), 2)
        self.assertNotEqual(calls[0]["lulc_path"], calls[1]["lulc_path"])
        self.assertEqual(calls[0]["dem_path"], calls[1]["dem_path"])

    def test_rejects_missing_workbench_executable(self):
        self.config["invest_executable"] = "missing-invest.exe"
        self.write_config()
        with self.assertRaisesRegex(FileNotFoundError, "InVEST executable"):
            ndr_runner.run(self.config_path, self.root)


if __name__ == "__main__":
    unittest.main()
