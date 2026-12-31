import pytest
from unittest.mock import MagicMock, patch
from dataclasses import asdict, fields
import numpy as np
import xarray as xr
import json

from dycove.sim.outputs import OutputManager
from dycove.sim.vegetation_data import VegCohort


@pytest.mark.unit
class TestOutputManager:

    @staticmethod
    def mock_engine(tmp_path, is_parallel=False, rank=0):
        engine = MagicMock()
        engine.veg = MagicMock()
        engine.model_dir = tmp_path
        engine.is_parallel.return_value = is_parallel
        engine.rank = rank
        return engine


    @staticmethod
    def mock_cohort(c_id=0, n_ets=2):
        """ Create full VegCohort object to test output writing """
        return VegCohort(
            name = "test_species",
            cohort_id = c_id,
            n_ets = n_ets,
            cell_idx=np.array([0, 1]),
            fraction=np.array([0.1, 0.2]),
            density = 100.0,
            diameter = 0.01,
            height = 0.5,
            rootlength = 0.3,
            lifestage = 1,
            lifestage_year = 2,
            potential_mort_flood = np.array([0.5, 0.1]),
            potential_mort_desic = np.array([0.5, 0.1]),
            potential_mort_uproot = np.array([0.5, 0.1]),
            potential_mort_burial = np.array([0.5, 0.1]),
            potential_mort_scour = np.array([0.5, 0.1]),
            applied_mort_flood = np.array([0.1, 0.1]),
            applied_mort_desic = np.array([0.1, 0.1]),
            applied_mort_uproot = np.array([0.1, 0.1]),
            applied_mort_burial = np.array([0.1, 0.1]),
            applied_mort_scour = np.array([0.1, 0.1]),
            applied_mort_total = np.array([0.1, 0.1]),
        )


    @staticmethod
    def mock_simstate(eco_year=1, ets=3):
        simstate = MagicMock()
        simstate.eco_year = eco_year
        simstate.ets = ets
        simstate.n_ets = 14
        simstate.veg_interval = 43200
        simstate.ecofac = 10
        return simstate


    @staticmethod
    def mock_empty_cohort():
        """ VegCohort with zero-length arrays, as produced when a rank has no cells """
        c = TestOutputManager.mock_cohort()
        for f in fields(c):
            val = getattr(c, f.name)
            if isinstance(val, np.ndarray):
                setattr(c, f.name, np.array([], dtype=val.dtype))
        return c
    

    def test_cohort_indexing_creates_new_entry(self, tmp_path):
        """ First call for a year/ets combo creates nested dict and list """
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine)

        om.cohort_indexing(fname_base="cohort0_001", year=1, ets=3)

        assert om.cohort_index == {"1": {"3": ["cohort0_001"]}}


    def test_cohort_indexing_appends_to_existing_entry(self, tmp_path):
        """ Second cohort at same year/ets appends to existing list """
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine)

        om.cohort_indexing(fname_base="cohort0_001", year=1, ets=3)
        om.cohort_indexing(fname_base="cohort1_001", year=1, ets=3)

        assert om.cohort_index["1"]["3"] == ["cohort0_001", "cohort1_001"]


    def test_empty_cohort_not_saved_but_indexed(self, tmp_path):
        """ Empty cohorts must still be indexed so there are no gaps in the index """
        engine = self.mock_engine(tmp_path)
        c = self.mock_empty_cohort()
        engine.veg.cohorts = [c]
        om = OutputManager(engine)
        om.save_netcdf = MagicMock()

        om.save_vegetation_step(self.mock_simstate(ets=3))

        om.save_netcdf.assert_not_called()
        assert om.cohort_index["1"]["3"] == ["cohort0_0002"]


    def test_save_vegetation_step_passes_args_to_save_netcdf(self, tmp_path):
        """ save_vegetation_step passes eco_year, ets, cohort_id to save_netcdf """
        engine = self.mock_engine(tmp_path)
        engine.veg.cohorts = [self.mock_cohort(c_id=0, n_ets=0)]
        om = OutputManager(engine)
        om.save_netcdf = MagicMock()

        simstate = self.mock_simstate(eco_year=2, ets=5)
        om.save_vegetation_step(simstate)

        call_kwargs = om.save_netcdf.call_args.kwargs
        assert call_kwargs["eco_year"] == 2
        assert call_kwargs["ets"] == 5
        assert call_kwargs["cohort_id"] == 0
        assert "saved_attrs" not in call_kwargs


    def test_saved_attrs_replace_generated_attrs(self, tmp_path):
        """ On the merge path, saved_attrs are written as-is """
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine)
        data = {"height": 0.5, "fraction": np.array([0.1, 0.2])}
        saved = {"eco_year": 2, "ets": 3, "cohort": 0, "n_cells": 10}

        om.save_netcdf(tmp_path, "merged", data, saved_attrs=saved)

        with xr.open_dataset(tmp_path / "merged.nc", engine="scipy") as ds:
            assert dict(ds.attrs) == saved


    def test_save_eco_sim_metadata_file_created(self, tmp_path):
        """ Simulation metadata file is created in the correct location. """
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine)
        simstate = self.mock_simstate()

        om.save_eco_sim_metadata(simstate)

        assert (om.veg_dir / OutputManager.METADATA_FNAME).exists()


    def test_save_eco_sim_metadata_keys(self, tmp_path):
        """Simulation metadata file contains the expected keys and values."""
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine)
        simstate = self.mock_simstate()

        om.save_eco_sim_metadata(simstate)

        with open(om.veg_dir / OutputManager.METADATA_FNAME) as f:
            result = json.load(f)

        assert result["n_ets"] == simstate.n_ets
        assert result["veg_interval"] == simstate.veg_interval
        assert result["ecofac"] == simstate.ecofac
        assert result["save_frequency"] == om.save_freq
        assert result["save_mortality"] == om.save_mort


    def test_save_cohort_index_file_created(self, tmp_path):
        """Cohort index file is created in the correct location."""
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine)
        om.cohort_index = {"1": {"2": ["cohort0_000"]}}

        om.save_cohort_index()

        assert (om.veg_dir / OutputManager.COHORT_INDEX_FNAME).exists()


    def test_save_cohort_index_keys_are_strings(self, tmp_path):
        """Cohort index keys are converted to strings for JSON serialisation."""
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine)
        om.cohort_index = {"1": {"2": ["cohort0_000"]}, "2": {"3": ["cohort0_001"]}}

        om.save_cohort_index()

        with open(om.veg_dir / OutputManager.COHORT_INDEX_FNAME) as f:
            result = json.load(f)

        assert all(isinstance(k, str) for k in result.keys())
        assert "1" in result
        assert "2" in result


    def test_save_netcdf_excludes_mort_when_save_mort_false(self, tmp_path):
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine, save_mort=False)
        data = {"height": 0.5, "mort_frac": np.array([0.1, 0.2])}

        om.save_netcdf(tmp_path, "test_file", data, eco_year=1, ets=1, cohort_id=0)

        ds = xr.open_dataset(tmp_path / "test_file.nc", engine="scipy")
        assert "mort_frac" not in ds.data_vars
        assert "height" in ds.attrs
        ds.close()


    def test_save_vegetation_step_skips_save_when_not_save_freq(self, tmp_path):
        """ When vts % save_freq != 0, save_netcdf is not called """
        engine = self.mock_engine(tmp_path)
        engine.veg.cohorts = [self.mock_cohort()]
        om = OutputManager(engine, save_freq=2)
        om.save_netcdf = MagicMock()

        om.save_vegetation_step(self.mock_simstate(ets=1))  # 1 % 2 != 0

        om.save_netcdf.assert_not_called()


    def test_save_vegetation_step_saves_when_save_freq(self, tmp_path):
        """ When vts % save_freq == 0, save_netcdf is called once per cohort """
        engine = self.mock_engine(tmp_path)
        engine.veg.cohorts = [self.mock_cohort(), self.mock_cohort()]
        om = OutputManager(engine, save_freq=2)
        om.save_netcdf = MagicMock()

        om.save_vegetation_step(self.mock_simstate(ets=2))  # 2 % 2 == 0

        assert om.save_netcdf.call_count == 2


    def test_save_vegetation_step_uses_parallel_filename(self, tmp_path):
        """ In parallel mode, filenames must include processor rank """
        engine = self.mock_engine(tmp_path, is_parallel=True, rank=2)
        engine.veg.cohorts = [self.mock_cohort()]
        om = OutputManager(engine)
        om.save_netcdf = MagicMock()

        om.save_vegetation_step(self.mock_simstate())

        saved_filename = om.save_netcdf.call_args[0][1]  # second positional arg
        assert "proc2" in saved_filename


    def test_parallel_writes_to_proc_dir(self, tmp_path):
        """ In parallel, cohort files go to the per-rank subdirectory, not veg_dir """
        engine = self.mock_engine(tmp_path, is_parallel=True, rank=2)
        engine.veg.cohorts = [self.mock_cohort()]
        om = OutputManager(engine)
        om.save_netcdf = MagicMock()

        om.save_vegetation_step(self.mock_simstate(ets=3))

        sub_dir = om.save_netcdf.call_args[0][0]
        assert sub_dir == om.veg_proc_dir


    def test_serial_writes_to_serial_veg_dir(self, tmp_path):
        """ In serial, cohort files go to veg_dir and have no 'proc' suffix """
        engine = self.mock_engine(tmp_path, is_parallel=False, rank=0)
        engine.veg.cohorts = [self.mock_cohort()]
        om = OutputManager(engine)
        om.save_netcdf = MagicMock()

        om.save_vegetation_step(self.mock_simstate(ets=3))

        directory, filename = om.save_netcdf.call_args[0][:2]
        assert directory == om.veg_dir
        assert "proc" not in filename


    def test_nonzero_rank_does_not_index_or_write_index(self, tmp_path):
        """ Only rank 0 keeps the cohort index and writes the index file """
        engine = self.mock_engine(tmp_path, is_parallel=True, rank=1)
        engine.veg.cohorts = [self.mock_cohort()]
        om = OutputManager(engine)
        om.save_netcdf = MagicMock()

        om.save_vegetation_step(self.mock_simstate(ets=3))

        assert om.cohort_index == {}
        assert not (om.veg_dir / OutputManager.COHORT_INDEX_FNAME).exists()


    def test_reconcile_calls_merge_when_parallel_and_veg_active(self, tmp_path):
        engine = self.mock_engine(tmp_path, is_parallel=True)
        om = OutputManager(engine)

        with patch.object(om, "load_cohort_file_index"):
            om.reconcile_vegetation_output()

        engine.merge_parallel_veg.assert_called_once()


    def test_reconcile_does_not_merge_when_not_parallel(self, tmp_path):
        engine = self.mock_engine(tmp_path, is_parallel=False)
        om = OutputManager(engine)

        om.reconcile_vegetation_output()

        engine.merge_parallel_veg.assert_not_called()


    def test_reconcile_does_not_merge_when_not_veg_active(self, tmp_path):
        """ Non-vegetation simulation should not trigger anything (b/c no files) """
        engine = self.mock_engine(tmp_path, is_parallel=True)
        om = OutputManager(engine)

        om.veg = None
        om.reconcile_vegetation_output()

        engine.merge_parallel_veg.assert_not_called()


    def test_save_netcdf_field_names_match_vegcohort(self, tmp_path):
        """ Field names in saved NetCDF match VegCohort, catching any renames that break post-processing """
        engine = self.mock_engine(tmp_path)
        om = OutputManager(engine)

        cohort = self.mock_cohort()
        om.save_netcdf(tmp_path, "test_cohort", asdict(cohort), eco_year=1, ets=1, cohort_id=0)

        ds = xr.open_dataset(tmp_path / "test_cohort.nc", engine="scipy")

        # Arrays should be data variables
        expected_data_vars = {"cell_idx",
                              "fraction", 
                              "potential_mort_flood", 
                              "potential_mort_desic",
                              "potential_mort_uproot",
                              "potential_mort_burial",
                              "potential_mort_scour",
                              "applied_mort_flood",
                              "applied_mort_desic",
                              "applied_mort_uproot",
                              "applied_mort_scour",
                              "applied_mort_total"}
        assert expected_data_vars.issubset(set(ds.data_vars))

        # Scalars should be attributes
        expected_attrs = {"name", "density", "diameter", "height", "rootlength", "lifestage", "lifestage_year"}
        assert expected_attrs.issubset(set(ds.attrs))

        ds.close()


    def test_no_directories_created_without_veg(self, tmp_path):
        engine = self.mock_engine(tmp_path, is_parallel=False)
        engine.veg = None

        om = OutputManager(engine)

        assert not (tmp_path / "veg_output").exists()
        assert not (tmp_path / "veg_output" / f"proc{engine.rank}").exists()
        