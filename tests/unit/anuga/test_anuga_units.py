import pytest
from unittest.mock import MagicMock, patch
import numpy as np
import xarray as xr
import sys, os

sys.path.append(os.path.realpath(os.path.dirname(__file__)+"/../.."))

from dycove.sim.engines.ANUGA_hydro import ANUGA, AnugaEngine


@pytest.mark.anuga
@pytest.mark.unit
def test_anuga_hydro_components():
    assert callable(ANUGA)
    assert callable(AnugaEngine)


@pytest.mark.anuga
@pytest.mark.unit
class TestAnugaEngine:

    @staticmethod
    def mock_domain():
        domain = MagicMock()
        domain.get_datadir.return_value = "/tmp/test_model"
        domain.evolve.return_value = iter([0])  # simulate one yieldstep
        return domain
    

    @staticmethod
    def mock_veg():
        veg = MagicMock()
        veg.get_drag.return_value = 1.0
        return veg


    @staticmethod
    def make_engine(domain, vegetation=None, save_interval=3600, 
                    elevation=np.array([0.0, 0.0]),
                    ):
        engine = AnugaEngine(domain, vegetation=vegetation)
        engine.save_interval = save_interval
        engine.get_elevation = MagicMock(return_value=elevation)
        # Use as default to avoid r.report call under step()
        engine.rank, engine.numprocs, engine.barrier = 0, 2, MagicMock()
        return engine


    def test_anuga_obj_has_anuga_engine_attrs_after_init(self):
        domain = self.mock_domain()

        model = ANUGA(domain)

        assert isinstance(model.engine, AnugaEngine)
        assert model.engine.domain is domain


    def test_initialize_sets_morphology_false(self):
        """ morphology is always set to False regardless of vegetation """
        domain = self.mock_domain()
        engine = self.make_engine(domain)
        engine.initialize()
        assert engine.morphology == False


    def test_initialize_creates_baptist_operator_when_veg_present(self):
        """ Baptist_operator is constructed with drag from veg.get_drag() when veg is set """
        domain = self.mock_domain()
        veg = self.mock_veg()
        engine = self.make_engine(domain, vegetation=veg)

        with patch("dycove.sim.engines.ANUGA_hydro.Baptist_operator") as mock_baptist:
            engine.initialize()

        mock_baptist.assert_called_once_with(domain, 
                                             veg_diameter=0, veg_density=0, veg_height=0, 
                                             drag=1.0)


    def test_initialize_skips_baptist_operator_when_no_veg(self):
        """ Baptist_operator is not created when vegetation is None """
        domain = self.mock_domain()
        engine = self.make_engine(domain)

        with patch("dycove.sim.engines.ANUGA_hydro.Baptist_operator") as mock_baptist:
            engine.initialize()

        mock_baptist.assert_not_called()


    def test_step_yieldstep_is_min_of_seconds_and_save_interval(self):
        """ yieldstep passed to domain.evolve is capped at save_interval """
        domain = self.mock_domain()
        engine = self.make_engine(domain)

        engine.step(seconds=43200)

        call_kwargs = domain.evolve.call_args[1]
        assert call_kwargs["yieldstep"] == 3600  # capped at save_interval, not 43200


    def test_step_yieldstep_smaller_than_save_interval(self):
        """ yieldstep equals `seconds` when seconds < save_interval """
        domain = self.mock_domain()
        engine = self.make_engine(domain)

        engine.step(seconds=900)

        call_kwargs = domain.evolve.call_args[1]
        assert call_kwargs["yieldstep"] == 900


    def test_step_skip_step_is_true_after_first_call(self):
        """ skip_step is False on first call but True after, preventing duplicate yieldsteps """
        domain = self.mock_domain()
        engine = self.make_engine(domain)

        assert engine.skip_step == False
        engine.step(seconds=3600)
        assert engine.skip_step == True


    def test_step_passes_skip_step_to_evolve(self):
        """ domain.evolve receives the current value of skip_step """
        domain = self.mock_domain()
        engine = self.make_engine(domain)

        engine.step(seconds=3600)

        call_kwargs = domain.evolve.call_args[1]
        assert call_kwargs["skip_initial_step"] == False


    def test_step_calls_barrier_twice(self):
        """ barrier() is called at start and end to synchronize parallel processes """
        domain = self.mock_domain()

        domain.evolve.side_effect = lambda **kwargs: call_order.append("evolve") or iter([0])
                
        engine = self.make_engine(domain)

        engine.barrier = MagicMock(side_effect=lambda: call_order.append("barrier"))

        call_order = []
        engine.step(seconds=3600)

        assert call_order == ["barrier", "evolve", "barrier"]


    def test_cleanup_does_parallel_ops_when_parallel_and_rank0(self):
        """ cleanup() calls finalization methods when parallel """
        domain = self.mock_domain()
        engine = self.make_engine(domain)  # parallel arguments by default
        engine.remove_parallel_files = MagicMock()

        engine.cleanup()
        
        engine.remove_parallel_files.assert_called_once()


    def test_get_cell_count_equals_len_elevation_array(self):
        """ get_cell_count should call get_elevation corrcetly """
        domain = self.mock_domain()
        engine = self.make_engine(domain)  # parallel arguments by default

        n_cells = engine.get_cell_count()

        assert n_cells == 2  # based on length of MagicMock array in make_engine


    def test_get_velocity_and_depth_computes_depth_correctly(self):
        """ depth = stage - elevation """
        domain = self.mock_domain()
        engine = self.make_engine(domain, elevation=np.array([1.0, 2.0]))
        domain.quantities = {
            "stage"     : MagicMock(centroid_values=np.array([3.0, 4.0])),
            "xmomentum" : MagicMock(centroid_values=np.array([0.0, 0.0])),
            "ymomentum" : MagicMock(centroid_values=np.array([0.0, 0.0])),
        }
        _, depth = engine.get_velocity_and_depth()
        assert np.allclose(depth, np.array([2.0, 2.0]))


    def test_get_velocity_and_depth_computes_velocity_magnitude(self):
        """ velocity = sqrt(xvel^2 + yvel^2) from momentum/depth """
        domain = self.mock_domain()
        engine = self.make_engine(domain, elevation=np.array([0.0]))
        domain.quantities = {
            "stage"     : MagicMock(centroid_values=np.array([2.0])),
            "xmomentum" : MagicMock(centroid_values=np.array([3.0])),  # xvel = 3/2 = 1.5
            "ymomentum" : MagicMock(centroid_values=np.array([4.0])),  # yvel = 4/2 = 2.0
        }
        velocity, _ = engine.get_velocity_and_depth()
        assert np.allclose(velocity, np.array([2.5]))  # sqrt(1.5^2 + 2.0^2)


    def test_get_velocity_and_depth_zeros_velocity_below_depth_limit(self):
        """ Velocity is set to zero where depth < H_LIM_VELOCITY """
        domain = self.mock_domain()
        engine = self.make_engine(domain, elevation=np.array([0.0, 0.0]))
        domain.quantities = {
            "stage"     : MagicMock(centroid_values=np.array([0.0001, 2.0])),  # first cell below H_LIM
            "xmomentum" : MagicMock(centroid_values=np.array([1.0,    1.0])),
            "ymomentum" : MagicMock(centroid_values=np.array([1.0,    1.0])),
        }
        velocity, _ = engine.get_velocity_and_depth()
        assert velocity[0] == 0.0       # zeroed out
        assert velocity[1] > 0.0       # normal cell unaffected


    def test_get_vegetation_returns_correct_baptist_arrays(self):
        """ stemdensity, stemdiameter, stemheight are pulled from the correct Baptist attributes """
        domain = self.mock_domain()
        engine = self.make_engine(domain)
        engine.Baptist = MagicMock()
        engine.Baptist.veg_density.centroid_values  = np.array([100.0])
        engine.Baptist.veg_diameter.centroid_values = np.array([0.01])
        engine.Baptist.veg_height.centroid_values   = np.array([0.5])

        stemdensity, stemdiameter, stemheight = engine.get_vegetation()

        assert np.allclose(stemdensity,  np.array([100.0]))
        assert np.allclose(stemdiameter, np.array([0.01]))
        assert np.allclose(stemheight,   np.array([0.5]))


    def test_set_vegetation_passes_correct_keyword_arguments_to_baptist(self):
        """Arguments are passed to Baptist.set_vegetation with the correct keyword names."""
        domain = self.mock_domain()
        engine = self.make_engine(domain)
        engine.Baptist = MagicMock()

        engine.set_vegetation(stemdensity=np.array([100.0]),
                              stemdiameter=np.array([0.01]),
                              stemheight=np.array([0.5]))

        engine.Baptist.set_vegetation.assert_called_once_with(
            veg_diameter=np.array([0.01]),
            veg_density=np.array([100.0]),
            veg_height=np.array([0.5]),
        )


@pytest.mark.anuga
@pytest.mark.unit
class TestMergeLocalToGlobal:
    """ @staticmethod, no mocking needed """

    def test_basic_merge_maps_local_to_global_ids(self):
        """ Values are placed at correct global indices via f_gids mapping """
        local_data = [
            {"cell_idx": np.array([0, 1, 2]), "fraction": np.array([0.1, 0.2, 0.3])},
            {"cell_idx": np.array([0, 1, 2]), "fraction": np.array([0.4, 0.5, 0.6])},
        ]
        ranks = [0, 1]
        tris_l2g  = [np.array([0, 1, 2]), np.array([3, 4, 5])]
        tris_full_flag = [np.ones(3, dtype=bool), np.ones(3, dtype=bool)]

        merged = AnugaEngine.merge_local_to_global(local_data, ranks, tris_l2g, tris_full_flag)

        np.testing.assert_array_equal(merged["cell_idx"], [0, 1, 2, 3, 4, 5])
        np.testing.assert_allclose(merged["fraction"], [0.1, 0.2, 0.3, 0.4, 0.5, 0.6])


    def test_merge_excludes_ghost_cells(self):
        """ Ghost triangles are dropped even though they have a global ID """
        local_data = [{"cell_idx": np.array([0, 1, 2]), 
                       "fraction": np.array([0.1, 0.2, 0.3])}]

        ranks = [0]
        tris_l2g = [np.array([0, 5, 1])]
        tris_full_flag = [np.array([True, False, True])]

        merged = AnugaEngine.merge_local_to_global(local_data, ranks, tris_l2g, tris_full_flag)

        np.testing.assert_array_equal(merged["cell_idx"], [0, 1])
        np.testing.assert_allclose(merged["fraction"], [0.1, 0.3])


    def test_skipped_rank_uses_its_own_triangle_map(self):
        """
        Rank 0 wrote no file, so only rank 1 is present. Its cells must use
        tris_l2g[1], not tris_l2g[0].
        """
        local_data = [{"cell_idx": np.array([0]), "fraction": np.array([0.7])}]

        ranks = [1]
        tris_l2g = [np.array([0]), np.array([4])]
        tris_full_flag = [np.array([True]), np.array([True])]

        merged = AnugaEngine.merge_local_to_global(local_data, ranks, tris_l2g, tris_full_flag)

        np.testing.assert_array_equal(merged["cell_idx"], [4])
        np.testing.assert_allclose(merged["fraction"], [0.7])


    def test_merge_handles_multiple_variables(self):
        """ All variables are merged, alongside cell_idx """
        local_data = [
            {"cell_idx": np.array([0]), "fraction": np.array([0.5]), "height": np.array([1.0])},
        ]
        ranks = [0]
        tris_l2g = [np.array([0])]
        tris_full_flag = [np.array([True])]

        merged = AnugaEngine.merge_local_to_global(local_data, ranks, tris_l2g, tris_full_flag)

        assert set(merged.keys()) == {"cell_idx", "fraction", "height"}


    def test_length_mismatch_raises(self):
        """ A variable whose length differs from cell_idx is rejected """
        local_data = [
            {"cell_idx": np.array([0, 1]), "fraction": np.array([0.5])},
        ]
        ranks = [0]
        tris_l2g = [np.array([0, 1])]
        tris_full_flag = [np.array([True, True])]

        with pytest.raises(RuntimeError, match="fraction"):
            AnugaEngine.merge_local_to_global(local_data, ranks, tris_l2g, tris_full_flag)


@pytest.mark.anuga
@pytest.mark.unit
class TestAnugaRunVegetationFileMerge:
    """ Behavior of the ANUGA vegetation merge with real rank files on disk. """

    @staticmethod
    def write_sww(tmp_path, p, tris_l2g, is_full):
        """ Minimal rank .sww containing only the triangle maps the merge reads """
        path = tmp_path / f"rank{p}.sww"
        ds = xr.Dataset({
            "tri_l2g": ("tri", np.asarray(tris_l2g, dtype=np.int64)),
            "tri_full_flag": ("tri", np.asarray(is_full, dtype=np.int64)),  # 0/1, as in the real file
        })
        ds.to_netcdf(path, engine="scipy")
        return path


    @staticmethod
    def write_rank_file(veg_dir, p, fname, cell_idx, fraction, attrs=None):
        proc_dir = veg_dir / f"proc{p}"
        proc_dir.mkdir(exist_ok=True)
        ds = xr.Dataset({
            "cell_idx": xr.DataArray(np.asarray(cell_idx, dtype=np.int32)),
            "fraction": xr.DataArray(np.asarray(fraction, dtype=float)),
        })
        if attrs:
            ds.attrs.update(attrs)
        ds.to_netcdf(proc_dir / f"{fname}_proc{p}.nc", engine="scipy")


    def make_engine(self, tmp_path, numprocs=2):
        engine = object.__new__(AnugaEngine)
        engine.numprocs = numprocs

        # Rank 0 owns triangles 0-1; local triangle 2 is a ghost owned by rank 1 (gid 2).
        # Rank 1 owns gids 2-4. Global count = 5.
        sww0 = self.write_sww(tmp_path, 0, tris_l2g=[0, 1, 2], is_full=[1, 1, 0])
        sww1 = self.write_sww(tmp_path, 1, tris_l2g=[2, 3, 4], is_full=[1, 1, 1])
        engine.get_sww_file_list = MagicMock(return_value=[sww0, sww1])
        return engine


    def test_cohort_with_no_rank_files_is_skipped(self, tmp_path):
        engine = self.make_engine(tmp_path)
        veg_dir = tmp_path / "veg"
        veg_dir.mkdir()
        save = MagicMock()

        engine.run_vegetation_file_merge(veg_dir, {"1": {"2": ["cohort0_000"]}}, save)

        save.assert_not_called()


    def test_merged_cohort_is_saved(self, tmp_path):
        engine = self.make_engine(tmp_path)
        veg_dir = tmp_path / "veg"
        veg_dir.mkdir()
        self.write_rank_file(veg_dir, 0, "cohort0_000", [0, 1], [0.1, 0.2])
        save = MagicMock()

        engine.run_vegetation_file_merge(veg_dir, {"1": {"2": ["cohort0_000"]}}, save)

        save.assert_called_once()
        args, kwargs = save.call_args
        assert args[0] == veg_dir
        assert args[1] == "cohort0_000"
        assert "saved_attrs" in kwargs


    def test_values_assembled_across_ranks(self, tmp_path):
        engine = self.make_engine(tmp_path)
        veg_dir = tmp_path / "veg"
        veg_dir.mkdir()
        # Rank 0 writes a ghost entry (local 2, fraction 9.9) that must be dropped.
        self.write_rank_file(veg_dir, 0, "cohort0_000", [0, 1, 2], [0.1, 0.2, 9.9])
        self.write_rank_file(veg_dir, 1, "cohort0_000", [0, 1, 2], [0.3, 0.4, 0.5])
        save = MagicMock()

        engine.run_vegetation_file_merge(veg_dir, {"1": {"2": ["cohort0_000"]}}, save)

        merged = save.call_args[0][2]
        np.testing.assert_array_equal(merged["cell_idx"], [0, 1, 2, 3, 4])
        np.testing.assert_allclose(merged["fraction"], [0.1, 0.2, 0.3, 0.4, 0.5])


    def test_attrs_from_first_found_file(self, tmp_path):
        engine = self.make_engine(tmp_path)
        veg_dir = tmp_path / "veg"
        veg_dir.mkdir()
        # Rank 0 has no file; rank 1's attributes should be used.
        self.write_rank_file(veg_dir, 1, "cohort0_000", [0], [0.5],
                             attrs={"eco_year": 2, "ets": 3, "cohort": 0})
        save = MagicMock()

        engine.run_vegetation_file_merge(veg_dir, {"1": {"2": ["cohort0_000"]}}, save)

        saved = save.call_args[1]["saved_attrs"]
        assert saved["eco_year"] == 2
        assert saved["ets"] == 3
        assert saved["n_cells"] == 5   # max(tris_l2g) + 1 across all ranks


    def test_proc_files_and_dirs_removed(self, tmp_path):
        engine = self.make_engine(tmp_path)
        veg_dir = tmp_path / "veg"
        veg_dir.mkdir()
        self.write_rank_file(veg_dir, 0, "cohort0_000", [0], [0.1])
        self.write_rank_file(veg_dir, 1, "cohort0_000", [0], [0.3])

        engine.run_vegetation_file_merge(veg_dir, {"1": {"2": ["cohort0_000"]}}, MagicMock())

        assert not (veg_dir / "proc0").exists()
        assert not (veg_dir / "proc1").exists()


# class TestMergeParallelVeg:
#     """ Old tests before merge_parallel_veg() was abstracted """

#     @pytest.fixture(autouse=True)
#     def patch_reporter(self):
#         with patch("dycove.sim.engines.ANUGA_hydro.r"):
#             yield


#     @staticmethod
#     def make_engine(tmp_path, numprocs=2, n_cohorts=1):
#         domain = MagicMock()
#         domain.get_name.return_value = f"test_domain_P{numprocs}_0"  # 0 for myid == 0
#         domain.get_datadir.return_value = str(tmp_path)

#         # with patch("dycove.sim.engines.ANUGA_hydro._import_anuga",
#         #            return_value=(0, numprocs, MagicMock(), MagicMock())):
#         engine = AnugaEngine(domain)
        
#         engine.veg = MagicMock()
#         engine.veg.cohorts = [MagicMock()] * n_cohorts
#         engine.rank, engine.numprocs, engine.barrier = 0, numprocs, MagicMock()
        
#         return engine


#     @staticmethod
#     def write_sww_file(path, tri_l2g, tri_full_flag):
#         """ Write a minimal fake .sww file with just the fields merge_parallel_veg needs """
#         ds = xr.Dataset({
#             "tri_l2g"       : xr.DataArray(tri_l2g),
#             "tri_full_flag" : xr.DataArray(tri_full_flag),
#         })
#         ds.to_netcdf(path)


#     @staticmethod
#     def write_cohort_file(path, fraction, attrs=None):
#         """ Write a minimal vegetation cohort NetCDF file """
#         ds = xr.Dataset({"fraction": xr.DataArray(fraction)})
#         if attrs:
#             ds.attrs.update(attrs)
#         ds.to_netcdf(path, engine="scipy")


#     @staticmethod
#     def run_merge(engine, tmp_path, file_index=None):
#         """ Call the merge logic directly and return the save_netcdf mock """
#         file_index = file_index or {"1": {"2": ["cohort0_000"]}}
#         save_netcdf = MagicMock()
#         engine.run_vegetation_file_merge(tmp_path, file_index, save_netcdf)
#         return save_netcdf


#     def test_raises_filenotfounderror_when_cohort_file_missing(self, tmp_path):
#         """ FileNotFoundError is raised when a processor cohort file does not exist """
#         engine = self.make_engine(tmp_path)

#         # Write SWW files
#         for p in range(engine.numprocs):
#             self.write_sww_file(
#                 tmp_path / f"test_domain_P{engine.numprocs}_{p}.sww",
#                 tri_l2g=np.array([0, 1]),
#                 tri_full_flag=np.array([1, 1])
#             )

#         # Write only proc 0 cohort file, not proc 1
#         self.write_cohort_file(tmp_path / "cohort0_000_proc0.nc", fraction=np.array([0.1, 0.2]))

#         with pytest.raises(FileNotFoundError):
#             self.run_merge(engine, tmp_path)
    

#     def test_merged_file_created(self, tmp_path):
#         """ A merged output NetCDF file is created after merging processor files """
#         engine = self.make_engine(tmp_path)

#         for p in range(engine.numprocs):
#             self.write_sww_file(
#                 tmp_path / f"test_domain_P{engine.numprocs}_{p}.sww",
#                 tri_l2g=np.array([p]),       # proc 0 owns global 0, proc 1 owns global 1
#                 tri_full_flag=np.array([1])
#             )
#             self.write_cohort_file(tmp_path / f"cohort0_000_proc{p}.nc",
#                                    fraction=np.array([0.1 * (p + 1)]))

#         save_netcdf = self.run_merge(engine, tmp_path)

#         save_netcdf.assert_called_once()


#     def test_processor_files_deleted_after_merge(self, tmp_path):
#         """ Individual processor cohort files are removed after merging """
#         engine = self.make_engine(tmp_path)

#         for p in range(engine.numprocs):
#             self.write_sww_file(
#                 tmp_path / f"test_domain_P{engine.numprocs}_{p}.sww",
#                 tri_l2g=np.array([p]),
#                 tri_full_flag=np.array([1])
#             )
#             self.write_cohort_file(tmp_path / f"cohort0_000_proc{p}.nc",
#                                    fraction=np.array([0.5]))

#         self.run_merge(engine, tmp_path)

#         assert not (tmp_path / "cohort0_000_proc0.nc").exists()
#         assert not (tmp_path / "cohort0_000_proc1.nc").exists()


#     def test_attrs_taken_from_proc0_file(self, tmp_path):
#         """ Merged file attrs come from processor 0's cohort file """
#         engine = self.make_engine(tmp_path)

#         for p in range(engine.numprocs):
#             self.write_sww_file(
#                 tmp_path / f"test_domain_P{engine.numprocs}_{p}.sww",
#                 tri_l2g=np.array([p]),
#                 tri_full_flag=np.array([1])
#             )
#             self.write_cohort_file(tmp_path / f"cohort0_000_proc{p}.nc",
#                                    fraction=np.array([0.5]),
#                                    attrs={"eco_year": 1, "ets": 3, "cohort": 0})

#         save_netcdf = self.run_merge(engine, tmp_path)

#         saved_attrs = save_netcdf.call_args[1]["saved_attrs"]
        
#         assert saved_attrs["eco_year"] == 1
#         assert saved_attrs["ets"] == 3


#     def test_merged_values_correctly_assembled_from_processors(self, tmp_path):
#         """ Global array contains correct values from each processor at the right indices """
#         engine = self.make_engine(tmp_path)

#         # proc 0 owns global cells 0,1 — proc 1 owns global cells 2,3
#         for p in range(engine.numprocs):
#             self.write_sww_file(
#                 tmp_path / f"test_domain_P{engine.numprocs}_{p}.sww",
#                 tri_l2g=np.array([p*2, p*2+1]),
#                 tri_full_flag=np.array([1, 1])
#             )
#             self.write_cohort_file(tmp_path / f"cohort0_000_proc{p}.nc",
#                                    fraction=np.array([0.1*(p*2+1), 0.1*(p*2+2)]))

#         save_netcdf = self.run_merge(engine, tmp_path)

#         merged_data = save_netcdf.call_args[0][2]  # third positional arg is the merged data dict
        
#         assert np.allclose(merged_data["fraction"], [0.1, 0.2, 0.3, 0.4])


#     def test_save_netcdf_has_correct_filename(self, tmp_path):
#         """ Global array contains correct values from each processor at the right indices """
#         engine = self.make_engine(tmp_path)

#         # proc 0 owns global cells 0,1 — proc 1 owns global cells 2,3
#         for p in range(engine.numprocs):
#             self.write_sww_file(
#                 tmp_path / f"test_domain_P{engine.numprocs}_{p}.sww",
#                 tri_l2g=np.array([p]),
#                 tri_full_flag=np.array([1])
#             )
#             self.write_cohort_file(tmp_path / f"cohort0_000_proc{p}.nc",
#                                    fraction=np.array([0.5]))

#         save_netcdf = self.run_merge(engine, tmp_path)
        
#         assert save_netcdf.call_args[0][1] == "cohort0_000"