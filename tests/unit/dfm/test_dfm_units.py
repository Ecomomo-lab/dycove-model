import numpy as np
import pytest
import xarray as xr

from unittest.mock import MagicMock, patch

from dycove import DFM_hydro
from dycove.sim.engines.DFM_parallel_config import PartitionMapper


@pytest.mark.dfm
@pytest.mark.unit
def test_dfm_engine_imports():
    assert callable(DFM_hydro.DFM)
    assert callable(DFM_hydro.DFMEngine)


@pytest.mark.dfm
@pytest.mark.unit
def test_engine_implements_abstract_methods():
    missing = sorted(getattr(DFM_hydro.DFMEngine, "__abstractmethods__", ()))
    assert not missing, f"{DFM_hydro.DFMEngine.__name__} missing: {missing}"


def make_partition_maps():
    """
    Two-rank layout: gid 2 is a ghost on rank 0 and owned on rank 1.

    Local BMI order on each rank:
    
    rank 0:
        gid 3 = owned
        gid 2 = ghost
    
    rank 1:
        gid 1 = owned
        gid 2 = owned
        gid 3 = ghost
    
    Complete physical domain = gids 1, 2, 3.
    """
    return [
        (np.array([3, 2], dtype=np.int64), np.array([True, False])),
        (np.array([1, 2, 3], dtype=np.int64), np.array([True, True, False])),
    ]


def write_merged_map(model_dir, globalnr):
    output_dir = model_dir / "output"
    output_dir.mkdir(exist_ok=True)

    ds = xr.Dataset({"mesh2d_flowelem_globalnr": 
                     xr.DataArray(np.asarray(globalnr, dtype=np.int64))
                     })
    ds.to_netcdf(output_dir / "FlowFM_map.nc", engine="scipy")


@pytest.mark.dfm
@pytest.mark.unit
class TestDFMParallelVegetationMerge:
    """
    Unit tests for reconstruction of rank-local DYCOVE vegetation
    output onto the native merged DFM map ordering.

    After NT's refactor Fall 2026: old merge_parallel_veg() test now 
    targets run_vegetation_file_merge(), which holds reconstruction 
    logic.

    As with ANUGA, the refactor removes need to pass OutputManager
    to merge_parallel_veg().
    """

    @staticmethod
    def make_engine(tmp_path):

        # Avoid DFM/BMI initialization; construct only the state required
        # by run_vegetation_file_merge().
        engine = object.__new__(DFM_hydro.DFMEngine)

        engine.model_dir = tmp_path
        engine.output_dir = tmp_path / "output"
        engine.mdu_path = tmp_path / "FlowFM.mdu"

        engine.numprocs = 2

        engine.partition_maps = make_partition_maps()

        return engine


    @staticmethod
    def make_outputdir(tmp_path):
        veg_output_dir = tmp_path / "veg_output"
        veg_output_dir.mkdir()
        return veg_output_dir

    
    @staticmethod
    def write_rank_file(veg_output_dir, rank, fname, cell_idx, fraction, attrs=None):
        """ Write one rank's cohort file into its proc subdirectory """
        proc_dir = veg_output_dir / f"proc{rank}"
        proc_dir.mkdir(exist_ok=True)

        ds = xr.Dataset({
            "cell_idx": xr.DataArray(np.asarray(cell_idx, dtype=np.int32)),
            "fraction": xr.DataArray(np.asarray(fraction, dtype=float)),
        })
        if attrs:
            ds.attrs.update(attrs)

        ds.to_netcdf(proc_dir / f"{fname}_proc{rank}.nc", engine="scipy")


    @staticmethod
    def make_file_index():
        return {"1": {"2": ["cohort0_000"]}}


    def test_merge_uses_owned_cells_and_native_dfm_map_order(
        self,
        tmp_path,
    ):
        """
        Vegetation is reconstructed from owned cells only and written
        in the exact global-cell order of the native merged DFM map.
        """
        engine = self.make_engine(tmp_path)
        write_merged_map(tmp_path, [3, 1, 2])
        veg_output_dir = self.make_outputdir(tmp_path)
        save_as_netcdf = MagicMock()

        # rank 0 local BMI order = [gid3 owned, gid2 ghost]
        self.write_rank_file(veg_output_dir, 0, "cohort0_000",
                             cell_idx=[0, 1], fraction=[0.30, 9.99],
                             attrs={"eco_year": 1, "ets": 2, "cohort": 0}
                             )
        # rank 1 local BMI order = [gid1 owned, gid2 owned, gid3 ghost]
        self.write_rank_file(veg_output_dir, 1, "cohort0_000",
                             cell_idx=[0, 1, 2], fraction=[0.10, 0.20, 8.88],
                             attrs={"eco_year": 1, "ets": 2, "cohort": 0}
                             )

        engine.run_vegetation_file_merge(veg_output_dir, self.make_file_index(), save_as_netcdf)

        save_as_netcdf.assert_called_once()
        args, kwargs = save_as_netcdf.call_args

        assert args[0] == veg_output_dir
        assert args[1] == "cohort0_000"

        # Native merged DFM map order = [gid3, gid1, gid2]
        # Therefore expected vegetation = [0.30, 0.10, 0.20].
        merged = args[2]

        # Ghost values 9.99 and 8.88 must not appear.
        assert 9.99 not in merged["fraction"]
        assert 8.88 not in merged["fraction"]

        # Native merged DFM map order = [gid3, gid1, gid2] -> output indices 0, 1, 2
        np.testing.assert_array_equal(merged["cell_idx"], [0, 1, 2])
        np.testing.assert_allclose(merged["fraction"], [0.30, 0.10, 0.20])

        assert kwargs["saved_attrs"]["eco_year"] == 1
        assert kwargs["saved_attrs"]["ets"] == 2
        assert kwargs["saved_attrs"]["cohort"] == 0
        assert kwargs["saved_attrs"]["n_cells"] == 3  # set by the merge itself


    def test_merge_removes_rank_local_files_and_dirs(self, tmp_path):
        """Rank-local vegetation files and their proc dirs are deleted after a successful merge."""
        engine = self.make_engine(tmp_path)
        write_merged_map(tmp_path, [3, 1, 2])
        veg_output_dir = self.make_outputdir(tmp_path)

        self.write_rank_file(veg_output_dir, 0, "cohort0_000",
                             cell_idx=[0, 1], fraction=[0.30, 9.99])
        self.write_rank_file(veg_output_dir, 1, "cohort0_000",
                             cell_idx=[0, 1, 2], fraction=[0.10, 0.20, 8.88])

        engine.run_vegetation_file_merge(veg_output_dir, self.make_file_index(), MagicMock())

        assert not list(veg_output_dir.glob("*_proc*.nc"))  # old but keeping anyway, shouldn't be here to begin with
        assert not (veg_output_dir / "proc0").exists()
        assert not (veg_output_dir / "proc1").exists()


    def test_missing_rank_file_is_skipped(self, tmp_path):
        """ A rank with no file is skipped; but the merge must still runs with the others """
        engine = self.make_engine(tmp_path)
        write_merged_map(tmp_path, [3, 1, 2])
        veg_output_dir = self.make_outputdir(tmp_path)
        save_as_netcdf = MagicMock()

        # Only rank 0 wrote this cohort
        self.write_rank_file(veg_output_dir, 0, "cohort0_000",
                             cell_idx=[0, 1], fraction=[0.30, 9.99])

        engine.run_vegetation_file_merge(veg_output_dir, self.make_file_index(), save_as_netcdf)

        save_as_netcdf.assert_called_once()
        merged = save_as_netcdf.call_args[0][2]
        np.testing.assert_array_equal(merged["cell_idx"], [0])   # gid3 only
        np.testing.assert_allclose(merged["fraction"], [0.30])


    def test_cohort_with_no_rank_files_is_not_saved(self, tmp_path):
        """ A cohort name with no files on any rank is skipped without error """
        engine = self.make_engine(tmp_path)
        write_merged_map(tmp_path, [3, 1, 2])
        veg_output_dir = self.make_outputdir(tmp_path)
        save_as_netcdf = MagicMock()

        engine.run_vegetation_file_merge(veg_output_dir, self.make_file_index(), save_as_netcdf)

        save_as_netcdf.assert_not_called()


@pytest.mark.dfm
@pytest.mark.unit
class TestDFMParallelMergeHelpers:
    """ Tests for parallel merge helper methods. """

    def test_owned_global_ids_exclude_ghost_cells(self):
        owned = DFM_hydro.DFMEngine.get_owned_global_cell_ids(make_partition_maps())

        assert sorted(owned.tolist()) == [1, 2, 3]


    def test_owned_global_ids_each_cell_counted_once(self):
        # Each global cell should appear exactly once among owned cells.
        partition_maps = make_partition_maps()
        owned = DFM_hydro.DFMEngine.get_owned_global_cell_ids(partition_maps)

        assert len(owned) == len(np.unique(owned)) == 3


    def test_owned_global_ids_duplicate_raises(self):
        # gid 2 owned by both ranks.
        partition_maps = [(np.array([3, 2]), np.array([True, True])),
                          (np.array([1, 2]), np.array([True, True])),
                          ]

        with pytest.raises(RuntimeError, match="Duplicate"):
            DFM_hydro.DFMEngine.get_owned_global_cell_ids(partition_maps)


    def test_merged_map_cell_order_follows_native_map(self, tmp_path):
        write_merged_map(tmp_path, [3, 1, 2])

        order = DFM_hydro.DFMEngine.get_merged_map_cell_order(
            tmp_path / "output",
            tmp_path / "FlowFM.mdu",
            owned_global_ids=np.array([1, 2, 3]),
        )

        assert np.array_equal(order, [3, 1, 2])


    def test_merged_map_cell_order_ignores_owned_id_input_order(self, tmp_path):
        # The owned IDs are a set; their order should not affect the result.
        write_merged_map(tmp_path, [3, 1, 2])

        order = DFM_hydro.DFMEngine.get_merged_map_cell_order(
            tmp_path / "output",
            tmp_path / "FlowFM.mdu",
            owned_global_ids=np.array([2, 3, 1]),
        )

        np.testing.assert_array_equal(order, [3, 1, 2])


    def test_merged_map_cell_order_mismatch_raises(self, tmp_path):
        write_merged_map(tmp_path, [3, 1, 2])

        with pytest.raises(RuntimeError, match="do not match"):
            DFM_hydro.DFMEngine.get_merged_map_cell_order(
                tmp_path / "output",
                tmp_path / "FlowFM.mdu",
                owned_global_ids=np.array([1, 2, 4]),
            )


@pytest.mark.dfm
@pytest.mark.unit
class TestDFMMergeParallelVegRankOperations:
    """ Check rank gating and error propagation for vegetation merge. """

    @staticmethod
    def make_engine(rank):
        engine = object.__new__(DFM_hydro.DFMEngine)

        # If DFMEngine.rank is a read-only property, patch it instead.
        engine.rank = rank
        engine.barrier = MagicMock()
        engine.comm = MagicMock()
        engine.comm.bcast.side_effect = lambda obj, root=0: obj

        engine.model_dir = "model_dir"
        engine.dfm_path = "dfm_path"
        engine.mdu_path = "mdu_path"
        engine.partition_maps = "partition_maps"

        return engine


    def test_rank0_runs_vegetation_merge(self):
        engine = self.make_engine(rank=0)

        with patch.object(DFM_hydro.DFMEngine, "run_vegetation_file_merge") as veg_merge:
            engine.merge_parallel_veg("outdir", {"1": {}}, MagicMock())

        veg_merge.assert_called_once()


    def test_nonzero_rank_does_not_merge(self):
        engine = self.make_engine(rank=1)

        with patch.object(DFM_hydro.DFMEngine, "run_vegetation_file_merge") as veg_merge:
            engine.merge_parallel_veg("outdir", {"1": {}}, MagicMock())

        veg_merge.assert_not_called()


    def test_rank0_failure_is_broadcast_and_raised(self, monkeypatch):
        engine = self.make_engine(rank=0)
        monkeypatch.setattr(DFM_hydro, "r", MagicMock())

        with patch.object(DFM_hydro.DFMEngine, "run_vegetation_file_merge",
                          side_effect=ValueError("boom")):
            with pytest.raises(RuntimeError, match="vegetation file merge failed"):
                engine.merge_parallel_veg("outdir", {"1": {}}, MagicMock())

        sent = engine.comm.bcast.call_args[0][0]
        assert "ValueError: boom" in sent


    def test_nonzero_rank_raises_when_root_failed(self, monkeypatch):
        engine = self.make_engine(rank=1)
        monkeypatch.setattr(DFM_hydro, "r", MagicMock())

        # Root's failure message arrives via the broadcast
        engine.comm.bcast.side_effect = lambda obj, root=0: (
            "Parallel vegetation file merge failed: ValueError: boom"
        )

        with patch.object(DFM_hydro.DFMEngine, "run_vegetation_file_merge") as veg_merge:
            with pytest.raises(RuntimeError, match="vegetation file merge failed"):
                engine.merge_parallel_veg("outdir", {"1": {}}, MagicMock())

        veg_merge.assert_not_called()


@pytest.mark.dfm
@pytest.mark.unit
class TestDFMPartitionMetadata:
    """Tests for supported DFM partition ownership metadata conventions."""

    @pytest.mark.dfm
    @pytest.mark.unit
    def test_reads_mesh2d_partition_metadata(self, tmp_path):
        net_file = tmp_path / "partition_mesh2d.nc"

        ds = xr.Dataset({
            "mesh2d_netelem_globalnr": xr.DataArray(
                np.array([3, 1, 2], dtype=np.int64)
            ),
            "mesh2d_netelem_domain": xr.DataArray(
                np.array([0, 1, 1], dtype=np.int32)
            ),
        })

        ds.to_netcdf(net_file, engine="scipy")

        globalnr, domain = PartitionMapper.read_partition_cell_metadata(
            net_file
        )

        assert np.array_equal(
            globalnr,
            np.array([3, 1, 2], dtype=np.int64),
        )
        assert np.array_equal(
            domain,
            np.array([0, 1, 1], dtype=np.int32),
        )


    def test_reads_iglobal_idomain_partition_metadata(self, tmp_path):
        net_file = tmp_path / "partition_iglobal.nc"

        ds = xr.Dataset({
            "iglobal_s": xr.DataArray(
                np.array([8, 4, 6], dtype=np.int64)
            ),
            "idomain": xr.DataArray(
                np.array([0, 0, 1], dtype=np.int32)
            ),
        })

        ds.to_netcdf(net_file, engine="scipy")

        globalnr, domain = PartitionMapper.read_partition_cell_metadata(
            net_file
        )

        assert np.array_equal(
            globalnr,
            np.array([8, 4, 6], dtype=np.int64),
        )
        assert np.array_equal(
            domain,
            np.array([0, 0, 1], dtype=np.int32),
        )


    def test_unrecognized_metadata_raises(self, tmp_path):
        net_file = tmp_path / "partition_unknown.nc"

        ds = xr.Dataset({
            "something_else": xr.DataArray(np.array([1, 2, 3]))
        })

        ds.to_netcdf(net_file, engine="scipy")

        with pytest.raises(RuntimeError, match="recognized"):
            PartitionMapper.read_partition_cell_metadata(net_file)