import numpy as np
import pytest
import xarray as xr
import os

from unittest.mock import MagicMock, patch
from pytest import mark

from dycove import DFM_hydro
from dycove.sim.engines.DFM_parallel_config import PartitionMapper


@mark.dfm
@mark.unit
def test_dfm_engine_imports():
    assert callable(DFM_hydro.DFM)
    assert callable(DFM_hydro.DFMEngine)


@mark.dfm
@mark.unit
def test_engine_implements_abstract_methods():
    missing = sorted(getattr(DFM_hydro.DFMEngine, "__abstractmethods__", ()))
    assert not missing, f"{DFM_hydro.DFMEngine.__name__} missing: {missing}"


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
        engine.mdu_path = tmp_path / "FlowFM.mdu"

        # Local BMI order on each rank:
        #
        # rank 0:
        #   gid 3 = owned
        #   gid 2 = ghost
        #
        # rank 1:
        #   gid 1 = owned
        #   gid 2 = owned
        #   gid 3 = ghost
        #
        # Complete physical domain = gids 1, 2, 3.
        engine.partition_maps = [
            (
                np.array([3, 2], dtype=np.int64),
                np.array([True, False]),
            ),
            (
                np.array([1, 2, 3], dtype=np.int64),
                np.array([True, True, False]),
            ),
        ]

        return engine


    @staticmethod
    def write_merged_map(tmp_path):
        output_dir = tmp_path / "output"
        output_dir.mkdir()

        # Deliberately NOT ascending global-ID order.
        # This verifies vegetation follows the native merged DFM map,
        # rather than assuming output_index == global_id - 1.
        ds = xr.Dataset({
            "mesh2d_flowelem_globalnr": xr.DataArray(
                np.array([3, 1, 2], dtype=np.int64)
            )
        })

        ds.to_netcdf(
            output_dir / "FlowFM_map.nc",
            engine="scipy",
        )


    @staticmethod
    def write_cohort_file(path, fraction, attrs=None):
        ds = xr.Dataset({
            "fraction": xr.DataArray(
                np.asarray(fraction, dtype=float)
            )
        })

        if attrs:
            ds.attrs.update(attrs)

        ds.to_netcdf(path, engine="scipy")


    @staticmethod
    def make_outputdir(tmp_path):
        outputdir = tmp_path / "veg_output"
        outputdir.mkdir()
        return outputdir


    @staticmethod
    def make_file_index():
        return {"1": {"2": ["cohort0_000"]}}


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_merge_uses_owned_cells_and_native_dfm_map_order(
        self,
        tmp_path,
    ):
        """
        Vegetation is reconstructed from owned cells only and written
        in the exact global-cell order of the native merged DFM map.
        """
        engine = self.make_engine(tmp_path)
        self.write_merged_map(tmp_path)

        outputdir = self.make_outputdir(tmp_path)
        save_as_netcdf = MagicMock()

        # rank 0 local BMI order = [gid3 owned, gid2 ghost]
        self.write_cohort_file(
            outputdir / "cohort0_000_proc0.nc",
            fraction=[0.30, 9.99],
            attrs={"eco_year": 1, "ets": 2, "cohort": 0},
        )

        # rank 1 local BMI order = [gid1 owned, gid2 owned, gid3 ghost]
        self.write_cohort_file(
            outputdir / "cohort0_000_proc1.nc",
            fraction=[0.10, 0.20, 8.88],
            attrs={"eco_year": 1, "ets": 2, "cohort": 0},
        )

        engine.run_vegetation_file_merge(
            outputdir,
            self.make_file_index(),
            save_as_netcdf,
        )

        save_as_netcdf.assert_called_once()
        args, kwargs = save_as_netcdf.call_args

        assert args[0] == outputdir
        assert args[1] == "cohort0_000"

        # Native merged DFM map order = [gid3, gid1, gid2]
        # Therefore expected vegetation = [0.30, 0.10, 0.20].
        merged_data = args[2]

        assert np.allclose(
            merged_data["fraction"],
            [0.30, 0.10, 0.20],
        )

        # Ghost values 9.99 and 8.88 must not appear.
        assert 9.99 not in merged_data["fraction"]
        assert 8.88 not in merged_data["fraction"]

        # Attributes from the first rank file are passed through.
        assert kwargs["saved_attrs"]["eco_year"] == 1
        assert kwargs["saved_attrs"]["ets"] == 2
        assert kwargs["saved_attrs"]["cohort"] == 0


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_merge_removes_rank_local_files(self, tmp_path):
        """Rank-local vegetation files are deleted after a successful merge."""
        engine = self.make_engine(tmp_path)
        self.write_merged_map(tmp_path)

        outputdir = self.make_outputdir(tmp_path)

        self.write_cohort_file(
            outputdir / "cohort0_000_proc0.nc",
            fraction=[0.30, 9.99],
        )
        self.write_cohort_file(
            outputdir / "cohort0_000_proc1.nc",
            fraction=[0.10, 0.20, 8.88],
        )

        engine.run_vegetation_file_merge(
            outputdir,
            self.make_file_index(),
            MagicMock(),
        )

        assert not list(outputdir.glob("*_proc*.nc"))


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_merge_raises_if_rank_file_missing(self, tmp_path):
        engine = self.make_engine(tmp_path)
        self.write_merged_map(tmp_path)

        outputdir = self.make_outputdir(tmp_path)

        # Only rank 0 file exists.
        self.write_cohort_file(
            outputdir / "cohort0_000_proc0.nc",
            fraction=[0.30, 9.99],
        )

        with pytest.raises(FileNotFoundError):
            engine.run_vegetation_file_merge(
                outputdir,
                self.make_file_index(),
                MagicMock(),
            )


class TestDFMParallelMergeHelpers:
    """Tests for helper methods split out of the old merge logic."""

    @staticmethod
    def write_merged_map(tmp_path, globalnr):
        output_dir = tmp_path / "output"
        output_dir.mkdir()

        ds = xr.Dataset({
            "mesh2d_flowelem_globalnr": xr.DataArray(
                np.asarray(globalnr, dtype=np.int64)
            )
        })

        ds.to_netcdf(output_dir / "FlowFM_map.nc", engine="scipy")


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_owned_global_ids_exclude_ghost_cells(self):
        partition_maps = [
            (np.array([3, 2]), np.array([True, False])),
            (np.array([1, 2, 3]), np.array([True, True, False])),
        ]

        owned = DFM_hydro.DFMEngine.get_owned_global_cell_ids(partition_maps)

        assert sorted(owned.tolist()) == [1, 2, 3]


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_owned_global_ids_duplicate_raises(self):
        # gid 2 owned by both ranks.
        partition_maps = [
            (np.array([3, 2]), np.array([True, True])),
            (np.array([1, 2]), np.array([True, True])),
        ]

        with pytest.raises(RuntimeError, match="Duplicate"):
            DFM_hydro.DFMEngine.get_owned_global_cell_ids(partition_maps)


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_merged_map_cell_order_follows_native_map(self, tmp_path):
        self.write_merged_map(tmp_path, [3, 1, 2])

        order = DFM_hydro.DFMEngine.get_merged_map_cell_order(
            tmp_path,
            tmp_path / "FlowFM.mdu",
            owned_global_ids=np.array([1, 2, 3]),
        )

        assert np.array_equal(order, [3, 1, 2])


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_merged_map_cell_order_mismatch_raises(self, tmp_path):
        self.write_merged_map(tmp_path, [3, 1, 2])

        with pytest.raises(RuntimeError, match="do not match"):
            DFM_hydro.DFMEngine.get_merged_map_cell_order(
                tmp_path,
                tmp_path / "FlowFM.mdu",
                owned_global_ids=np.array([1, 2, 4]),
            )


class TestDFMMergeParallelVegRankOperations:
    """
    The old tests mocked get_rank() to check merge_parallel_veg() is a
    rank-0 operation. The reconstruction itself is now covered above, so
    these tests only check rank gating and error propagation.
    """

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


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_rank0_runs_map_and_vegetation_merge(self):
        engine = self.make_engine(rank=0)

        with patch.object(DFM_hydro.DFMEngine, "run_dfm_mapmerge") as dfm_merge, \
             patch.object(DFM_hydro.DFMEngine, "run_vegetation_file_merge") as veg_merge:

            engine.merge_parallel_veg("outdir", {"1": {}}, MagicMock())

        dfm_merge.assert_called_once()
        veg_merge.assert_called_once()


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_nonzero_rank_does_not_merge(self):
        engine = self.make_engine(rank=1)

        with patch.object(DFM_hydro.DFMEngine, "run_dfm_mapmerge") as dfm_merge, \
             patch.object(DFM_hydro.DFMEngine, "run_vegetation_file_merge") as veg_merge:

            engine.merge_parallel_veg("outdir", {"1": {}}, MagicMock())

        dfm_merge.assert_not_called()
        veg_merge.assert_not_called()


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_rank0_failure_broadcasts_as_runtime_error(self, monkeypatch):
        engine = self.make_engine(rank=0)
        monkeypatch.setattr(DFM_hydro, "r", MagicMock())

        with patch.object(
            DFM_hydro.DFMEngine,
            "run_dfm_mapmerge",
            side_effect=FileNotFoundError("no dfmoutput"),
        ), patch.object(DFM_hydro.DFMEngine, "run_vegetation_file_merge"):

            with pytest.raises(RuntimeError, match="map reconstruction failed"):
                engine.merge_parallel_veg("outdir", {"1": {}}, MagicMock())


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


    @pytest.mark.dfm
    @pytest.mark.unit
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


    @pytest.mark.dfm
    @pytest.mark.unit
    def test_unrecognized_metadata_raises(self, tmp_path):
        net_file = tmp_path / "partition_unknown.nc"

        ds = xr.Dataset({
            "something_else": xr.DataArray(np.array([1, 2, 3]))
        })

        ds.to_netcdf(net_file, engine="scipy")

        with pytest.raises(RuntimeError, match="recognized"):
            PartitionMapper.read_partition_cell_metadata(net_file)