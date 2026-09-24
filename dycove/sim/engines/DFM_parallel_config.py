
import numpy as np
import re
import xarray as xr

from dycove.utils.simulation_reporting import Reporter


r = Reporter()

class PartitionMapper:

    def __init__(self, rank, comm, model_dir, mdu_path, n_cells, iglobal_s):
        self.rank = rank
        self.comm = comm
        self.model_dir = model_dir
        self.mdu_path = mdu_path
        self.n_cells = n_cells
        self.iglobal_s = iglobal_s


    def build_mapping(self):
        """
        Build local DFM cell ownership/global numbering in BMI order.

        Global cell IDs are obtained directly from the D-Flow FM BMI
        variable ``iglobal_s``. Ownership information is read from this
        rank's partitioned NetCDF mesh and reordered into BMI-local order.
        """

        self.partition_globalnr = self.get_bmi_global_cell_ids()

        net_file = self.get_partition_net_file()
        net_globalnr, net_domain = self.read_partition_cell_metadata(net_file)

        self.partition_domain, self.partition_owned = self.map_partition_ownership(
            net_globalnr, net_domain, net_file,
        )

        if self.rank == 0:
            print(
                f"DYCOVE DFM partition mapping rank={self.rank}: "
                f"local={self.n_cells}, "
                f"owned={np.count_nonzero(self.partition_owned)}, "
                f"ghost={np.count_nonzero(~self.partition_owned)}",
                flush=True,
            )

        partition_maps = self.gather_partition_mappings()

        return partition_maps


    def get_bmi_global_cell_ids(self):
        """Return DFM global cell IDs in BMI-local array order."""

        bmi_globalnr = np.asarray(self.iglobal_s).reshape(-1)

        if len(bmi_globalnr) < self.n_cells:
            raise RuntimeError(
                f"Rank {self.rank}: iglobal_s length "
                f"{len(bmi_globalnr)} < ndxi {self.n_cells}"
            )

        return np.asarray(bmi_globalnr[:self.n_cells], dtype=np.int64)
    

    def get_partition_net_file(self):
        """Return the rank-local mesh path from the partition MDU NetFile."""

        partition_mdu = (self.model_dir / f"{self.mdu_path.stem}_{self.rank:04d}.mdu")

        if not partition_mdu.exists():
            raise FileNotFoundError(f"Partition MDU file not found: {partition_mdu}")

        partition_mdu_vars = {}

        for line in partition_mdu.read_text().splitlines():
            if "=" in line:
                slist = re.split("=|#", line)

                if len(slist) >= 2:
                    key = slist[0].strip().lower()
                    partition_mdu_vars[key] = slist[1].strip()

        if "netfile" not in partition_mdu_vars:
            raise RuntimeError(
                f"Partition MDU {partition_mdu.name} "
                "does not contain a NetFile entry."
            )

        net_file = (self.model_dir / partition_mdu_vars["netfile"])

        if not net_file.exists():
            raise FileNotFoundError(f"Partition mesh file not found: {net_file}")

        return net_file
    

    @staticmethod
    def read_partition_cell_metadata(net_file):
        """Read global cell IDs and ownership from a partition mesh."""

        var_pairs = [
            ("mesh2d_netelem_globalnr", "mesh2d_netelem_domain"),
            ("iglobal_s", "idomain"),
        ]

        with xr.open_dataset(net_file, decode_cf=False) as ds:
            for gid_var, dom_var in var_pairs:
                if gid_var in ds and dom_var in ds:
                    return (
                        np.asarray(ds[gid_var].values, dtype=np.int64),
                        np.asarray(ds[dom_var].values, dtype=np.int32),
                    )

            # if ("mesh2d_netelem_globalnr" in ds
            #     and "mesh2d_netelem_domain" in ds
            # ):
            #     net_globalnr = np.asarray(
            #         ds["mesh2d_netelem_globalnr"].values,
            #         dtype=np.int64,
            #     )
            #     net_domain = np.asarray(
            #         ds["mesh2d_netelem_domain"].values,
            #         dtype=np.int32,
            #     )

            # elif ("iglobal_s" in ds and "idomain" in ds):
            #     net_globalnr = np.asarray(ds["iglobal_s"].values, dtype=np.int64)
            #     net_domain = np.asarray(ds["idomain"].values, dtype=np.int32)

            # else:

            raise RuntimeError(
                f"Partition mesh {net_file.name} does not contain "
                "a recognized global-cell/ownership metadata pair. "
                "Expected either "
                "'mesh2d_netelem_globalnr' + "
                "'mesh2d_netelem_domain' or "
                "'iglobal_s' + 'idomain'."
            )

        # return net_globalnr, net_domain
    

    def map_partition_ownership(self, net_globalnr, net_domain, net_file):
        """Map partition ownership metadata into DFM BMI-local order."""

        if len(net_globalnr) != self.n_cells:
            raise RuntimeError(
                f"Rank {self.rank}: partition NetCDF contains "
                f"{len(net_globalnr)} cells but ndxi={self.n_cells}"
            )

        # Use searchsorted method to avoid loop and save time for large meshes
        sort_idx = np.argsort(net_globalnr)
        sorted_globalnr = net_globalnr[sort_idx]
        sorted_domain = net_domain[sort_idx]

        pos = np.searchsorted(sorted_globalnr, self.partition_globalnr)
        pos = np.clip(pos, 0, len(sorted_globalnr) - 1)
        found = sorted_globalnr[pos] == self.partition_globalnr

        if not found.all():
            missing = self.partition_globalnr[~found][0]

        # owner_lookup = {
        #     int(gid): int(owner)
        #     for gid, owner
        #     in zip(net_globalnr, net_domain)
        # }

        # try:
        #     assert self.partition_globalnr is not None  # for Pylance ...
        #     partition_domain = np.asarray(
        #         [owner_lookup[int(gid)] for gid in self.partition_globalnr],
        #         dtype=np.int32,
        #     )
        # except KeyError as exc:

            raise RuntimeError(
                #f"Rank {self.rank}: BMI global cell {exc.args[0]} "
                f"Rank {self.rank}: BMI global cell {missing} "
                f"not found in local partition mesh {net_file.name}"
            ) # from exc

        partition_domain = sorted_domain[pos].astype(np.int32)
        partition_owned = partition_domain == self.rank
        return partition_domain, partition_owned
    

    def gather_partition_mappings(self):
        """Gather rank-local global-cell and ownership mappings on rank 0."""

        local_mapping = (self.partition_globalnr.copy(), self.partition_owned.copy())

        partition_maps = self.comm.gather(local_mapping, root=0)

        if self.rank == 0:
            r.report(
                f"DYCOVE DFM: collected partition mappings "
                f"for {len(partition_maps)} ranks"
            )

        return partition_maps
