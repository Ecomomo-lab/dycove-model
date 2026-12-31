import json
import numpy as np
import shutil

from scenario_params import BEDLEVEL, WL_SERIES, SPECIES, MORT_KEY_FLAGS


def make_run_dir(tmp_path_factory, shared_path, mortality=False, stemdens=None, col_ets=None):
    d = tmp_path_factory.mktemp("run_mort" if mortality else "run_nomort")
    load_update_write_species(d, shared_path, mortality, stemdens, col_ets)
    stage_bndy_file(d, shared_path)
    return d


def load_update_write_species(work_path,
                              shared_path,
                              mortality: bool, 
                              stemdens: float | int | None = None,
                              col_ets: tuple[int, int] | None = None
                              ):
    """
    Load species JSON files from saved location, modify them if necessary, then write them
    back to the temp pytest working directory.
    """
    for name in SPECIES:
        spec_attr = json.loads((shared_path / f"{name}.json").read_text())
        if col_ets is not None:
            spec_attr["start_col_ets"], spec_attr["end_col_ets"] = col_ets  # override start/end col ETS
        for ls in spec_attr["life_stage_attr"]:  # should only be one life stage
            if not mortality:
                ls.update({k: 0 for k in MORT_KEY_FLAGS})  # deactivate mortality
            if stemdens is not None:
                ls["stemdens"] = stemdens  # override density
        (work_path / f"{name}.json").write_text(json.dumps(spec_attr, indent=2))


def stage_bndy_file(work_path, shared_path):
    shutil.copy(shared_path / "bottom_row_bndy.csv", work_path)

    
def build_vegetation_obj(run_dir, seed_poly_file=None):
    from dycove import VegetationSpecies, MultipleVegetationSpecies

    sp_list = []
    for n in SPECIES:
        sp = VegetationSpecies(run_dir / f"{n}.json", seed_polygon_csv=seed_poly_file)
        sp_list.append(sp)

    return MultipleVegetationSpecies(sp_list)


def cell_to_column(model):
    """ 
    Map each cell to its design column via bed elevation, independent of grid ordering,
    and crucially, independent of model (DFM or ANUGA). 
    """
    bed = model.hydrostats.bedlevel_0
    col = np.abs(bed[:, None] - BEDLEVEL[None, :]).argmin(axis=1)
    np.testing.assert_allclose(bed, BEDLEVEL[col], atol=1e-3)  # every cell sits on a design elevation
    return col


def assert_column(model, name, attr, col_idx, expected_arr, centers_only=False, atol=1e-6):
    """ Both cells in a column must match the expected values """
    col = cell_to_column(model)
    attr_exp, _ = species_frac_attr(model, name, attr)
    selected_cells = col == col_idx
    if centers_only:
        selected_cells &= design_cells(model)  # only use center cells within selected column
    modeled_arr = attr_exp[selected_cells]
    assert modeled_arr.size > 0
    np.testing.assert_allclose(modeled_arr, expected_arr, atol=atol,
                               err_msg=f"{name} {attr}, column {col_idx}")


def species_frac_attr(model, name, attr="fraction"):
    """ Cohort fractional attribute expanded to the full grid """
    species = next(sp for sp in model.engine.veg.species_list if sp.name == name)
    assert len(species.cohorts) == 1
    c = species.cohorts[0]
    attr_exp = np.zeros(model.hydrostats.n_cells)
    attr_exp[c.cell_idx] = getattr(c, attr)
    return attr_exp, c


def expected_depths():
    """ Min/max sampled depth per design column, from the boundary series """
    sampled_wls = WL_SERIES[1:]  # first sample is taken after one hydro step
    return (np.maximum(sampled_wls.min() - BEDLEVEL, 0.0),
            np.maximum(sampled_wls.max() - BEDLEVEL, 0.0))


def idealized_flood_frac(bedlevel, fl_dr):
    """ Flooded fraction (of hydro subs steps) computed directly from the WL boundary series """
    sampled_wls = WL_SERIES[1:]  # skip first WL because first sampling occurs after one hydro step
    return (sampled_wls[None, :] - bedlevel[:, None] >= fl_dr).mean(axis=1)


def bed_to_column(bedlevel):
    col = np.abs(bedlevel[:, None] - BEDLEVEL[None, :]).argmin(axis=1)
    np.testing.assert_allclose(bedlevel, BEDLEVEL[col], atol=1e-3)
    return col


def design_cells(model, atol=1e-6):
    """ Cells with x at column-center: every cell on DFM, top/bottom triangles of each rectangle on ANUGA only """
    x = model.engine.get_cell_xy_coords()[:, 0]
    col = cell_to_column(model)
    col_center = np.array([x[col == i].mean() for i in range(len(BEDLEVEL))])
    return np.isclose(x, col_center[col], atol=atol, rtol=0)