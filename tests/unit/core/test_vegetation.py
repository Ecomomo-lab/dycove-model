import pytest
from unittest.mock import MagicMock, patch
from types import SimpleNamespace
import numpy as np

from dycove.sim.vegetation import VegetationSpecies


# Dummy for required colonization argument
CELL_XY = np.zeros((2, 2))
# Unit square with list of vertices, as if read from a CSV
CSV_BOX = np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]])
# Cell centers: 0 and 2 inside the square, 1 and 3 outside
CELL_XY_FOR_POLY = np.array([[1.0, 1.0], [3.0, 1.0], [0.5, 1.5], [1.0, 3.0]])

# ------------------------------------------------------------ #
# tests for colonization
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestColonization:

    @staticmethod
    def mock_attrs():
        attrs = MagicMock()
        attrs.fraction_0    = 0.5
        attrs.start_col_ets = 2
        attrs.end_col_ets   = 4
        attrs.stemdens      = [100]  # list because life stage attribute
        attrs.stemdiam_0    = 0.01
        attrs.stemht_0      = 0.5
        attrs.rootlength_0  = 0.5
        attrs.col_method    = 1
        return attrs


    @staticmethod
    def make_veg(name="speciesA", seed_poly_coords=None):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = TestColonization.mock_attrs()
        veg.cohorts = []
        veg.name = name
        veg.cohort_id = 0
        veg.seed_poly_coords = seed_poly_coords
        veg.seed_poly_mask = None
        veg.seed_frac = 1.0
        veg.seed_method = "deterministic"
        return veg


    @staticmethod
    def make_veg_for_poly(monkeypatch, seed_poly_coords, n_cells=4):
        veg = TestColonization.make_veg(seed_poly_coords=seed_poly_coords)

        # Every cell is a candidate and every cell is seeded, so only the polygon will filter
        monkeypatch.setattr(veg, "find_wetdry_idx", lambda dry, fld: np.arange(n_cells))
        monkeypatch.setattr(veg, "create_seed_fraction_mask", lambda n: np.ones(n, dtype=bool))

        captured = {}
        def fake_compute(existing, inds, n):
            captured["inds"] = np.asarray(inds).copy()
            return np.empty(0, dtype=int), np.empty(0, dtype=float)
        monkeypatch.setattr(veg, "compute_new_fraction", fake_compute)
        return veg, captured

    
    def test_colonization_outside_ets_window(self, fl_dr):
        veg = self.make_veg()

        veg.colonization(ets=1,  # just before window
                         min_depths=np.zeros(5),
                         max_depths=np.ones(5),
                         fl_dr=fl_dr,
                         cell_xy=CELL_XY,
                         )
        veg.colonization(ets=4,  # just after window
                         min_depths=np.zeros(5),
                         max_depths=np.ones(5),
                         fl_dr=fl_dr,
                         cell_xy=CELL_XY,
                         )
        
        assert len(veg.cohorts) == 0


    def test_colonization_inside_ets_window(self, fl_dr):
        veg = self.make_veg()

        veg.colonization(ets=2,  # inside window
                         min_depths=np.zeros(5),
                         max_depths=np.ones(5),
                         fl_dr=fl_dr,
                         cell_xy=CELL_XY,
                         )
        veg.colonization(ets=3,  # inside window
                         min_depths=np.zeros(5),
                         max_depths=np.ones(5),
                         fl_dr=fl_dr,
                         cell_xy=CELL_XY,
                         )
        
        assert len(veg.cohorts) == 2


    def test_colonization_mask_logic(self, monkeypatch, fl_dr):
        veg = self.make_veg()

        min_depths = np.array([0.0, 0.2, 0.0])
        max_depths = np.array([0.2, 0.2, 0.1])

        monkeypatch.setattr(veg,
                            "find_wetdry_idx",
                            lambda dry, fld: np.array([0, 2])
                            )
        monkeypatch.setattr(veg,
                            "create_seed_fraction_mask",
                            lambda n: np.array([True, True, False])
                            )

        captured = {}
        def fake_compute(existing, inds, n_cells):
            captured["inds"] = inds.copy()
            captured["n_cells"] = n_cells
            return np.empty(0, dtype=int), np.empty(0, dtype=float)

        monkeypatch.setattr(veg, "compute_new_fraction", fake_compute)

        veg.colonization(ets=2, min_depths=min_depths, max_depths=max_depths, 
                         fl_dr=fl_dr, cell_xy=CELL_XY)

        # Only index 0 satisfies dry & flood & seed (see monkeypatches above)
        np.testing.assert_array_equal(captured["inds"], np.array([0]))
        assert captured["n_cells"] == 3


    def test_seed_polygon_restricts_candidates(self, monkeypatch, fl_dr):
        veg, captured = self.make_veg_for_poly(monkeypatch, CSV_BOX)

        veg.colonization(ets=2, min_depths=np.zeros(4), max_depths=np.ones(4),
                         fl_dr=fl_dr, cell_xy=CELL_XY_FOR_POLY)
        
        np.testing.assert_array_equal(captured["inds"], [0, 2])


    def test_seed_polygon_intersects_with_other_filters(self, monkeypatch, fl_dr):
        veg, captured = self.make_veg_for_poly(monkeypatch, CSV_BOX)

        monkeypatch.setattr(veg, "find_wetdry_idx", lambda dry, fld: np.array([0, 1, 3]))   # drops cell 2
        monkeypatch.setattr(veg, "create_seed_fraction_mask", lambda n: np.array([True, True, True, False]))  # drops cell 3
        
        veg.colonization(ets=2, min_depths=np.zeros(4), max_depths=np.ones(4),
                         fl_dr=fl_dr, cell_xy=CELL_XY_FOR_POLY)
        
        # Inds remaining after first two filters: 0, 1. The csv polygon then drops ind 1 (outside).
        np.testing.assert_array_equal(captured["inds"], [0])


    def test_colonization_creates_new_cohort(self, monkeypatch, fl_dr):
        veg = self.make_veg()

        min_depths = np.array([0.0, 0.2, 0.0])
        max_depths = np.array([0.2, 0.2, 0.1])

        monkeypatch.setattr(veg,
                            "find_wetdry_idx",
                            lambda dry, fld: np.array([0])
                            )
        monkeypatch.setattr(veg,
                            "create_seed_fraction_mask",
                            lambda n: np.ones(n, dtype=bool)
                            )
        monkeypatch.setattr(veg,
                            "compute_new_fraction",
                            lambda existing, inds, n_cells: (np.array([0]), np.array([0.5]))
                            )

        veg.colonization(ets=2,
                         min_depths=min_depths,
                         max_depths=max_depths,
                         fl_dr=fl_dr,
                         cell_xy=CELL_XY,
                         )

        assert len(veg.cohorts) == 1
        c = veg.cohorts[0]

        assert c.name == "speciesA"
        np.testing.assert_array_equal(c.cell_idx, [0])  # cell 0 colonized
        np.testing.assert_allclose(c.fraction, [0.5])   # this is cell 0's fraction
        assert c.density == 100
        assert c.lifestage == 1
        assert veg.cohort_id == 1


    def test_colonization_uses_combined_cohorts(self, monkeypatch, fl_dr):
        veg = self.make_veg()

        veg.cohorts = ["speciesA_obj"]

        combined_cohorts = ["speciesA_obj", "speciesB_obj"]

        def fake_compute(existing, inds, n_cells):
            assert existing is combined_cohorts
            return np.zeros(3)

        monkeypatch.setattr(veg,
                            "find_wetdry_idx",
                            lambda dry, fld: np.array([0])
                            )
        monkeypatch.setattr(veg, "compute_new_fraction", fake_compute)
        monkeypatch.setattr(veg, "create_seed_fraction_mask", lambda n: np.ones(n))

        veg.colonization(ets=1,
                         min_depths=np.zeros(3),
                         max_depths=np.ones(3),
                         fl_dr=fl_dr,
                         cell_xy=CELL_XY,
                         combined_cohorts=combined_cohorts,
                         )


# ------------------------------------------------------------ #
# tests for find_wetdry_idx
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestFindWetDryIndex:

    @staticmethod
    def mock_attrs(col_method):
        attrs = MagicMock()
        attrs.col_method = col_method
        return attrs
    

    def test_find_wetdry_idx_method1_wet_and_dry(self):
        """ Method 1 returns indices where both dry and flooded conditions occurred. """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs(col_method=1)

        dry = np.array([True, False, True, False])
        fld = np.array([True, True, False, False])

        result = veg.find_wetdry_idx(dry, fld)

        np.testing.assert_array_equal(result, np.array([0]))


    def test_find_wetdry_idx_method2_flooded(self):
        """ Method 2 returns indices where flooded conditions occurred. """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs(col_method=2)

        dry = np.array([True, False, True, False])
        fld = np.array([True, True, False, False])

        result = veg.find_wetdry_idx(dry, fld)

        np.testing.assert_array_equal(result, np.array([0, 1]))


    def test_find_wetdry_idx_method3_dry(self):
        """ Method 3 returns indices where dry conditions occurred. """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs(col_method=3)

        dry = np.array([True, False, True, False])
        fld = np.array([True, True, False, False])

        result = veg.find_wetdry_idx(dry, fld)

        np.testing.assert_array_equal(result, np.array([0, 2]))


    def test_find_wetdry_idx_method4_all_cells(self):
        """ Method 4 returns all cell indices regardless of conditions. """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs(col_method=4)

        dry = np.array([True, False, True, False])
        fld = np.array([True, True, False, False])

        result = veg.find_wetdry_idx(dry, fld)

        np.testing.assert_array_equal(result, np.array([0, 1, 2, 3]))


    def test_find_wetdry_idx_no_qualifying_cells(self):
        """ Returns an empty array when no cells meet the colonization condition. """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs(col_method=1)  # strictest condition

        dry = np.array([False, False, False])
        fld = np.array([False, False, False])

        result = veg.find_wetdry_idx(dry, fld)

        assert len(result) == 0


# ------------------------------------------------------------ #
# tests for create_seed_fraction_mask
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestCreateSeedFractionMask:
    ARRAY_LEN = 10

    def test_seed_mask_deterministic(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.seed_method = "deterministic"
        veg.seed_frac = 0.3
        
        mask1 = veg.create_seed_fraction_mask(self.ARRAY_LEN)
        mask2 = veg.create_seed_fraction_mask(self.ARRAY_LEN)

        assert mask1.dtype == bool
        assert np.sum(mask1) == int(np.floor(0.3 * self.ARRAY_LEN))
        np.testing.assert_array_equal(mask1, mask2)


    def test_seed_mask_random(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.seed_method = "random"
        veg.seed_frac = 0.3
        
        mask = veg.create_seed_fraction_mask(self.ARRAY_LEN)

        assert mask.shape == (self.ARRAY_LEN,)
        assert mask.dtype == bool
        assert mask.sum() == int(np.floor(0.3 * self.ARRAY_LEN))


    def test_seed_mask_zero_fraction(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.seed_method = "random"
        veg.seed_frac = 0.0

        mask = veg.create_seed_fraction_mask(self.ARRAY_LEN)

        assert not mask.any()
        assert mask.sum() == 0


    def test_seed_mask_full_fraction(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.seed_method = "random"
        veg.seed_frac = 1.0

        mask = veg.create_seed_fraction_mask(self.ARRAY_LEN)

        assert mask.all()
        assert mask.sum() == self.ARRAY_LEN


# ------------------------------------------------------------ #
# tests for compute_new_fraction()
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestComputeNewFraction:

    @staticmethod
    def mock_attrs():
        attrs = MagicMock()
        attrs.fraction_0 = 0.5  # only need this one attribute
        return attrs
    

    @staticmethod
    def mock_cohort(cell_idx, frac):
        c = MagicMock()
        c.cell_idx = np.asarray(cell_idx, dtype=int)
        c.fraction = np.asarray(frac, dtype=float)
        return c
    
    
    def test_compute_new_fraction_no_existing_cohorts(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        n_cells = 4
        inds2colonize = np.array([0, 2])

        cell_idx, new_frac = veg.compute_new_fraction(existing_cohorts=[], 
                                                      inds2colonize=inds2colonize,
                                                      n_cells=n_cells
                                                      )

        np.testing.assert_array_equal(cell_idx, [0, 2])
        np.testing.assert_allclose(new_frac, [0.5, 0.5])   # fraction_0 in all candidate cells

    
    def test_compute_new_fraction_with_existing_cohorts(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        n_cells = 4
        inds2colonize = np.array([0, 1, 3])

        # Existing fractions sum to less than 1 everywhere
        existing_cohorts = [
            self.mock_cohort(cell_idx=[0, 1, 2, 3], frac=[0.2, 0.1, 0.3, 0.4]),
            self.mock_cohort(cell_idx=[0, 1, 2, 3], frac=[0.3, 0.2, 0.1, 0.1]),
        ]

        cell_idx, new_frac = veg.compute_new_fraction(existing_cohorts=existing_cohorts,
                                                      inds2colonize=inds2colonize,
                                                      n_cells=n_cells,
                                                      )

        # Space left: [0.5, 0.7, 0.6, 0.5]; capped at fraction_0 = 0.5, then restricted to candidates 0, 1, 3
        np.testing.assert_array_equal(cell_idx, inds2colonize.tolist())
        np.testing.assert_allclose(new_frac, [0.5, 0.5, 0.5])


    def test_compute_new_fraction_partial_space(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        n_cells = 3
        inds2colonize = np.array([0, 1])

        existing_cohorts = [self.mock_cohort(cell_idx=[0, 1], frac=[0.7, 0.2])]

        cell_idx, new_frac = veg.compute_new_fraction(existing_cohorts=existing_cohorts,
                                                      inds2colonize=inds2colonize,
                                                      n_cells=n_cells,
                                                      )

        # Cell 0: 1 - 0.7 = 0.3 (< 0.5, limited by space); cell 1: 1 - 0.2 = 0.8 (capped at 0.5)
        np.testing.assert_array_equal(cell_idx, [0, 1])
        np.testing.assert_allclose(new_frac, [0.3, 0.5])


    def test_compute_new_fraction_no_available_space(self):    
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        n_cells = 3
        inds2colonize = np.array([0, 1, 2])

        # Fractions sum to 1 everywhere
        existing_cohorts = [
            self.mock_cohort(cell_idx=[0, 1, 2], frac=[0.6, 0.5, 0.7]),
            self.mock_cohort(cell_idx=[0, 1, 2], frac=[0.4, 0.5, 0.3]),
        ]

        # Fractions sum to 1 everywhere
        existing_cohorts = [
            self.mock_cohort(cell_idx=[0, 1, 2], frac=[0.6, 0.5, 0.7]),
            self.mock_cohort(cell_idx=[0, 1, 2], frac=[0.4, 0.5, 0.3]),
        ]

        cell_idx, new_frac = veg.compute_new_fraction(existing_cohorts=existing_cohorts,
                                                      inds2colonize=inds2colonize,
                                                      n_cells=n_cells,
                                                      )

        # Fractions sum to 1 everywhere, so nothing colonizes
        assert cell_idx.size == 0
        assert new_frac.size == 0

# ------------------------------------------------------------ #
# tests for linear_mortality_func()
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestLinearMortalityFunc:

    def test_linear_mortality_mixed_values(self):
        stressor = np.array([0.0, 0.5, 0.75, 1.25, 1.5, 2.0])
        th_min = 0.5
        th_max = 1.5

        result = VegetationSpecies.linear_mortality_func(stressor, th_min, th_max)

        expected = np.array([0.0,   # below th_min
                            0.0,   # exactly th_min
                            0.25,  # linear region (1/4)
                            0.75,  # linear region (3/4)
                            1.0,   # exactly th_max
                            1.0,   # above th_max
                            ])

        assert np.allclose(result, expected)


    def test_linear_mortality_clipping(self):
        stressor = np.array([-10.0, 0.0, 10.0])
        th_min = 0.0
        th_max = 1.0

        result = VegetationSpecies.linear_mortality_func(stressor, th_min, th_max)

        assert np.all(result >= 0.0)
        assert np.all(result <= 1.0)


# ------------------------------------------------------------ #
# tests for mortality_hydrodynamic()
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestMortalityHydrodynamic:

    def test_mortality_hydro_all_disabled(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)

        veg.attrs = SimpleNamespace(nls=2,
                                    flood_no_mort=[0, 0],
                                    desic_no_mort=[0, 0],
                                    uproot_no_mort=[0, 0],
                                    )

        fld = np.array([0.1, 0.2])  # fraction of time flooded
        dry = np.array([0.9, 0.8])  # inverse of fld
        vel = np.array([0.5, 0.6])  # in m/s

        veg.mortality_hydrodynamic(fld, dry, vel)

        for n in range(veg.attrs.nls):
            assert np.all(veg.potential_mort_flood[n] == 0)
            assert np.all(veg.potential_mort_desic[n] == 0)
            assert np.all(veg.potential_mort_uproot[n] == 0)


    def test_mortality_hydro_calls_linear(self, monkeypatch):
        veg = VegetationSpecies.__new__(VegetationSpecies)

        veg.attrs = SimpleNamespace(nls=1,
                                    flood_no_mort=[0.3],
                                    flood_all_mort=[0.5],
                                    desic_no_mort=[0.8],
                                    desic_all_mort=[0.9],
                                    uproot_no_mort=[1.0],
                                    uproot_all_mort=[1.5],
                                    )

        fld = np.array([0.5])
        dry = np.array([0.5])
        vel = np.array([0.5])

        calls = []

        def fake_linear_func(stressor, th_min, th_max):
            calls.append((th_min, th_max))
            return stressor

        monkeypatch.setattr(veg, "linear_mortality_func", fake_linear_func)

        veg.mortality_hydrodynamic(fld, dry, vel)

        assert len(calls) == 3
        assigned_calls = [(0.3, 0.5), (0.8, 0.9), (1., 1.5)]  # (th_min, th_max) pairs
        assert all(call in assigned_calls for call in calls)


    def test_mortality_hydro_mixed_enable(self, monkeypatch):
        veg = VegetationSpecies.__new__(VegetationSpecies)

        veg.attrs = SimpleNamespace(nls=2,
                                    flood_no_mort=[0, 0.3],
                                    flood_all_mort=[1, 0.5],
                                    desic_no_mort=[0.8, 0],
                                    desic_all_mort=[0.9, 1],
                                    uproot_no_mort=[0, 1.0],
                                    uproot_all_mort=[1, 1.5],
                                    )

        arr = np.array([0.5])

        monkeypatch.setattr(veg, 
                            "linear_mortality_func",
                            lambda *args: np.array([0.7])
                            )

        veg.mortality_hydrodynamic(arr, arr, arr)

        # First life stage
        assert veg.potential_mort_flood[0][0] == 0
        assert veg.potential_mort_desic[0][0] == 0.7
        assert veg.potential_mort_uproot[0][0] == 0
        # Second life stage
        assert veg.potential_mort_flood[1][0] == 0.7
        assert veg.potential_mort_desic[1][0] == 0
        assert veg.potential_mort_uproot[1][0] == 0.7


    def test_mortality_hydro_array_length(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)

        veg.attrs = SimpleNamespace(nls=1,
                                    flood_no_mort=[0.3],
                                    flood_all_mort=[0.5],
                                    desic_no_mort=[0.8],
                                    desic_all_mort=[0.9],
                                    uproot_no_mort=[1.0],
                                    uproot_all_mort=[1.5],
                                    )

        arr = np.array([0.5, 0.5, 0.5, 0.5])

        veg.mortality_hydrodynamic(arr, arr, arr)

        outputs = [veg.potential_mort_flood,
                   veg.potential_mort_desic,
                   veg.potential_mort_uproot,
                   ]
        assert all(len(a) == 1 for a in outputs)  # b/c nls == 1
        assert all(len(a[0]) == len(arr) for a in outputs)  # array shapes must be 1D and match


# ------------------------------------------------------------ #
# tests for mortality_morphodynamic()
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestMortalityMorphodynamic:
    
    @staticmethod
    def mock_cohort():
        c = MagicMock()
        c.height     = 0.5
        c.rootlength = 0.5
        c.cell_idx   = np.array([0, 1, 2, 3])
        c.fraction   = np.array([0.2, 0.4, 0.6, 1.0])
        return c
    

    def test_mortality_morpho_disabled(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)

        veg.mor = 0  # disabled

        c = self.mock_cohort()
        veg.cohorts = [c]
        
        bedlevel_change = np.array([10, 10, 10, 10])

        veg.mortality_morphodynamic(bedlevel_change)

        assert np.all(c.potential_mort_burial == 0)
        assert np.all(c.potential_mort_scour == 0)


    def test_mortality_morpho_enabled(self):
        
        veg = VegetationSpecies.__new__(VegetationSpecies)

        veg.mor = 1  # enabled

        c = self.mock_cohort()
        veg.cohorts = [c]

        bedlevel_change = np.array([0.2, -0.3, 2, -2])  # positive is deposition --> burial

        veg.mortality_morphodynamic(bedlevel_change, burial_frac=1.0, scour_frac=1.0)

        expected_burial = np.where(bedlevel_change >= 0.5, 1, 0)
        assert np.allclose(c.potential_mort_burial, expected_burial)
        expected_scour = np.where(bedlevel_change <= -0.5, 1, 0)
        assert np.allclose(c.potential_mort_scour, expected_scour)


@pytest.mark.unit
class TestApplyMortality:

    @staticmethod
    def mock_attrs():
        attrs = MagicMock()
        attrs.fraction_0 = 0.5
        return attrs
    

    @staticmethod
    def mock_cohort(ls):
        c = MagicMock()
        c.cell_idx = np.array([0, 1])
        c.fraction = np.array([0.4, 0.6])
        c.lifestage = ls  # life stage numbering starts at 1, not 0
        c.potential_mort_burial = np.array([0.1, 0.1])
        c.potential_mort_scour  = np.array([0.1, 0.1])
        return c


    def veg_obj(self):
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()
        # three life stages, one array per life stage
        veg.potential_mort_flood = [np.array([0.1, 0.1]),
                                    np.array([0.2, 0.2]),
                                    np.array([1.0, 1.0]),
                                    ]
        veg.potential_mort_desic = [np.array([0.1, 0.1]),
                                    np.array([0.2, 0.2]),
                                    np.array([1.0, 1.0]),
                                    ]
        veg.potential_mort_uproot = [np.array([0.0, 0.0]),
                                     np.array([0.5, 0.5]),
                                     np.array([1.0, 1.0]),
                                     ]
        return veg
    

    def test_apply_mortality_lifestage_indexing(self):
        veg = self.veg_obj()
        c = self.mock_cohort(ls=2)
        veg.cohorts = [c]

        veg.apply_mortality()

        assert np.all(c.potential_mort_flood == veg.potential_mort_flood[1])
        assert np.all(c.potential_mort_desic == veg.potential_mort_desic[1])
        assert np.all(c.potential_mort_uproot == veg.potential_mort_uproot[1])


    def test_apply_mortality_multiplication_w_current_fraction(self):
        """ When INIT_FRAC_MORT=False, applied mortality uses current cohort fraction. """
        veg = self.veg_obj()
        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        expected_fld = c.fraction * veg.potential_mort_flood[0]
        expected_des = c.fraction * veg.potential_mort_desic[0]
        expected_upr = c.fraction * veg.potential_mort_uproot[0]
        expected_bur = c.fraction * c.potential_mort_burial
        expected_sco = c.fraction * c.potential_mort_scour

        with patch("dycove.sim.vegetation.INIT_FRAC_MORT", False):
            veg.apply_mortality()

        assert np.allclose(c.applied_mort_flood, expected_fld)
        assert np.allclose(c.applied_mort_desic, expected_des)
        assert np.allclose(c.applied_mort_uproot, expected_upr)
        assert np.allclose(c.applied_mort_burial, expected_bur)
        assert np.allclose(c.applied_mort_scour, expected_sco)


    def test_apply_mortality_multiplication_w_init_fraction(self):
        """ When INIT_FRAC_MORT=True, applied mortality uses initial fraction from attrs/JSON. """
        veg = self.veg_obj()
        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        expected_fld = veg.attrs.fraction_0 * veg.potential_mort_flood[0]
        expected_des = veg.attrs.fraction_0 * veg.potential_mort_desic[0]
        expected_upr = veg.attrs.fraction_0 * veg.potential_mort_uproot[0]
        expected_bur = veg.attrs.fraction_0 * c.potential_mort_burial
        expected_sco = veg.attrs.fraction_0 * c.potential_mort_scour

        with patch("dycove.sim.vegetation.INIT_FRAC_MORT", True):
            veg.apply_mortality()

        assert np.allclose(c.applied_mort_flood, expected_fld)
        assert np.allclose(c.applied_mort_desic, expected_des)
        assert np.allclose(c.applied_mort_uproot, expected_upr)
        assert np.allclose(c.applied_mort_burial, expected_bur)
        assert np.allclose(c.applied_mort_scour, expected_sco)


    def test_apply_mortality_total_additive(self):
        veg = self.veg_obj()
        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        expected_fld = veg.attrs.fraction_0 * veg.potential_mort_flood[0]
        expected_des = veg.attrs.fraction_0 * veg.potential_mort_desic[0]
        expected_upr = veg.attrs.fraction_0 * veg.potential_mort_uproot[0]
        expected_bur = veg.attrs.fraction_0 * c.potential_mort_burial
        expected_sco = veg.attrs.fraction_0 * c.potential_mort_scour

        with patch("dycove.sim.vegetation.INIT_FRAC_MORT", True):
            veg.apply_mortality()

        expected_total = expected_fld + expected_des + expected_upr + expected_bur + expected_sco
        assert np.allclose(c.applied_mort_total, expected_total)


    def test_apply_mortality_fully_removes(self):
        veg = self.veg_obj()
        c = self.mock_cohort(ls=3)  # 100% mortality for all hydrodynamic modes
        veg.cohorts = [c]
        c.potential_mort_burial = np.ones(2)
        c.potential_mort_scour = np.ones(2)

        veg.apply_mortality()
        assert np.all(c.fraction == 0)


    def test_apply_mortality_identity(self):
        veg = self.veg_obj()
        veg.potential_mort_flood = [np.zeros(2)]
        veg.potential_mort_desic = [np.zeros(2)]
        veg.potential_mort_uproot = [np.zeros(2)]

        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]
        c.potential_mort_burial = np.zeros(2)
        c.potential_mort_scour = np.zeros(2)

        before = c.fraction.copy()

        veg.apply_mortality()
        assert np.allclose(c.fraction, before)


    def test_apply_mortality_multiple_cohorts(self):
        veg = self.veg_obj()
        c1 = self.mock_cohort(ls=1)
        c2 = self.mock_cohort(ls=3)
        veg.cohorts = [c1, c2]

        #orig_fraction = c2.fraction.copy()
        with patch("dycove.sim.vegetation.INIT_FRAC_MORT", True):
            veg.apply_mortality()

        # No applied mortality
        assert np.all(c1.applied_mort_uproot == 0.0)
        # 100% applied mortality
        assert np.allclose(c2.applied_mort_uproot, veg.attrs.fraction_0)


# ------------------------------------------------------------ #
# tests for growth methods
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestGrowthMethods:

    @staticmethod
    def mock_attrs():
        attrs = MagicMock()
        attrs.start_growth_ets = 4
        attrs.end_growth_ets = 8
        attrs.winter_ets = 10
        attrs.stemht_max = [1.0, 2.5]
        attrs.stemht_winter_max = [0.1, 0.2]
        attrs.stemdiam_max = [0.01, 0.02]
        attrs.rootlength_max = [1.0, 1.5]
        attrs.ht_growth_rates = [0.1, 0.2]
        attrs.diam_growth_rates = [0.001, 0.002]
        attrs.root_growth_rates = [0.1, 0.2]
        return attrs


    @staticmethod
    def mock_cohort(ls):
        c = MagicMock()
        c.lifestage  = ls  # life stage numbering starts at 1, not 0
        c.height     = 0.5
        c.diameter   = 0.005
        c.rootlength = 0.5
        return c
    

    def test_ets_at_start_growth_no_change(self):
        """ ets == start_growth_ets: loop does not run, height unchanged """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        veg.stemheight_growth(ets=4)
        veg.stemdiam_growth(ets=4)
        veg.root_growth(ets=4)

        assert c.height == 0.5
        assert c.diameter == 0.005
        assert c.rootlength == 0.5


    def test_ets_one_above_start_growth_triggers_growth(self):
        """ ets == start_growth_ets + 1: first ets where growth runs """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        veg.stemheight_growth(ets=5)
        veg.stemdiam_growth(ets=5)
        veg.root_growth(ets=5)

        assert c.height == pytest.approx(0.6)
        assert c.diameter == pytest.approx(0.006)
        assert c.rootlength == pytest.approx(0.6)


    def test_ets_at_end_growth_still_grows(self):
        """ ets == end_growth_ets: growth branch is inclusive, height should increase """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        veg.stemheight_growth(ets=8)
        veg.stemdiam_growth(ets=8)
        veg.root_growth(ets=8)

        assert c.height == pytest.approx(0.6)
        assert c.diameter == pytest.approx(0.006)
        assert c.rootlength == pytest.approx(0.6)


    def test_ets_after_end_growth_no_change(self):
        """ ets between end_growth_ets and winter_ets: neither branch fires, height unchanged """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        veg.stemheight_growth(ets=9)
        veg.stemdiam_growth(ets=9)
        veg.root_growth(ets=9)

        assert c.height == 0.5
        assert c.diameter == 0.005
        assert c.rootlength == 0.5


    def test_growth_at_max_no_change(self):
        """Height == stemht_max: growth is blocked by the < check."""
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1)
        c.height = 1.0
        c.diameter = 0.01
        c.rootlength = 1.0
        veg.cohorts = [c]

        veg.stemheight_growth(ets=6)
        veg.stemdiam_growth(ets=6)
        veg.root_growth(ets=6)

        assert c.height == 1.0
        assert c.diameter == 0.01
        assert c.rootlength == 1.0


    def test_growth_above_max_no_change(self):
        """
        Height > stemht_max: growth is blocked, height stays the same.
        Theoretically should not occur, but this is handled by VegetationAttributes.
        """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1)
        c.height = 2.0
        c.diameter = 0.1
        c.rootlength = 2.0
        veg.cohorts = [c]

        veg.stemheight_growth(ets=6)
        veg.stemdiam_growth(ets=6)
        veg.root_growth(ets=6)

        assert c.height == pytest.approx(2.0)
        assert c.diameter == pytest.approx(0.1)
        assert c.rootlength == pytest.approx(2.0)


    def test_winter_ets_above_max_reduced(self):
        """ Height > stemht_winter_max: height drops to winter max """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        veg.stemheight_growth(ets=10)

        assert c.height == pytest.approx(0.1)


    def test_winter_ets_remains_constant(self):
        """ Diameter/Rootlength: remains constant """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1)
        veg.cohorts = [c]

        veg.stemdiam_growth(ets=10)
        veg.root_growth(ets=10)

        assert c.diameter == pytest.approx(0.005)
        assert c.rootlength == pytest.approx(0.5)


    def test_multiple_cohorts_each_use_own_lifestage_index(self):
        """ Two cohorts with different lifestages each grow by their own rate """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c1 = self.mock_cohort(ls=1)
        c2 = self.mock_cohort(ls=2)
        veg.cohorts = [c1, c2]

        veg.stemheight_growth(ets=6)
        veg.stemdiam_growth(ets=6)
        veg.root_growth(ets=6)

        assert c1.height == pytest.approx(0.6)  # grew by 0.1
        assert c2.height == pytest.approx(0.7)  # grew by 0.2
        assert c1.diameter == pytest.approx(0.006)
        assert c2.diameter == pytest.approx(0.007)
        assert c1.rootlength == pytest.approx(0.6)
        assert c2.rootlength == pytest.approx(0.7)


    def test_empty_cohorts_no_error(self):
        """ Empty cohorts list: method completes without error """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        veg.cohorts = []

        veg.stemheight_growth(ets=6)  # should not raise


@pytest.mark.unit
def test_update_n_cohort_ets():
    veg = VegetationSpecies.__new__(VegetationSpecies)
    c = MagicMock()
    c.n_ets = 1
    veg.cohorts = [c]

    n_ets = veg.cohorts[0].n_ets
    veg.update_n_cohort_ets()

    assert veg.cohorts[0].n_ets == n_ets + 1


# ------------------------------------------------------------ #
# tests for ets/lifestage update methods
# ------------------------------------------------------------ #

@pytest.mark.unit
class TestUpdateLifestageAndStemdensity:

    @staticmethod
    def mock_attrs():
        attrs = MagicMock()
        attrs.nls = 3
        attrs.years_max = [2, 3, 4]  # max years per lifestage
        attrs.stemdens = [500, 300, 100]  # density per lifestage
        return attrs

    @staticmethod
    def mock_cohort(ls, ls_year):
        c = MagicMock()
        c.lifestage = ls
        c.lifestage_year = ls_year
        c.density = 500
        return c


    def test_mid_lifestage_year_increments(self):
        """ cohort not at years_max: lifestage_year increments, nothing else changes """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1, ls_year=1)
        veg.cohorts = [c]

        veg.update_lifestage_and_stemdensity()

        assert c.lifestage == 1
        assert c.lifestage_year == 2
        assert c.density == 500


    def test_end_of_lifestage_advances_and_resets(self):
        """ cohort at years_max but not final lifestage: lifestage advances, year resets to 1 """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c = self.mock_cohort(ls=1, ls_year=2)  # years_max[0] == 2
        veg.cohorts = [c]

        veg.update_lifestage_and_stemdensity()

        assert c.lifestage == 2
        assert c.lifestage_year == 1
        assert c.density == 300


    def test_end_of_final_lifestage_removes_cohort(self):
        """ cohort at final lifestage and years_max: remove_old_cohorts is called with its index """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()
        c = self.mock_cohort(ls=3, ls_year=4)  # nls=3, years_max[2]==4
        veg.cohorts = [c]

        veg.update_lifestage_and_stemdensity()

        assert veg.cohorts == []


    def test_mixed_cohorts_each_handled_independently(self):
        """ One cohort mid-lifestage, one advancing, one expiring: all handled correctly """
        veg = VegetationSpecies.__new__(VegetationSpecies)
        veg.attrs = self.mock_attrs()

        c_mid      = self.mock_cohort(ls=1, ls_year=1)  # will increment year
        c_advance  = self.mock_cohort(ls=1, ls_year=2)  # will advance lifestage
        c_expire   = self.mock_cohort(ls=3, ls_year=4)  # will be removed
        veg.cohorts = [c_mid, c_advance, c_expire]


        veg.update_lifestage_and_stemdensity()

        assert veg.cohorts == [c_mid, c_advance]
        assert c_mid.lifestage_year == 2         # incremented
        assert c_advance.lifestage == 2          # advanced
        assert c_advance.lifestage_year == 1     # reset
