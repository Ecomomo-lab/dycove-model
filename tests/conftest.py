from pytest import fixture


@fixture(scope="session")
def fl_dr():
    from dycove.constants import FL_DR
    return FL_DR

@fixture(scope="session")
def min_fraction():
    from dycove.constants import MIN_FRACTION
    return MIN_FRACTION

@fixture(scope="session")
def init_frac_mort():
    from dycove.constants import INIT_FRAC_MORT
    return INIT_FRAC_MORT