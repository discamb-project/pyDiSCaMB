import numpy as np
import pytest
from cctbx.array_family import flex

from pydiscamb import DiscambWrapper, FCalcMethod
from pydiscamb.cctbx_interface import refresh_taam_calculators
from pydiscamb.discamb_wrapper import DiscambWrapperCached


def _f_calc(cls, xrs, frozen):
    w = cls(xrs, FCalcMethod.TAAM, frozen_lcs=frozen)
    w.set_d_min(1.5)
    return np.array(w.f_calc())


def _rotated(xrs, degrees):
    a = np.radians(degrees)
    r = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    sites = np.array(xrs.sites_cart())
    center = sites.mean(axis=0)
    out = xrs.deep_copy_scatterers()
    out.set_sites_cart(flex.vec3_double((sites - center) @ r.T + center))
    return out


@pytest.mark.parametrize("frozen", [True, False])
def test_refresh(tyrosine, frozen):
    refresh_taam_calculators()
    _f_calc(DiscambWrapperCached, tyrosine, frozen)
    moved = _rotated(tyrosine, 60)
    expected = _f_calc(DiscambWrapper, moved, frozen)

    # The cached calculator keeps a frozen local coordinate system ...
    before = _f_calc(DiscambWrapperCached, moved, frozen)
    assert np.allclose(before, expected, rtol=1e-6) is not frozen

    # ... until it is refreshed
    refresh_taam_calculators()
    after = _f_calc(DiscambWrapperCached, moved, frozen)
    assert np.allclose(after, expected, rtol=1e-10)
