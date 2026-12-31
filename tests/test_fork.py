import os
import signal
import time

import pytest
from cctbx.array_family import flex
from cctbx.development import random_structure as cctbx_random_structure
from cctbx.sgtbx import space_group_info

from pydiscamb import DiscambWrapper, FCalcMethod


@pytest.fixture
def xrs():
    out = cctbx_random_structure.xray_structure(
        space_group_info=space_group_info("P1"), elements=["C", "N", "O"] * 10
    )
    out.scattering_type_registry(table="wk1995")
    return out


def _f_calc(xrs, n_cores):
    return DiscambWrapper(xrs, FCalcMethod.TAAM, n_cores=n_cores).f_calc(2.0)


@pytest.mark.skipif(not hasattr(os, "fork"), reason="needs fork")
@pytest.mark.parametrize("n_parent", [1, 2])
@pytest.mark.parametrize("n_child", [1, 2])
def test_calculation_after_fork(xrs, n_parent, n_child):
    expected = _f_calc(xrs, n_parent)
    pid = os.fork()
    if pid == 0:
        status = 1
        try:
            f = _f_calc(xrs, n_child)
            status = 0 if flex.max(flex.abs(f - expected)) < 1e-9 else 2
        finally:
            os._exit(status)
    deadline = time.time() + 60
    while time.time() < deadline:
        done, status = os.waitpid(pid, os.WNOHANG)
        if done:
            assert os.waitstatus_to_exitcode(status) == 0
            return
        time.sleep(0.1)
    os.kill(pid, signal.SIGKILL)
    os.waitpid(pid, 0)
    pytest.fail("forked process hangs in its calculation")
