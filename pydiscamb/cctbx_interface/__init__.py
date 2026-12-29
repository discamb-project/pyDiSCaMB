from pydiscamb.cctbx_interface.from_scatterers import from_scatterers_taam
from pydiscamb.cctbx_interface.gradients import gradients_taam
from pydiscamb.cctbx_interface.phil_scope import pydiscamb_master_params
from pydiscamb.discamb_wrapper import DiscambWrapperCached


def refresh_taam_calculators():
    """
    Make the next TAAM calculation assign atom types and local coordinate
    systems again, from the coordinates it is given.

    Call it between minimizations, never during one: the target function would
    change under the minimizer.
    """
    DiscambWrapperCached.clear_cache()


__all__ = [
    "gradients_taam",
    "from_scatterers_taam",
    "pydiscamb_master_params",
    "refresh_taam_calculators",
]
