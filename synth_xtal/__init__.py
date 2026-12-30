from .observations import simulate_observations
from .simulator import calculate_structure_factors, place_in_unit_cell, simulate_diffraction

try:
    from ._version import version as __version__
except ImportError:
    __version__ = "unknown"

__all__ = [
    "__version__",
    "calculate_structure_factors",
    "place_in_unit_cell",
    "simulate_diffraction",
    "simulate_observations",
]
