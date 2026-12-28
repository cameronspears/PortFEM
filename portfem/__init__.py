"""portfem: finite-element tuning of loudspeaker ports, flares and end corrections included."""
from .ports import Port, Box, Cabinet, tune, length_for, geometry, profile
from .fem import Model, mesh_of, size_field, RHO, C
from .validate import tube_case, validate

__version__ = '0.2.0'
