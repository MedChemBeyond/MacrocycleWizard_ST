"""Basic descriptors module."""
from importlib import import_module

__all__ = ['GroupA']


def __getattr__(name):
    if name == 'GroupA':
        return import_module('.GroupA', __name__).GroupA
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
