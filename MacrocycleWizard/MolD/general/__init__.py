"""General descriptors module."""
from importlib import import_module

__all__ = ['GroupH', 'GroupI', 'GroupJ', 'GroupK']


def __getattr__(name):
    if name in __all__:
        return getattr(import_module(f'.{name}', __name__), name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
