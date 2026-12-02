"""MacrocycleWizard/MolD/__init__.py"""
from importlib import import_module

_SUBMODULES = {'base', 'basic', 'general', 'specific'}

_LAZY_EXPORTS = {
    # Basic Group
    'GroupA': ('.basic.GroupA', 'GroupA'),
    'BasicMolD': ('.basic.GroupA', 'GroupA'),

    # Specific Groups
    'GroupB': ('.specific.GroupB', 'GroupB'),
    'RingStrct': ('.specific.GroupB', 'GroupB'),
    'GroupC': ('.specific.GroupC', 'GroupC'),
    'RingHetero': ('.specific.GroupC', 'GroupC'),
    'GroupD': ('.specific.GroupD', 'GroupD'),
    'FragStrct': ('.specific.GroupD', 'GroupD'),
    'GroupE': ('.specific.GroupE', 'GroupE'),
    'FragHetro': ('.specific.GroupE', 'GroupE'),
    'GroupF': ('.specific.GroupF', 'GroupF'),
    'RingInter': ('.specific.GroupF', 'GroupF'),
    'GroupG': ('.specific.GroupG', 'GroupG'),
    'RingTopoConn': ('.specific.GroupG', 'GroupG'),

    # General Groups
    'GroupH': ('.general.GroupH', 'GroupH'),
    'OverallStrct': ('.general.GroupH', 'GroupH'),
    'GroupI': ('.general.GroupI', 'GroupI'),
    'OverallHetero': ('.general.GroupI', 'GroupI'),
    'GroupJ': ('.general.GroupJ', 'GroupJ'),
    'FunctionalGroup': ('.general.GroupJ', 'GroupJ'),
    'GroupK': ('.general.GroupK', 'GroupK'),
    'TopoConn': ('.general.GroupK', 'GroupK'),
}

__all__ = [
    # Base modules
    'base', 'basic', 'general', 'specific',

    # Basic Group
    'GroupA', 'BasicMolD',

    # Specific Groups
    'GroupB', 'RingStrct',
    'GroupC', 'RingHetero',
    'GroupD', 'FragStrct',
    'GroupE', 'FragHetro',
    'GroupF', 'RingInter',
    'GroupG', 'RingTopoConn',

    # General Groups
    'GroupH', 'OverallStrct',
    'GroupI', 'OverallHetero',
    'GroupJ', 'FunctionalGroup',
    'GroupK', 'TopoConn',
]


def __getattr__(name):
    if name in _SUBMODULES:
        return import_module(f'.{name}', __name__)
    if name in _LAZY_EXPORTS:
        module_path, attr_name = _LAZY_EXPORTS[name]
        return getattr(import_module(module_path, __name__), attr_name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
