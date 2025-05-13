"""
MolCalculator package - Calculate molecular descriptors for macrocycles
"""

# Import all descriptor groups
from .GroupA import GroupA
from .GroupB import GroupB
from .GroupC import GroupC
from .GroupD import GroupD
from .GroupE import GroupE
from .GroupF import GroupF
from .GroupG import GroupG
from .GroupH import GroupH
from .GroupI import GroupI
from .scaffold import ScaffoldAnalyzer 


# Import main calculator
from .calculator import MolCalculator

# Export classes
__all__ = [
    'MolCalculator',
    'GroupA',
    'GroupB',
    'GroupC',
    'GroupD',
    'GroupE',
    'GroupF',
    'GroupG',
    'GroupH',
    'GroupI',
    'ScaffoldAnalyzer',

]