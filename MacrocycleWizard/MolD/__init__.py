"""MacrocycleWizard/MolD/__init__.py"""


from . import base
from . import basic
from . import general
from . import specific

# Import Basic Group
from .basic.GroupA import GroupA

# Import Specific Groups
from .specific.GroupB import GroupB
from .specific.GroupC import GroupC
from .specific.GroupD import GroupD
from .specific.GroupE import GroupE
from .specific.GroupF import GroupF
from .specific.GroupG import GroupG

# Import General Groups
from .general.GroupH import GroupH
from .general.GroupI import GroupI
from .general.GroupJ import GroupJ
from .general.GroupK import GroupK
# from .general.GroupL import GroupL  # Uncomment when GroupL is ready

# Create aliases for Basic Group
BasicMolD = GroupA

# Create aliases for Specific Groups
RingStrct = GroupB
RingHetero = GroupC
FragStrct = GroupD
FragHetro = GroupE
RingInter = GroupF
RingTopoConn = GroupG

# Create aliases for General Groups
OverallStrct = GroupH
OverallHetero = GroupI
FunctionalGroup = GroupJ
TopoConn = GroupK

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
    # 'GroupL'  # Uncomment when ready
]