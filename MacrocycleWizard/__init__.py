"""MacrocycleWizard/__init__.py"""

__version__ = "0.1.0"

from .MolD.base import MacrocycleCalculator

# Import all groups
from .MolD.basic.GroupA import GroupA
from .MolD.specific.GroupB import GroupB
from .MolD.specific.GroupC import GroupC
from .MolD.specific.GroupD import GroupD
from .MolD.specific.GroupE import GroupE
from .MolD.specific.GroupF import GroupF
from .MolD.specific.GroupG import GroupG
from .MolD.general.GroupH import GroupH
from .MolD.general.GroupI import GroupI
from .MolD.general.GroupJ import GroupJ
from .MolD.general.GroupK import GroupK
from .Onion.Onion import OnionAnalyzer
from .CreateFig.FigGenerator import MoleculeVisualizer

class MacrocycleWizard:
    """Main interface class for managing all descriptor calculations"""
    
    def __init__(self, smiles_list):
        """
        Initialize MacrocycleWizard
        
        Parameters:
        -----------
        smiles_list : list
            List of SMILES strings
        """
        self.smiles_list = smiles_list
        
        # Initialize all groups as None (lazy loading)
        self._groupa = None
        self._groupb = None
        self._groupc = None
        self._groupd = None
        self._groupe = None
        self._groupf = None
        self._groupg = None
        self._grouph = None
        self._groupi = None
        self._groupj = None
        self._groupk = None
        self._onion = None
        self._CreateFig = None

    
    # ==================== Basic Group ====================
    @property
    def groupa(self):
        """Lazy initialization of GroupA"""
        if self._groupa is None:
            self._groupa = GroupA(self.smiles_list)
        return self._groupa
    
    @property
    def BasicMolD(self):
        """BasicMolD is an alias for groupa"""
        return self.groupa
    
    # ==================== Specific Groups ====================
    @property
    def groupb(self):
        """Lazy initialization of GroupB"""
        if self._groupb is None:
            self._groupb = GroupB(self.smiles_list)
        return self._groupb
    
    @property
    def RingStrct(self):
        """RingStrct is an alias for groupb"""
        return self.groupb
    
    @property
    def groupc(self):
        """Lazy initialization of GroupC"""
        if self._groupc is None:
            self._groupc = GroupC(self.smiles_list)
        return self._groupc
    
    @property
    def RingHetero(self):
        """RingHetero is an alias for groupc"""
        return self.groupc
    
    @property
    def groupd(self):
        """Lazy initialization of GroupD"""
        if self._groupd is None:
            self._groupd = GroupD(self.smiles_list)
        return self._groupd
    
    @property
    def FragStrct(self):
        """FragStrct is an alias for groupd"""
        return self.groupd
    
    @property
    def groupe(self):
        """Lazy initialization of GroupE"""
        if self._groupe is None:
            self._groupe = GroupE(self.smiles_list)
        return self._groupe
    
    @property
    def FragHetro(self):
        """FragHetro is an alias for groupe"""
        return self.groupe
    
    @property
    def groupf(self):
        """Lazy initialization of GroupF"""
        if self._groupf is None:
            self._groupf = GroupF(self.smiles_list)
        return self._groupf
    
    @property
    def RingInter(self):
        """RingInter is an alias for groupf"""
        return self.groupf
    
    @property
    def groupg(self):
        """Lazy initialization of GroupG"""
        if self._groupg is None:
            self._groupg = GroupG(self.smiles_list)
        return self._groupg
    
    @property
    def RingTopoConn(self):
        """RingTopoConn is an alias for groupg"""
        return self.groupg
    
    # ==================== General Groups ====================
    @property
    def grouph(self):
        """Lazy initialization of GroupH"""
        if self._grouph is None:
            self._grouph = GroupH(self.smiles_list)
        return self._grouph
    
    @property
    def OverallStrct(self):
        """OverallStrct is an alias for grouph"""
        return self.grouph
    
    @property
    def groupi(self):
        """Lazy initialization of GroupI"""
        if self._groupi is None:
            self._groupi = GroupI(self.smiles_list)
        return self._groupi
    
    @property
    def OverallHetero(self):
        """OverallHetero is an alias for groupi"""
        return self.groupi
    
    @property
    def groupj(self):
        """Lazy initialization of GroupJ"""
        if self._groupj is None:
            self._groupj = GroupJ(self.smiles_list)
        return self._groupj
    
    @property
    def FunctionalGroup(self):
        """FunctionalGroup is an alias for groupj"""
        return self.groupj
    
    @property
    def groupk(self):
        """Lazy initialization of GroupK"""
        if self._groupk is None:
            self._groupk = GroupK(self.smiles_list)
        return self._groupk
    
    @property
    def TopoConn(self):
        """TopoConn is an alias for groupk"""
        return self.groupk
    
# ==================== Onion Module ====================
    
    @property
    def onion(self):
        """Lazy initialization of OnionAnalyzer"""
        if self._onion is None:
            self._onion = OnionAnalyzer(self.smiles_list)
        return self._onion
    
    @property
    def Onion(self):
        """Onion is an alias for onion"""
        return self.onion
    # ==================== CreateFig Module ====================

    @property
    def CreateFig(self):
        if self._CreateFig is None:
            self._CreateFig = MoleculeVisualizer(self.smiles_list)
        return self._CreateFig


__all__ = [
    'MacrocycleWizard',
    'MacrocycleCalculator',
    
    # All group classes
    'GroupA', 'GroupB', 'GroupC', 'GroupD', 'GroupE', 'GroupF', 'GroupG',
    'GroupH', 'GroupI', 'GroupJ', 'GroupK',
    
    'OnionAnalyzer',
     'MoleculeVisualizer',
]