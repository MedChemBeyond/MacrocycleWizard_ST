"""MacrocycleWizard/MolD/specific/GroupG.py"""
"""
Group G: Topological and connectivity MolD for Macrocycle Rings
"""

from tqdm import tqdm
from PyBioMed.PyMolecule import topology, connectivity
from ..base import MacrocycleCalculator
import pandas as pd

class GroupG(MacrocycleCalculator):
    """
    Here we calculate topological and connectivity MolD for the macrocycle molecules
    The molecular descriptions can be found in : https://www.researchgate.net/publication/235919348_manual_for_chemopy
    The package is from https://github.com/gadsbyfly/PyBioMed
    """
    
    def get_G01_Weiner_Ring(self):
        """
        G01: Weiner Index for ring-stripped molecules
        """
        G01_Weiner_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                weiner = topology.CalculateWeiner(mol)
                G01_Weiner_Ring.append(weiner)
            else:
                G01_Weiner_Ring.append(None)
        return G01_Weiner_Ring
    
    def get_G02_Harary_Ring(self):
        """
        G02: Harary Number for ring-stripped molecules
        """
        G02_Harary_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                harary = topology.CalculateHarary(mol)
                G02_Harary_Ring.append(harary)
            else:
                G02_Harary_Ring.append(None)
        return G02_Harary_Ring
    
    def get_G03_Balaban_Ring(self):
        """
        G03: Balaban's J Index for ring-stripped molecules
        """
        G03_Balaban_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                balaban = topology.CalculateBalaban(mol)
                G03_Balaban_Ring.append(balaban)
            else:
                G03_Balaban_Ring.append(None)
        return G03_Balaban_Ring
    
    def get_G04_BertzCT_Ring(self):
        """
        G04: BertzCT Index for ring-stripped molecules
        """
        G04_BertzCT_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                bertz_ct = topology.CalculateBertzCT(mol)
                G04_BertzCT_Ring.append(bertz_ct)
            else:
                G04_BertzCT_Ring.append(None)
        return G04_BertzCT_Ring
    
    def get_G05_Xu_Ring(self):
        """
        G05: Xu Index for ring-stripped molecules
        """
        G05_Xu_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                xu_index = topology.CalculateXuIndex(mol)
                G05_Xu_Ring.append(xu_index)
            else:
                G05_Xu_Ring.append(None)
        return G05_Xu_Ring
    
    def calculate_all_group_g(self):
        """Calculate all Group G descriptors and return as a DataFrame"""
        results = pd.DataFrame({

            "G01_Weiner_Ring": self.get_G01_Weiner_Ring(),
            "G02_Harary_Ring": self.get_G02_Harary_Ring(),
            "G03_Balaban_Ring": self.get_G03_Balaban_Ring(),
            "G04_BertzCT_Ring": self.get_G04_BertzCT_Ring(),
            "G05_Xu_Ring": self.get_G05_Xu_Ring(),
        })
        return results