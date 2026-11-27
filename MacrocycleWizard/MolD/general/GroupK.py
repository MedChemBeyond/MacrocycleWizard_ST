"""MacrocycleWizard/MolD/general/GroupK.py"""
"""Group K：Topological and connectivity descriptors."""

from tqdm import tqdm
from PyBioMed.PyMolecule import topology, connectivity
from ..base import MacrocycleCalculator
import pandas as pd

class GroupK(MacrocycleCalculator):
    """
    Here we calculate topological and connectivity MolD for the macrocycle molecules
    The molecular descriptions can be found in : https://www.researchgate.net/publication/235919348_manual_for_chemopy
    The package is from https://github.com/gadsbyfly/PyBioMed
    """
    def get_K01_Weiner(self):
        """
        K01: Weiner Index
        """
        K01_Weiner = []
        for mol in tqdm(self.mols):
            weiner = topology.CalculateWeiner(mol) if mol is not None else None
            K01_Weiner.append(weiner)
        return K01_Weiner
    
    def get_K02_Harary(self):
        """
        K02: Harary Number
        """
        K02_Harary = []
        for mol in tqdm(self.mols):
            harary = topology.CalculateHarary(mol) if mol is not None else None
            K02_Harary.append(harary)
        return K02_Harary
    
    def get_K03_Balaban(self):
        """
        K03: Balaban's J Index
        """
        K03_Balaban = []
        for mol in tqdm(self.mols):
            balaban = topology.CalculateBalaban(mol) if mol is not None else None
            K03_Balaban.append(balaban)
        return K03_Balaban
    
    def get_K04_BertzCT(self):
        """
        K04: BertzCT Index
        """
        K04_BertzCT = []
        for mol in tqdm(self.mols):
            bertz_ct = topology.CalculateBertzCT(mol) if mol is not None else None
            K04_BertzCT.append(bertz_ct)
        return K04_BertzCT
    
    def get_K05_Xu(self):
        """
        K05: Xu Index
        """
        K05_Xu = []
        for mol in tqdm(self.mols):
            xu_index = topology.CalculateXuIndex(mol) if mol is not None else None
            K05_Xu.append(xu_index)
        return K05_Xu
    
    def get_K06_Petitjean(self):
        """
        K06: Petitjean Index
        """
        K06_Petitjean = []
        for mol in tqdm(self.mols):
            petitjean = topology.CalculatePetitjean(mol) if mol is not None else None
            K06_Petitjean.append(petitjean)
        return K06_Petitjean
    
    def get_K07_Zagreb1(self):
        """
        K07: Zagreb Index 1
        """
        K07_Zagreb1 = []
        for mol in tqdm(self.mols):
            zagreb1 = topology.CalculateZagreb1(mol) if mol is not None else None
            K07_Zagreb1.append(zagreb1)
        return K07_Zagreb1
    
    def get_K08_Zagreb2(self):
        """
        K08: Zagreb Index 2
        """
        K08_Zagreb2 = []
        for mol in tqdm(self.mols):
            zagreb2 = topology.CalculateZagreb2(mol) if mol is not None else None
            K08_Zagreb2.append(zagreb2)
        return K08_Zagreb2
    
    def calculate_all_group_k(self):
        """Calculate all Group K descriptors and return as a DataFrame"""
        results = pd.DataFrame({
          "K01_Weiner": self.get_K01_Weiner(),
          "K02_Harary": self.get_K02_Harary(),
          "K03_Balaban": self.get_K03_Balaban(),
          "K04_BertzCT": self.get_K04_BertzCT(),
          "K05_Xu": self.get_K05_Xu(),
          "K06_Petitjean": self.get_K06_Petitjean(),
          "K07_Zagreb1": self.get_K07_Zagreb1(),
          "K08_Zagreb2": self.get_K08_Zagreb2(),

        })
        return results