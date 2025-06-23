# Group H：Topological and connectivity descriptors.

from tqdm import tqdm
from PyBioMed.PyMolecule import topology, connectivity
import pandas as pd
from .base import MacrocycleCalculator
import numpy as np

class GroupH(MacrocycleCalculator):
    """ 
    Here we calculate topological and connectivity MolD for the macrocycle molecules
    The molecular descriptions can be found in : https://www.researchgate.net/publication/235919348_manual_for_chemopy
    The package is from https://github.com/gadsbyfly/PyBioMed
    """

    def get_H01_Weiner(self):
        """
        H01: Weiner Index
        """
        H01_Weiner = []
        for mol in tqdm(self.mols):
            weiner = topology.CalculateWeiner(mol)
            H01_Weiner.append(weiner)
        return H01_Weiner

    def get_H02_Weiner_Ring(self):
        """
        H02: Weiner Index for ring-stripped molecules
        """
        H02_Weiner_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                weiner = topology.CalculateWeiner(mol)
                H02_Weiner_Ring.append(weiner)
            else:
                H02_Weiner_Ring.append(None)
        return H02_Weiner_Ring

    def get_H03_Harary(self):
        """
        H03: Harary Number
        """
        H03_Harary = []
        for mol in tqdm(self.mols):
            harary = topology.CalculateHarary(mol)
            H03_Harary.append(harary)
        return H03_Harary

    def get_H04_Harary_Ring(self):
        """
        H04: Harary Number for ring-stripped molecules
        """
        H04_Harary_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                harary = topology.CalculateHarary(mol)
                H04_Harary_Ring.append(harary)
            else:
                H04_Harary_Ring.append(None)
        return H04_Harary_Ring

    def get_H05_Balaban(self):
        """
        H05: Balaban's J Index
        """
        H05_Balaban = []
        for mol in tqdm(self.mols):
            balaban = topology.CalculateBalaban(mol)
            H05_Balaban.append(balaban)
        return H05_Balaban

    def get_H06_Balaban_Ring(self):
        """
        H06: Balaban's J Index for ring-stripped molecules
        """
        H06_Balaban_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                balaban = topology.CalculateBalaban(mol)
                H06_Balaban_Ring.append(balaban)
            else:
                H06_Balaban_Ring.append(None)
        return H06_Balaban_Ring

    def get_H07_BertzCT(self):
        """
        H07: BertzCT Index
        """
        H07_BertzCT = []
        for mol in tqdm(self.mols):
            bertz_ct = topology.CalculateBertzCT(mol)
            H07_BertzCT.append(bertz_ct)
        return H07_BertzCT

    def get_H08_BertzCT_Ring(self):
        """
        H08: BertzCT Index for ring-stripped molecules
        """
        H08_BertzCT_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                bertz_ct = topology.CalculateBertzCT(mol)
                H08_BertzCT_Ring.append(bertz_ct)
            else:
                H08_BertzCT_Ring.append(None)
        return H08_BertzCT_Ring

    def get_H09_Xu(self):
        """
        H09: Xu Index
        """
        H09_Xu = []
        for mol in tqdm(self.mols):
            xu_index = topology.CalculateXuIndex(mol)
            H09_Xu.append(xu_index)
        return H09_Xu

    def get_H10_Xu_Ring(self):
        """
        H10: Xu Index for ring-stripped molecules
        """
        H10_Xu_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                xu_index = topology.CalculateXuIndex(mol)
                H10_Xu_Ring.append(xu_index)
            else:
                H10_Xu_Ring.append(None)
        return H10_Xu_Ring

    def get_H11_Petitjean(self):
        """
        H11: Petitjean Index
        """
        H11_Petitjean = []
        for mol in tqdm(self.mols):
            petitjean = topology.CalculatePetitjean(mol)
            H11_Petitjean.append(petitjean)
        return H11_Petitjean

    def get_H12_Zagreb1(self):
        """
        H12: Zagreb Index 1
        """
        H12_Zagreb1 = []
        for mol in tqdm(self.mols):
            zagreb1 = topology.CalculateZagreb1(mol)
            H12_Zagreb1.append(zagreb1)
        return H12_Zagreb1

    def get_H13_Zagreb2(self):
        """
        H13: Zagreb Index 2
        """
        H13_Zagreb2 = []
        for mol in tqdm(self.mols):
            zagreb2 = topology.CalculateZagreb2(mol)
            H13_Zagreb2.append(zagreb2)
        return H13_Zagreb2

    def calculate_all_group_h(self):
        """Calculate all Group H descriptors and return as a DataFrame"""
        print("Calculating Group H descriptors...")
        results = pd.DataFrame({
            "H01_Weiner": self.get_H01_Weiner(),
            "H02_Weiner_Ring": self.get_H02_Weiner_Ring(),
            "H03_Harary": self.get_H03_Harary(),
            "H04_Harary_Ring": self.get_H04_Harary_Ring(),
            "H05_Balaban": self.get_H05_Balaban(),
            "H06_Balaban_Ring": self.get_H06_Balaban_Ring(),
            "H07_BertzCT": self.get_H07_BertzCT(),
            "H08_BertzCT_Ring": self.get_H08_BertzCT_Ring(),
            "H09_Xu": self.get_H09_Xu(),
            "H10_Xu_Ring": self.get_H10_Xu_Ring(),
            "H11_Petitjean": self.get_H11_Petitjean(),
            "H12_Zagreb1": self.get_H12_Zagreb1(),
            "H13_Zagreb2": self.get_H13_Zagreb2()
        })

        return results