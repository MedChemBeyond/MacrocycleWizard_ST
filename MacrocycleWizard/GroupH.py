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

    def get_H01_Balaban_J_Index(self):
        """
        H01: Balaban's J Index (J)
        A topological index sensitive to ring structures and substituent distribution patterns.
        Particularly useful for macrocycles to optimize substituent arrangement.
        """
        H01_Balaban_J_Index = []
        for mol in tqdm(self.mols):
            balaban_j = topology.CalculateBalaban(mol)
            H01_Balaban_J_Index.append(balaban_j)
        return H01_Balaban_J_Index

    def get_H02_BertzCT(self):
        """
        H02: BertzCT Index
        Quantifies topological complexity of macrocycles, correlating with synthetic 
        feasibility and conformational diversity. Useful for ranking candidate structures.
        """
        H02_BertzCT = []
        for mol in tqdm(self.mols):
            bertz_ct = topology.CalculateBertzCT(mol)
            H02_BertzCT.append(bertz_ct)
        return H02_BertzCT

    def get_H03_Petitjean_Index(self):
        """
        H03: Petitjean Index (petitjeant)
        Characterizes ring shape through diameter/radius ratio, helping to match
        macrocycles to target binding pocket geometry.
        """
        H03_Petitjean_Index = []
        for mol in tqdm(self.mols):
            petitjean = topology.CalculatePetitjean(mol)
            H03_Petitjean_Index.append(petitjean)
        return H03_Petitjean_Index

    def get_H04_Gutman_Index(self):
        """
        H04: Gutman Index (GMTI)
        Based on simple vertex degree to characterize topological features,
        useful for structural classification of macrocycles.
        """
        H04_Gutman_Index = []
        for mol in tqdm(self.mols):
            gutman = topology.CalculateGutmanTopo(mol)
            H04_Gutman_Index.append(gutman)
        return H04_Gutman_Index

    def get_H05_Radius_and_Diameter(self):
        """
        H05: Radius (radiust) & Diameter (diametert)
        Direct quantification of macrocycle size parameters, useful for
        excluding molecules that don't match target binding pocket dimensions.
        """
        H05_Radius = []
        H05_Diameter = []
        for mol in tqdm(self.mols):
            radius = topology.CalculateRadius(mol)
            diameter = topology.CalculateDiameter(mol)
            H05_Radius.append(radius)
            H05_Diameter.append(diameter)
        # Returning both as a tuple
        return (H05_Radius, H05_Diameter)

    def get_H06_Graph_Distance_Index(self):
        """
        H06: Graph Distance Index (Tigdi)
        Focuses on local distance features, reflecting the arrangement patterns
        of atoms within the macrocycle. Alternative to Wiener index.
        """
        H06_Graph_Distance = []
        for mol in tqdm(self.mols):
            graph_distance = topology.CalculateGraphDistance(mol)
            H06_Graph_Distance.append(graph_distance)
        return H06_Graph_Distance

    def get_H07_Xu_Index(self):
        """
        H07: Xu Index (Xu)
        Weights polar atom distribution, balancing membrane permeability and
        target binding. Essential for transmembrane macrocycles.
        """
        H07_Xu_Index = []
        for mol in tqdm(self.mols):
            xu_index = topology.CalculateXuIndex(mol)
            H07_Xu_Index.append(xu_index)
        return H07_Xu_Index

    def get_H08_Harary_Number(self):
        """
        H08: Harary Number (Thara)
        Captures short-range interactions (hydrogen bonds/π-π stacking),
        essential for designing self-folding macrocycles like cyclic peptides.
        """
        H08_Harary_Number = []
        for mol in tqdm(self.mols):
            harary = topology.CalculateHarary(mol)
            H08_Harary_Number.append(harary)
        return H08_Harary_Number
    
    def get_H09_Chi0(self):
        """
        H09: Chi0 (Zero-order connectivity index)
        Reflects basic topological size and complexity of macrocycles.
        Selected for its ability to characterize overall molecular size,
        directly impacting pharmacokinetic properties like solubility.
        """
        H09_Chi0 = []
        for mol in tqdm(self.mols):
            chi0 = connectivity.CalculateChi0(mol)
            H09_Chi0.append(chi0)
        return H09_Chi0

    def get_H10_Chi4pc(self):
        """
        H10: Chi4pc (Path/cluster connectivity index)
        Measures mixed path/cluster topological features in macrocycles.
        Chosen to capture complex ring systems with branching, distinguishing
        between rigid rings and flexible chains relevant for target binding.
        """
        H10_Chi4pc = []
        for mol in tqdm(self.mols):
            chi4pc = connectivity.CalculateChi4pc(mol)
            H10_Chi4pc.append(chi4pc)
        return H10_Chi4pc

    def get_H11_Chiv3c(self):
        """
        H11: Chiv3c (Valence-modified cluster connectivity)
        Valence-adjusted connectivity for 3-atom clusters.
        Incorporates electronic properties of atoms, capturing hydrogen bond
        donors/acceptors and polarity features crucial for macrocycle binding.
        """
        H11_Chiv3c = []
        for mol in tqdm(self.mols):
            chiv3c = connectivity.CalculateChiv3c(mol)
            H11_Chiv3c.append(chiv3c)
        return H11_Chiv3c

    def get_H12_DeltaChi0(self):
        """
        H12: DeltaChi0 (Difference between valence and non-valence Chi0)
        Measures deviation between electronic distribution and topological structure.
        Selected for potential correlation with molecular polarity and charge distribution,
        predicting macrocycle solubility and membrane permeability.
        """
        H12_DeltaChi0 = []
        for mol in tqdm(self.mols):
            delta_chi0 = connectivity.CalculateDeltaChi0(mol)
            H12_DeltaChi0.append(delta_chi0)
        return H12_DeltaChi0

    def get_H13_Chi6p(self):
        """
        H13: Chi6p (Sixth-order path connectivity)
        Characterizes extended continuous atom chains in macrocycles.
        Higher-order path descriptors reflect ring extensibility and conformational
        flexibility, influencing binding mode and pocket size matching.
        """
        H13_Chi6p = []
        for mol in tqdm(self.mols):
            chi6p = connectivity.CalculateChi6p(mol)
            H13_Chi6p.append(chi6p)
        return H13_Chi6p
    
    ### Count these index again for the ring structure


    def get_H14_Balaban_J_Index_Ring(self):
        """
        H14: Balaban's J Index (J) for ring-stripped molecules
        """
        H14_Balaban_J_Index_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                balaban_j = topology.CalculateBalaban(mol)
                H14_Balaban_J_Index_Ring.append(balaban_j)
            else:
                H14_Balaban_J_Index_Ring.append(None)
        return H14_Balaban_J_Index_Ring

    def get_H15_BertzCT_Ring(self):
        """
        H15: BertzCT Index for ring-stripped molecules
        """
        H15_BertzCT_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                bertz_ct = topology.CalculateBertzCT(mol)
                H15_BertzCT_Ring.append(bertz_ct)
            else:
                H15_BertzCT_Ring.append(None)
        return H15_BertzCT_Ring

    def get_H16_Gutman_Index_Ring(self):
        """
        H16: Gutman Index for ring-stripped molecules
        """
        H16_Gutman_Index_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                gutman = topology.CalculateGutmanTopo(mol)
                H16_Gutman_Index_Ring.append(gutman)
            else:
                H16_Gutman_Index_Ring.append(None)
        return H16_Gutman_Index_Ring

    def get_H17_Radius_and_Diameter_Ring(self):
        """
        H17: Radius & Diameter for ring-stripped molecules
        """
        H17_Radius_Ring = []
        H17_Diameter_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                radius = topology.CalculateRadius(mol)
                diameter = topology.CalculateDiameter(mol)
                H17_Radius_Ring.append(radius)
                H17_Diameter_Ring.append(diameter)
            else:
                H17_Radius_Ring.append(None)
                H17_Diameter_Ring.append(None)
        return (H17_Radius_Ring, H17_Diameter_Ring)

    def get_H18_Graph_Distance_Index_Ring(self):
        """
        H18: Graph Distance Index for ring-stripped molecules
        """
        H18_Graph_Distance_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                graph_distance = topology.CalculateGraphDistance(mol)
                H18_Graph_Distance_Ring.append(graph_distance)
            else:
                H18_Graph_Distance_Ring.append(None)
        return H18_Graph_Distance_Ring

    def get_H19_Xu_Index_Ring(self):
        """
        H19: Xu Index for ring-stripped molecules
        """
        H19_Xu_Index_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                xu_index = topology.CalculateXuIndex(mol)
                H19_Xu_Index_Ring.append(xu_index)
            else:
                H19_Xu_Index_Ring.append(None)
        return H19_Xu_Index_Ring

    def get_H20_Harary_Number_Ring(self):
        """
        H20: Harary Number for ring-stripped molecules
        """
        H20_Harary_Number_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                harary = topology.CalculateHarary(mol)
                H20_Harary_Number_Ring.append(harary)
            else:
                H20_Harary_Number_Ring.append(None)
        return H20_Harary_Number_Ring

    def get_H21_Chi0_Ring(self):
        """
        H21: Chi0 for ring-stripped molecules
        """
        H21_Chi0_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                chi0 = connectivity.CalculateChi0(mol)
                H21_Chi0_Ring.append(chi0)
            else:
                H21_Chi0_Ring.append(None)
        return H21_Chi0_Ring

    def get_H22_DeltaChi0_Ring(self):
        """
        H22: DeltaChi0 for ring-stripped molecules
        """
        H22_DeltaChi0_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                delta_chi0 = connectivity.CalculateDeltaChi0(mol)
                H22_DeltaChi0_Ring.append(delta_chi0)
            else:
                H22_DeltaChi0_Ring.append(None)
        return H22_DeltaChi0_Ring

    def get_H23_Chi6p_Ring(self):
        """
        H23: Chi6p for ring-stripped molecules
        """
        H23_Chi6p_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                chi6p = connectivity.CalculateChi6p(mol)
                H23_Chi6p_Ring.append(chi6p)
            else:
                H23_Chi6p_Ring.append(None)
        return H23_Chi6p_Ring

    def calculate_all_group_h(self):
        """Calculate all Group H descriptors and return as a DataFrame"""
        print("Calculating Group H descriptors...")
        results = pd.DataFrame({
            "H01_Balaban_J_Index": self.get_H01_Balaban_J_Index(),
            "H02_BertzCT": self.get_H02_BertzCT(),
            "H03_Petitjean_Index": self.get_H03_Petitjean_Index(),
            "H04_Gutman_Index": self.get_H04_Gutman_Index(),
            "H05_Radius": self.get_H05_Radius_and_Diameter()[0],
            "H05_Diameter": self.get_H05_Radius_and_Diameter()[1],
            "H06_Graph_Distance_Index": self.get_H06_Graph_Distance_Index(),
            "H07_Xu_Index": self.get_H07_Xu_Index(),
            "H08_Harary_Number": self.get_H08_Harary_Number(),
            "H09_Chi0": self.get_H09_Chi0(),
            "H10_Chi4pc": self.get_H10_Chi4pc(),
            "H11_Chiv3c": self.get_H11_Chiv3c(),
            "H12_DeltaChi0": self.get_H12_DeltaChi0(),
            "H13_Chi6p": self.get_H13_Chi6p(),
            "H14_Balaban_J_Index_Ring": self.get_H14_Balaban_J_Index_Ring(),
            "H15_BertzCT_Ring": self.get_H15_BertzCT_Ring(),
            "H16_Gutman_Index_Ring": self.get_H16_Gutman_Index_Ring(),
            "H17_Radius_Ring": self.get_H17_Radius_and_Diameter_Ring()[0],
            "H17_Diameter_Ring": self.get_H17_Radius_and_Diameter_Ring()[1],
            "H18_Graph_Distance_Index_Ring": self.get_H18_Graph_Distance_Index_Ring(),
            "H19_Xu_Index_Ring": self.get_H19_Xu_Index_Ring(),
            "H20_Harary_Number_Ring": self.get_H20_Harary_Number_Ring(),
            "H21_Chi0_Ring": self.get_H21_Chi0_Ring(),
            "H22_DeltaChi0_Ring": self.get_H22_DeltaChi0_Ring(),
            "H23_Chi6p_Ring": self.get_H23_Chi6p_Ring()
        })

        return results