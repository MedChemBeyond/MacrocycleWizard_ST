"""MacrocycleWizard/MolD/basic/GroupA.py"""

"""
    8 basic molecular descriptors and for macorcycles. 
    Indluding: 4 Linpinski's descriptors, 2 Veber's descriptors, Macrocycle Ring Size and Kier's Index
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import Descriptors
from ..base import MacrocycleCalculator
import pandas as pd

class GroupA(MacrocycleCalculator):
    def get_A01_Molecular_Weight(self):
        A01_Molecular_Weight = []
        for mol in tqdm(self.mols):
            A01_Molecular_Weight_Val = Descriptors.MolWt(mol)
            A01_Molecular_Weight.append(A01_Molecular_Weight_Val)
        return A01_Molecular_Weight
    
    def get_A02_cLogP(self):
        A02_cLogP = []
        for mol in tqdm(self.mols):
            A02_cLogP.append(Descriptors.MolLogP(mol))
        return A02_cLogP
    
    def get_A03_Hydrogen_Bond_Donor_Count(self):
        A03_Hydrogen_Bond_Donor_Count = []
        for mol in tqdm(self.mols):
            A03_Hydrogen_Bond_Donor_Count_Val = Descriptors.NumHDonors(mol)
            A03_Hydrogen_Bond_Donor_Count.append(A03_Hydrogen_Bond_Donor_Count_Val)
        return A03_Hydrogen_Bond_Donor_Count 
    
    def get_A04_Hydrogen_Bond_Acceptor_Count(self):
        A04_Hydrogen_Bond_Acceptor_Count = []
        for mol in tqdm(self.mols):
            A04_Hydrogen_Bond_Acceptor_Count_Val = Descriptors.NumHAcceptors(mol)
            A04_Hydrogen_Bond_Acceptor_Count.append(A04_Hydrogen_Bond_Acceptor_Count_Val)
        return A04_Hydrogen_Bond_Acceptor_Count

    def get_A05_TPSA(self):
        A05_TPSA = []
        for mol in tqdm(self.mols):
            tpsa = Descriptors.TPSA(mol, includeSandP=True) # includeSandP=True to include Sulfur and Phosphorus
            A05_TPSA.append(tpsa)
        return A05_TPSA
    
    def get_A06_Rotatable_Bond_Count(self):
        A06_Rotatable_Bond_Count = []
        for mol in tqdm(self.mols):
            A06_Rotatable_Bond_Count_Val = Descriptors.NumRotatableBonds(mol)
            A06_Rotatable_Bond_Count.append(A06_Rotatable_Bond_Count_Val)
        return A06_Rotatable_Bond_Count
    
    def get_A07_Macrocycle_Ring_Size(self):
        return self.ring_size
    
    def get_A08_Kier_Index(self):
        A08_Kier_Index = []
        for mol in tqdm(self.mols):
            ha = Descriptors.HeavyAtomCount(mol) if mol is not None else 0
            kier_index = (Descriptors.Kappa1(mol) * Descriptors.Kappa2(mol) / ha) if ha > 0 else 0.0
            A08_Kier_Index.append(kier_index)
        return A08_Kier_Index
    
    def calculate_all_group_a(self):
        """Calculate all Group A descriptors and return as a DataFrame"""
        results = pd.DataFrame({
          "A01_Molecular_Weight": self.get_A01_Molecular_Weight(),
          "A02_cLogP": self.get_A02_cLogP(),
          "A03_Hydrogen_Bond_Donor_Count": self.get_A03_Hydrogen_Bond_Donor_Count(),
          "A04_Hydrogen_Bond_Acceptor_Count": self.get_A04_Hydrogen_Bond_Acceptor_Count(),
          "A05_TPSA": self.get_A05_TPSA(),
          "A06_Rotatable_Bond_Count": self.get_A06_Rotatable_Bond_Count(),
          "A07_Macrocycle_Ring_Size": self.get_A07_Macrocycle_Ring_Size(),
          "A08_Kier_Index": self.get_A08_Kier_Index(),

        })
        return results
