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
    def get_A01_molecular_weight(self):
        A01_Molecular_Weights = []
        for mol in tqdm(self.mols):
            A01_molecular_weight = Descriptors.MolWt(mol)
            A01_Molecular_Weights.append(A01_molecular_weight)
        return A01_Molecular_Weights
    
    def get_A02_cLogP(self):
        A02_cLogP = []
        for mol in tqdm(self.mols):
            A02_cLogP.append(Descriptors.MolLogP(mol))
        return A02_cLogP
    
    def get_A03_Num_H_donors(self):
        A03_Num_H_Donors = []
        for mol in tqdm(self.mols):
            A03_Num_H_donor = Descriptors.NumHDonors(mol)
            A03_Num_H_Donors.append(A03_Num_H_donor)
        return A03_Num_H_Donors 
    
    def get_A04_Num_H_Acceptors(self):
        A04_Num_H_Acceptors = []
        for mol in tqdm(self.mols):
            A04_Num_H_Acceptor = Descriptors.NumHAcceptors(mol)
            A04_Num_H_Acceptors.append(A04_Num_H_Acceptor)
        return A04_Num_H_Acceptors

    def get_A05_TPSA(self):
        A05_TPSA = []
        for mol in tqdm(self.mols):
            tpsa = Descriptors.TPSA(mol, includeSandP=True) # includeSandP=True to include Sulfur and Phosphorus
            A05_TPSA.append(tpsa)
        return A05_TPSA
    
    def get_A06_Num_Rotatable_Bonds(self):
        A06_Num_Rotatable_Bonds = []
        for mol in tqdm(self.mols):
            Num_Rotatable_Bond = Descriptors.NumRotatableBonds(mol)
            A06_Num_Rotatable_Bonds.append(Num_Rotatable_Bond)
        return A06_Num_Rotatable_Bonds
    
    def get_A07_macrocycle_ring_size(self):
        return self.ring_size
    
    def get_A08_Kier_index(self):
        A08_Kier_Index = []
        for mol in tqdm(self.mols):
            kier_index = Descriptors.Kappa1(mol)*Descriptors.Kappa2(mol)/Descriptors.HeavyAtomCount(mol)
            A08_Kier_Index.append(kier_index)
        return A08_Kier_Index
    
    def calculate_all_group_a(self):
        """Calculate all Group A descriptors and return as a DataFrame"""
        results = pd.DataFrame({
            "A01_MW": self.get_A01_molecular_weight(),
            "A02_cLogP": self.get_A02_cLogP(),
            "A03_HBD": self.get_A03_Num_H_donors(),
            "A04_HBA": self.get_A04_Num_H_Acceptors(),
            "A05_TPSA": self.get_A05_TPSA(),
            "A06_NRB": self.get_A06_Num_Rotatable_Bonds(),
            "A07_MRS": self.get_A07_macrocycle_ring_size(),
            "A08_KI": self.get_A08_Kier_index()
        })
        return results
