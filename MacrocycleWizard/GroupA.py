"""
GroupA.py - Module for calculating Group A molecular descriptors
Contains basic descriptors related to Lipinski, Veber, Macrocycle Ring Size and Kier's Index
"""

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski
from tqdm import tqdm
import numpy as np
import pandas as pd
import warnings
warnings.filterwarnings('ignore')

class GroupA:
    def __init__(self, smiles_list):
        """Initialize with a list of SMILES strings"""
        self.smiles = smiles_list
        self.mols = [Chem.MolFromSmiles(smi) for smi in self.smiles]
        
    def get_A01_molecular_weight(self):
        """Calculate molecular weight for each molecule"""
        return [Descriptors.MolWt(mol) if mol else None for mol in self.mols]
    
    def get_A02_cLogP(self):
        """Calculate calculated LogP for each molecule"""
        return [Descriptors.MolLogP(mol) if mol else None for mol in self.mols]
    
    def get_A03_Num_H_donors(self):
        """Calculate number of H-bond donors"""
        return [Descriptors.NumHDonors(mol) if mol else None for mol in self.mols]
    
    def get_A04_Num_H_Acceptors(self):
        """Calculate number of H-bond acceptors"""
        return [Descriptors.NumHAcceptors(mol) if mol else None for mol in self.mols]
    
    def get_A05_TPSA(self):
        """Calculate topological polar surface area"""
        return [Descriptors.TPSA(mol, includeSandP=True) if mol else None for mol in self.mols]
    
    def get_A06_Num_Rotatable_Bonds(self):
        """Calculate number of rotatable bonds"""
        return [Descriptors.NumRotatableBonds(mol) if mol else None for mol in self.mols]
    
    def get_A07_macrocycle_ring_size(self):
        """Calculate macrocycle ring size (simplified - largest ring)"""
        results = []
        for mol in self.mols:
            if mol:
                ri = mol.GetRingInfo()
                if ri.NumRings() > 0:
                    ring_sizes = [len(r) for r in ri.AtomRings()]
                    results.append(max(ring_sizes))
                else:
                    results.append(0)
            else:
                results.append(None)
        return results
    
    def get_A08_Kier_index(self):
        """Calculate Kier index (simplified)"""
        results = []
        for mol in self.mols:
            if mol and mol.GetNumHeavyAtoms() > 0:
                ki = Descriptors.Kappa1(mol) * Descriptors.Kappa2(mol) / mol.GetNumHeavyAtoms()
                results.append(ki)
            else:
                results.append(None)
        return results
        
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