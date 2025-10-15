"""MacrocycleWizard/MolD/specific/GroupC.py"""

"""
Macrocycle Heteroatom MolDs
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import Descriptors
from ..base import MacrocycleCalculator
from ..base import _get_macrocycle_ring_mol_2
from rdkit.Chem.Lipinski import HeavyAtomCount
import pandas as pd

class GroupC(MacrocycleCalculator):
    def _get_sub_amide_count_for_mol(self, mol):
        macrocycle_mol = self.ring_mol[self.mols.index(mol)]
        free_amide_count = self._get_free_amide_count_for_mol(mol)
        all_amide_smart = Chem.MolFromSmarts('[#6](=[#8])-[#7]-[#6]')
        all_amide_count = len(macrocycle_mol.GetSubstructMatches(all_amide_smart))
        sub_amide_count = (all_amide_count - free_amide_count) / 2
        return sub_amide_count
    
    def _get_free_amide_count_for_mol(self, mol):
        macrocycle_mol = self.ring_mol[self.mols.index(mol)]
        free_amide_smart = Chem.MolFromSmarts('[Nh][CX3]=[O]')
        return len(macrocycle_mol.GetSubstructMatches(free_amide_smart))
    
 
    def _trace_group_from_atom(self, mol, start_atom_idx, ring_atoms, max_depth=1):
        group_atoms = [start_atom_idx]
        
        start_atom = mol.GetAtomWithIdx(start_atom_idx)
        for neigh in start_atom.GetNeighbors():
            if neigh.GetIdx() in ring_atoms:
                group_atoms.append(neigh.GetIdx())
        
        return group_atoms
    
    def get_C01_Ring_Hetero_Normalised(self):
        C01_Ring_Hetero_Normalised = []
        for ring_mol,ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            hetero_atmo = Chem.rdMolDescriptors.CalcNumHeteroatoms(ring_mol)
            hetero_atmo_normalised = hetero_atmo/ring_size
            C01_Ring_Hetero_Normalised.append(hetero_atmo_normalised)
        return C01_Ring_Hetero_Normalised
    
    def get_C02_Ring_Oxygens_Normalised(self):
        """The ratio of oxygen atoms in the macrocycle ring to ring size in the molecule"""
        C02_Ring_Oxygens_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)  # 8是氧的原子序数
            oxygen_normalised = Ring_Oxygen / ring_size
            C02_Ring_Oxygens_Normalised.append(oxygen_normalised)
        return C02_Ring_Oxygens_Normalised

    def get_C03_Ring_Nitrogens_Normalised(self):
        """The ratio of nitrogen atoms in the macrocycle ring to ring size in the molecule"""
        C03_Ring_Nitrogens_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)  # 7是氮的原子序数
            nitrogen_normalised = Ring_Nitrogen / ring_size
            C03_Ring_Nitrogens_Normalised.append(nitrogen_normalised)
        return C03_Ring_Nitrogens_Normalised
    
    def get_C04_Ring_Sulfurs_Normalised(self):
        """The ratio of sulfur atoms in the macrocycle ring to ring size in the molecule"""
        C04_Ring_Sulfurs_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Sulfur = sum(1 for atom in atoms if atom.GetAtomicNum() == 16)  # 16是硫的原子序数
            sulfur_normalised = Ring_Sulfur / ring_size
            C04_Ring_Sulfurs_Normalised.append(sulfur_normalised)
        return C04_Ring_Sulfurs_Normalised

    def get_C05_Ring_Nitrogens_over_Oxygens(self):
        """Calculate the ratio of N atoms in ring over O atoms in Ring"""
        C05_Ring_Nitrogens_over_Oxygens = []
        for ring_mol in tqdm(self.ring_mol_stripped):
            atoms = ring_mol.GetAtoms()
            Ring_Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)  # 7是氮的原子序数
            Ring_Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)  # 8是氧的原子序数
            nitrogen_over_oxygen = (Ring_Nitrogen + 1) / (Ring_Oxygen + 1)
            C05_Ring_Nitrogens_over_Oxygens.append(nitrogen_over_oxygen)
        return C05_Ring_Nitrogens_over_Oxygens

    def get_C06_free_amide_count(self):
        C06_free_amide_counts = []
        for mol in tqdm(self.mols):
            macrocycle_mol = self.ring_mol[self.mols.index(mol)]
            free_amide_smart = Chem.MolFromSmarts('[Nh][CX3]=[O]')
            free_amide_count = len(macrocycle_mol.GetSubstructMatches(free_amide_smart))
            C06_free_amide_counts.append(free_amide_count)
        return C06_free_amide_counts

    def get_C07_sub_amide_count(self):
        C07_sub_amide_counts = []
        for mol in tqdm(self.mols):
            macrocycle_mol = self.ring_mol[self.mols.index(mol)]
            free_amide_count = self._get_free_amide_count_for_mol(mol)
            all_amide_smart = Chem.MolFromSmarts('[#6](=[#8])-[#7]-[#6]')
            all_amide_count = len(macrocycle_mol.GetSubstructMatches(all_amide_smart))
            sub_amide_count = (all_amide_count - free_amide_count) / 2
            C07_sub_amide_counts.append(sub_amide_count)
        return C07_sub_amide_counts

    def get_C08_overall_amide_count(self):
        C08_overall_amide_counts = []
        for mol in tqdm(self.mols):
            macrocycle_mol = self.ring_mol[self.mols.index(mol)]
            free_amide_count = self._get_free_amide_count_for_mol(mol)
            sub_amide_count = self._get_sub_amide_count_for_mol(mol)
            overall_amide_count = free_amide_count + sub_amide_count
            C08_overall_amide_counts.append(overall_amide_count)
        return C08_overall_amide_counts

    def get_C09_macrocycle_free_amide_ratio(self):
        C09_macrocycle_free_amide_ratios = []
        for MRS, mol in enumerate(tqdm(self.mols)):
            free_amide_count = self._get_free_amide_count_for_mol(mol)
            ring_size = self.ring_size[MRS]  # 直接使用预计算的 ring_size
            free_amide_ratio = free_amide_count * 3 / ring_size
            C09_macrocycle_free_amide_ratios.append(free_amide_ratio)
        return C09_macrocycle_free_amide_ratios   
    
    def calculate_all_group_c(self):
        """Calculate all Group C descriptors and return as a DataFrame"""
        results = pd.DataFrame({
            "C01_Ring_Hetero_Normalised": self.get_C01_Ring_Hetero_Normalised(),
            "C02_Ring_Oxygens_Normalised": self.get_C02_Ring_Oxygens_Normalised(),
            "C03_Ring_Nitrogens_Normalised": self.get_C03_Ring_Nitrogens_Normalised(),
            "C04_Ring_Sulfurs_Normalised": self.get_C04_Ring_Sulfurs_Normalised(),
            "C05_Ring_Nitrogens_over_Oxygens": self.get_C05_Ring_Nitrogens_over_Oxygens(),
            "C06_free_amide_count": self.get_C06_free_amide_count(),
            "C07_sub_amide_count": self.get_C07_sub_amide_count(),
            "C08_overall_amide_count": self.get_C08_overall_amide_count(),
            "C09_macrocycle_free_amide_ratio": self.get_C09_macrocycle_free_amide_ratio()
        })
        return results
