"""MacrocycleWizard/MolD/specific/GroupE.py"""
"""
Group E: Heteroatom and heavy atom counts in substituents and peripheral groups
"""

from tqdm import tqdm
from rdkit import Chem
from ..base import MacrocycleCalculator
from rdkit.Chem.Lipinski import HeavyAtomCount
from rdkit.Chem import Descriptors
from ..base import _get_macrocycle_ring_mol_2
import pandas as pd

class GroupE(MacrocycleCalculator):
    def get_E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio(self):
        E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_hetero_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        hetero_atoms = Chem.rdMolDescriptors.CalcNumHeteroatoms(fragment_mol)
                        sum_fragments_hetero_atoms += hetero_atoms
            if sum_fragments_heavy_atoms > 0:  
                normalized_value = sum_fragments_hetero_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio.append(normalized_value)
        return E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio
    
    def get_E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio(self):
        E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_hetero_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1: 
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        hetero_atoms = Chem.rdMolDescriptors.CalcNumHeteroatoms(fragment_mol)
                        sum_peripheral_hetero_atoms += hetero_atoms
            if sum_peripheral_heavy_atoms > 0:  
                normalized_value = sum_peripheral_hetero_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio.append(normalized_value)
        return E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio

    def get_E03_Substituent_N_to_O_Ratio(self):
        E03_Substituent_N_to_O_Ratio = []
        for fragments in tqdm(self.fragment_smiles):
            num_substituent_nitrogens = 0
            num_substituent_oxygens = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    if HeavyAtomCount(fragment_mol) >= 2:
                        for atom in fragment_mol.GetAtoms():
                            atomic_num = atom.GetAtomicNum()
                            if atomic_num == 7:  
                                num_substituent_nitrogens += 1
                            elif atomic_num == 8:  
                                num_substituent_oxygens += 1
            ratio_sub_n_to_o = (num_substituent_nitrogens + 1) / (num_substituent_oxygens + 1)
            E03_Substituent_N_to_O_Ratio.append(ratio_sub_n_to_o)
        return E03_Substituent_N_to_O_Ratio
    
    def get_E04_Peripheral_N_to_O_Ratio(self):
        E04_Peripheral_N_to_O_Ratio = []
        for fragments in tqdm(self.fragment_smiles):
            num_peripheral_nitrogens = 0
            num_peripheral_oxygens = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    if HeavyAtomCount(fragment_mol) == 1:
                        for atom in fragment_mol.GetAtoms():
                            atomic_num = atom.GetAtomicNum()
                            if atomic_num == 7:  
                                num_peripheral_nitrogens += 1
                            elif atomic_num == 8:  
                                num_peripheral_oxygens += 1
            ratio_periph_n_to_o = (num_peripheral_nitrogens + 1) / (num_peripheral_oxygens + 1)
            E04_Peripheral_N_to_O_Ratio.append(ratio_periph_n_to_o)
        return E04_Peripheral_N_to_O_Ratio
    
    def get_E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio(self):
        E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_oxygen_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 8: 
                                sum_fragments_oxygen_atoms += 1
            if sum_fragments_heavy_atoms > 0:  
                normalized_value = sum_fragments_oxygen_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio.append(normalized_value)
        return E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio
    
    def get_E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio(self):
        E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_oxygen_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 8: 
                                sum_peripheral_oxygen_atoms += 1
            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_oxygen_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio.append(normalized_value)
        return E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio

    def get_E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio(self):
        E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_n_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 7:  
                                sum_fragments_n_atoms += 1
            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_n_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio.append(normalized_value)
        return E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio
    
    def get_E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio(self):
        E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_n_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 7:  
                                sum_peripheral_n_atoms += 1
            if sum_peripheral_heavy_atoms > 0:
                normalized_value = sum_peripheral_n_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio.append(normalized_value)
        return E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio

    def get_E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio(self):
        E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_p_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 15:  
                                sum_fragments_p_atoms += 1
            if sum_fragments_heavy_atoms > 0:  
                normalized_value = sum_fragments_p_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio.append(normalized_value)
        return E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio
    
    def get_E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio(self):
        E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_p_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 15:  
                                sum_peripheral_p_atoms += 1
            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_p_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio.append(normalized_value)
        return E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio
    
    def get_E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio(self):
        E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_s_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 16:  
                                sum_fragments_s_atoms += 1
            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_s_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio.append(normalized_value)
        return E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio
    
    def get_E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio(self):
        E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_s_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 16:  
                                sum_peripheral_s_atoms += 1
            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_s_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio.append(normalized_value)
        return E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio

    def get_E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio(self):
        E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_f_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 9:  
                                sum_fragments_f_atoms += 1
            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_f_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio.append(normalized_value)
        return E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio
    
    def get_E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio(self):
        E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_f_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 9:  
                                sum_peripheral_f_atoms += 1
            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_f_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio.append(normalized_value)
        return E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio
    
    def get_E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio(self):
        E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_cl_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 17:  
                                sum_fragments_cl_atoms += 1
            if sum_fragments_heavy_atoms > 0:  
                normalized_value = sum_fragments_cl_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio.append(normalized_value)
        return E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio
    
    def get_E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio(self):
        E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_cl_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 17: 
                                sum_peripheral_cl_atoms += 1
            if sum_peripheral_heavy_atoms > 0:  
                normalized_value = sum_peripheral_cl_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio.append(normalized_value)
        return E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio
    


    def calculate_all_group_e(self):
        """Calculate all Group E descriptors and return as a DataFrame"""
        results = pd.DataFrame({
          "E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio": self.get_E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio(),
          "E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio": self.get_E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio(),
          "E03_Substituent_N_to_O_Ratio": self.get_E03_Substituent_N_to_O_Ratio(),
          "E04_Peripheral_N_to_O_Ratio": self.get_E04_Peripheral_N_to_O_Ratio(),
          "E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio": self.get_E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio(),
          "E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio": self.get_E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio(),
          "E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio": self.get_E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio(),
          "E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio": self.get_E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio(),
          "E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio": self.get_E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio(),
          "E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio": self.get_E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio(),
          "E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio": self.get_E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio(),
          "E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio": self.get_E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio(),
          "E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio": self.get_E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio(),
          "E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio": self.get_E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio(),
          "E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio": self.get_E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio(),
          "E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio": self.get_E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio(),


        })
        return results    