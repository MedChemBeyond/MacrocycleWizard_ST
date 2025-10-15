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
    def get_E01_SubHetero_over_SubHA(self):
        E01_SubHetero_over_SubHA = []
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
            E01_SubHetero_over_SubHA.append(normalized_value)
        return E01_SubHetero_over_SubHA
    
    def get_E02_PeriphHetero_over_PeriphHA(self):
        E02_PeriphHetero_over_PeriphHA = []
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
            E02_PeriphHetero_over_PeriphHA.append(normalized_value)
        return E02_PeriphHetero_over_PeriphHA

    def get_E03_Ratio_Sub_N_to_O(self):
        E03_Ratio_Sub_N_to_Os = []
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
            E03_Ratio_Sub_N_to_Os.append(ratio_sub_n_to_o)
        return E03_Ratio_Sub_N_to_Os
    
    def get_E04_Ratio_Periph_N_to_O(self):
        E04_Ratio_Periph_N_to_Os = []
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
            E04_Ratio_Periph_N_to_Os.append(ratio_periph_n_to_o)
        return E04_Ratio_Periph_N_to_Os
    
    def get_E05_SubO_over_SubHA(self):
        E05_SubO_over_SubHA = []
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
            E05_SubO_over_SubHA.append(normalized_value)
        return E05_SubO_over_SubHA
    
    def get_E06_PeriphO_over_PeriphHA(self):
        E06_PeriphO_over_PeriphHA = []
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
            E06_PeriphO_over_PeriphHA.append(normalized_value)
        return E06_PeriphO_over_PeriphHA

    def get_E07_SubN_over_SubHA(self):
        E07_SubN_over_SubHA = []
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
            E07_SubN_over_SubHA.append(normalized_value)
        return E07_SubN_over_SubHA
    
    def get_E08_PeriphN_over_PeriphHA(self):
        E08_PeriphN_over_PeriphHA = []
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
            E08_PeriphN_over_PeriphHA.append(normalized_value)
        return E08_PeriphN_over_PeriphHA

    def get_E09_SubP_over_SubHA(self):
        E09_SubP_over_SubHA = []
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
            E09_SubP_over_SubHA.append(normalized_value)
        return E09_SubP_over_SubHA
    
    def get_E10_PeriphP_over_PeriphHA(self):
        E10_PeriphP_over_PeriphHA = []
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
            E10_PeriphP_over_PeriphHA.append(normalized_value)
        return E10_PeriphP_over_PeriphHA
    
    def get_E11_SubS_over_SubHA(self):
        E11_SubS_over_SubHA = []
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
            E11_SubS_over_SubHA.append(normalized_value)
        return E11_SubS_over_SubHA
    
    def get_E12_PeriphS_over_PeriphHA(self):
        E12_PeriphS_over_PeriphHA = []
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
            E12_PeriphS_over_PeriphHA.append(normalized_value)
        return E12_PeriphS_over_PeriphHA

    def get_E13_SubF_over_SubHA(self):
        E13_SubF_over_SubHA = []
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
            E13_SubF_over_SubHA.append(normalized_value)
        return E13_SubF_over_SubHA
    
    def get_E14_PeriphF_over_PeriphHA(self):
        E14_PeriphF_over_PeriphHA = []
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
            E14_PeriphF_over_PeriphHA.append(normalized_value)
        return E14_PeriphF_over_PeriphHA
    
    def get_E15_SubCl_over_SubHA(self):
        E15_SubCl_over_SubHA = []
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
            E15_SubCl_over_SubHA.append(normalized_value)
        return E15_SubCl_over_SubHA
    
    def get_E16_PeriphCl_over_PeriphHA(self):
        E16_PeriphCl_over_PeriphHA = []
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
            E16_PeriphCl_over_PeriphHA.append(normalized_value)
        return E16_PeriphCl_over_PeriphHA
    
    def calculate_all_group_e(self):
        """Calculate all Group E descriptors and return as a DataFrame"""
        results = pd.DataFrame({
            "E01_SubHetero_over_SubHA": self.get_E01_SubHetero_over_SubHA(),
            "E02_PeriphHetero_over_PeriphHA": self.get_E02_PeriphHetero_over_PeriphHA(),
            "E03_Ratio_Sub_N_to_O": self.get_E03_Ratio_Sub_N_to_O(),
            "E04_Ratio_Periph_N_to_O": self.get_E04_Ratio_Periph_N_to_O(),
            "E05_SubO_over_SubHA": self.get_E05_SubO_over_SubHA(),
            "E06_PeriphO_over_PeriphHA": self.get_E06_PeriphO_over_PeriphHA(),
            "E07_SubN_over_SubHA": self.get_E07_SubN_over_SubHA(),
            "E08_PeriphN_over_PeriphHA": self.get_E08_PeriphN_over_PeriphHA(),
            "E09_SubP_over_SubHA": self.get_E09_SubP_over_SubHA(),
            "E10_PeriphP_over_PeriphHA": self.get_E10_PeriphP_over_PeriphHA(),
            "E11_SubS_over_SubHA": self.get_E11_SubS_over_SubHA(),
            "E12_PeriphS_over_PeriphHA": self.get_E12_PeriphS_over_PeriphHA(),
            "E13_SubF_over_SubHA": self.get_E13_SubF_over_SubHA(),  
            "E14_PeriphF_over_PeriphHA": self.get_E14_PeriphF_over_PeriphHA(),
            "E15_SubCl_over_SubHA": self.get_E15_SubCl_over_SubHA(),
            "E16_PeriphCl_over_PeriphHA": self.get_E16_PeriphCl_over_PeriphHA()
        })
        return results    