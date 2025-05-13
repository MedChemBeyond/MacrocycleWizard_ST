# Group E：Here is some the heteroatmos group related MolD
from tqdm import tqdm
from rdkit import Chem
from .base import MacrocycleCalculator
from rdkit.Chem.Lipinski import HeavyAtomCount
import pandas as pd
"""
I know some of them have already caclulated before, in group C
but here we followed Whitty's MolD, the users can decide which MolDs to keep 
"""    
class GroupE(MacrocycleCalculator):
    def get_E01_Ring_Oxygens_Normalised(self):
        """The ratio of oxygen atoms in the macrocycle ring to ring size in the molecule"""
        E01_Ring_Oxygens_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)  # 8是氧的原子序数
            oxygen_normalised = Ring_Oxygen / ring_size
            E01_Ring_Oxygens_Normalised.append(oxygen_normalised)
        return E01_Ring_Oxygens_Normalised
    
    def get_E02_Total_Oxygens_Normalised(self):
        E02_Total_Oxygens_Normalised = []
        for mol,ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)
            oxygen_normalised =Oxygen/ha
            E02_Total_Oxygens_Normalised.append(oxygen_normalised)
        return E02_Total_Oxygens_Normalised
    
    def get_E03_Ring_Nitrogens_Normalised(self):
        """The ratio of nitrogen atoms in the macrocycle ring to ring size in the molecule"""
        E03_Ring_Nitrogens_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)  # 7是氮的原子序数
            nitrogen_normalised = Ring_Nitrogen / ring_size
            E03_Ring_Nitrogens_Normalised.append(nitrogen_normalised)
        return E03_Ring_Nitrogens_Normalised
    def get_E04_Total_Nitrogens_Normalised(self):
        E04_Total_Nitrogens_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)
            nitrogen_normalised = Nitrogen / ha
            E04_Total_Nitrogens_Normalised.append(nitrogen_normalised)
        return E04_Total_Nitrogens_Normalised
    def get_E05_Ring_Sulfurs_Normalised(self):
        """The ratio of sulfur atoms in the macrocycle ring to ring size in the molecule"""
        E05_Ring_Sulfurs_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Sulfur = sum(1 for atom in atoms if atom.GetAtomicNum() == 16)  # 16是硫的原子序数
            sulfur_normalised = Ring_Sulfur / ring_size
            E05_Ring_Sulfurs_Normalised.append(sulfur_normalised)
        return E05_Ring_Sulfurs_Normalised
    def get_E06_Total_Sulfurs_Normalised(self):
        E06_Total_Sulfurs_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Sulfur = sum(1 for atom in atoms if atom.GetAtomicNum() == 16)
            sulfur_normalised = Sulfur / ha
            E06_Total_Sulfurs_Normalised.append(sulfur_normalised)
        return E06_Total_Sulfurs_Normalised
    def get_E07_Ring_Phosphorus_Normalised(self):
        """The ratio of phosphorus atoms in the macrocycle ring to ring size in the molecule"""
        E07_Ring_Phosphorus_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Phosphorus = sum(1 for atom in atoms if atom.GetAtomicNum() == 15)  # 15是磷的原子序数
            phosphorus_normalised = Ring_Phosphorus / ring_size
            E07_Ring_Phosphorus_Normalised.append(phosphorus_normalised)
        return E07_Ring_Phosphorus_Normalised
    def get_E08_Total_Phosphorus_Normalised(self):
        E08_Total_Phosphorus_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Phosphorus = sum(1 for atom in atoms if atom.GetAtomicNum() == 15)
            phosphorus_normalised = Phosphorus / ha
            E08_Total_Phosphorus_Normalised.append(phosphorus_normalised)
        return E08_Total_Phosphorus_Normalised
    
    def get_E09_Ring_Selenium_Normalised(self):
        """The ratio of selenium atoms in the macrocycle ring to ring size in the molecule"""
        E09_Ring_Selenium_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Selenium = sum(1 for atom in atoms if atom.GetAtomicNum() == 34)  # 34是硒的原子序数
            selenium_normalised = Ring_Selenium / ring_size
            E09_Ring_Selenium_Normalised.append(selenium_normalised)
        return E09_Ring_Selenium_Normalised
    def get_E10_Total_Selenium_Normalised(self):
        E10_Total_Selenium_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Selenium = sum(1 for atom in atoms if atom.GetAtomicNum() == 34)
            selenium_normalised = Selenium / ha
            E10_Total_Selenium_Normalised.append(selenium_normalised)
        return E10_Total_Selenium_Normalised
    
    def get_E11_Ring_Nitrogens_over_Oxygens(self):
        """Calculate the ratio of N atoms in ring over O atoms in Ring"""
        E11_Ring_Nitrogens_over_Oxygens = []
        for ring_mol in tqdm(self.ring_mol_stripped):
            atoms = ring_mol.GetAtoms()
            Ring_Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)  # 7是氮的原子序数
            Ring_Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)  # 8是氧的原子序数
            nitrogen_over_oxygen = (Ring_Nitrogen + 1) / (Ring_Oxygen + 1)
            E11_Ring_Nitrogens_over_Oxygens.append(nitrogen_over_oxygen)
        return E11_Ring_Nitrogens_over_Oxygens
    
    def get_E12_SubO_over_SubHA(self):
        E12_SubO_over_SubHA = []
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
            E12_SubO_over_SubHA.append(normalized_value)
        return E12_SubO_over_SubHA
    def get_E13_PeriphO_over_PeriphHA(self):
        E13_PeriphO_over_PeriphHA = []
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
            E13_PeriphO_over_PeriphHA.append(normalized_value)
        return E13_PeriphO_over_PeriphHA
    def get_E14_SubF_over_SubHA(self):
        E14_SubF_over_SubHA = []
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
            E14_SubF_over_SubHA.append(normalized_value)
        return E14_SubF_over_SubHA
    def get_E15_PeriphF_over_PeriphHA(self):
        E15_PeriphF_over_PeriphHA = []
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
            E15_PeriphF_over_PeriphHA.append(normalized_value)
        return E15_PeriphF_over_PeriphHA
    def get_E16_SubCl_over_SubHA(self):
        E16_SubCl_over_SubHA = []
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
            E16_SubCl_over_SubHA.append(normalized_value)
        return E16_SubCl_over_SubHA
    def get_E17_PeriphCl_over_PeriphHA(self):
        E17_PeriphCl_over_PeriphHA = []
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
            E17_PeriphCl_over_PeriphHA.append(normalized_value)
        return E17_PeriphCl_over_PeriphHA
    def get_E18_SubBr_over_SubHA(self):
        E18_SubBr_over_SubHA = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_br_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 35: 
                                sum_fragments_br_atoms += 1
            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_br_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E18_SubBr_over_SubHA.append(normalized_value)
        return E18_SubBr_over_SubHA
    def get_E19_PeriphBr_over_PeriphHA(self):
        E19_PeriphBr_over_PeriphHA = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_br_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 35: 
                                sum_peripheral_br_atoms += 1
            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_br_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E19_PeriphBr_over_PeriphHA.append(normalized_value)
        return E19_PeriphBr_over_PeriphHA
    def get_E20_SubN_over_SubHA(self):
        E20_SubN_over_SubHA = []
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
            E20_SubN_over_SubHA.append(normalized_value)
        return E20_SubN_over_SubHA
    def get_E21_PeriphN_over_PeriphHA(self):
        E21_PeriphN_over_PeriphHA = []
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
            E21_PeriphN_over_PeriphHA.append(normalized_value)
        return E21_PeriphN_over_PeriphHA
    def get_E22_SubP_over_SubHA(self):
        E22_SubP_over_SubHA = []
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
            E22_SubP_over_SubHA.append(normalized_value)
        return E22_SubP_over_SubHA
    def get_E23_PeriphP_over_PeriphHA(self):
        E23_PeriphP_over_PeriphHA = []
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
            E23_PeriphP_over_PeriphHA.append(normalized_value)
        return E23_PeriphP_over_PeriphHA
    def get_E24_SubSe_over_SubHA(self):
        E24_SubSe_over_SubHA = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_se_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 34:  
                                sum_fragments_se_atoms += 1
            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_se_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0
            E24_SubSe_over_SubHA.append(normalized_value)
        return E24_SubSe_over_SubHA
    def get_E25_PeriphSe_over_PeriphHA(self):
        E25_PeriphSe_over_PeriphHA = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_se_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 34:  
                                sum_peripheral_se_atoms += 1
            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_se_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0
            E25_PeriphSe_over_PeriphHA.append(normalized_value)
        return E25_PeriphSe_over_PeriphHA
    def get_E26_SubHetero_over_SubHA(self):
        E26_SubHetero_over_SubHA = []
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
            E26_SubHetero_over_SubHA.append(normalized_value)
        return E26_SubHetero_over_SubHA
    def get_E27_PeriphHetero_over_PeriphHA(self):
        E27_PeriphHetero_over_PeriphHA = []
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
            E27_PeriphHetero_over_PeriphHA.append(normalized_value)
        return E27_PeriphHetero_over_PeriphHA
    
    def get_E28_rComplxHet(self):
        """
        Calculate Ring Complexity with heteroatoms (rComplxHet).
        
        Formula:
        rComplxHet = [2(rC) - rCH + rN - rNH + r(S=O)] / [2(rC + rS) + rN]
        
        Where:
        - rC: Number of carbon atoms in the main macrocycle ring
        - rN: Number of nitrogen atoms in the main macrocycle ring
        - rS: Number of sulfur atoms in the main macrocycle ring
        - rCH: Number of C-H bonds in the main macrocycle ring (explicit and implicit)
        - rNH: Number of N-H bonds in the main macrocycle ring
        - r(S=O): Number of S=O bonds in the main macrocycle ring
        """
        E28_rComplxHet = []
        
        for mol in tqdm(self.mols):
            mol = Chem.AddHs(mol)
            #AllChem.EmbedMolecule(mol)
            rings = mol.GetRingInfo().AtomRings()
            largest_ring = max(rings, key=len)
            ring_atoms_idx = set(largest_ring)
            num_MC_carbons = 0
            num_MC_nitrogens = 0
            num_MC_sulfurs = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                atomic_num = atom.GetAtomicNum()
                if atomic_num == 6:  
                    num_MC_carbons += 1
                elif atomic_num == 7:  
                    num_MC_nitrogens += 1
                elif atomic_num == 16:  
                    num_MC_sulfurs += 1
            num_MC_carbon_H_bonds = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                if atom.GetAtomicNum() == 6:  
                    neighbors = [neigh for neigh in atom.GetNeighbors()]
                    num_h_neighbors = sum(1 for neigh in neighbors if neigh.GetAtomicNum() == 1)
                    num_MC_carbon_H_bonds += num_h_neighbors
            num_MC_nitrogen_H_bonds = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                if atom.GetAtomicNum() == 7:  
                    neighbors = [neigh for neigh in atom.GetNeighbors()]
                    num_h_neighbors = sum(1 for neigh in neighbors if neigh.GetAtomicNum() == 1)
                    num_MC_nitrogen_H_bonds += num_h_neighbors
            num_MC_sulfur_O_bonds = 0
            if num_MC_sulfurs > 0:
                s_o_pattern = Chem.MolFromSmarts('[#16]=O')
                matches = mol.GetSubstructMatches(s_o_pattern)
                for match in matches:
                    sulfur_idx = match[0]  
                    if sulfur_idx in ring_atoms_idx:
                        #print(f"  Found S=O bond with ring sulfur at index {sulfur_idx}")
                        num_MC_sulfur_O_bonds += 1    
            numerator = (2 * num_MC_carbons) - num_MC_carbon_H_bonds + \
                        (num_MC_nitrogens) - num_MC_nitrogen_H_bonds + \
                        num_MC_sulfur_O_bonds
            denominator = (2 * num_MC_carbons) + num_MC_nitrogens + (2 * num_MC_sulfurs)
            if denominator != 0:
                ring_complexity = numerator / denominator
            else:
                 ring_complexity = 0
            
            E28_rComplxHet.append(ring_complexity)
        return E28_rComplxHet
    
    def calculate_all_group_e(self):
        """Calculate all Group E descriptors and return as a DataFrame"""
        print("Calculating Group E descriptors...")
        results = pd.DataFrame({
            "E01_Ring_Oxygens_Normalised": self.get_E01_Ring_Oxygens_Normalised(),
            "E02_Total_Oxygens_Normalised": self.get_E02_Total_Oxygens_Normalised(),
            "E03_Ring_Nitrogens_Normalised": self.get_E03_Ring_Nitrogens_Normalised(),
            "E04_Total_Nitrogens_Normalised": self.get_E04_Total_Nitrogens_Normalised(),
            "E05_Ring_Sulfurs_Normalised": self.get_E05_Ring_Sulfurs_Normalised(),
            "E06_Total_Sulfurs_Normalised": self.get_E06_Total_Sulfurs_Normalised(),
            "E07_Ring_Phosphorus_Normalised": self.get_E07_Ring_Phosphorus_Normalised(),    
            "E08_Total_Phosphorus_Normalised": self.get_E08_Total_Phosphorus_Normalised(),
            "E09_Ring_Selenium_Normalised": self.get_E09_Ring_Selenium_Normalised(),
            "E10_Total_Selenium_Normalised": self.get_E10_Total_Selenium_Normalised(),
            "E11_Ring_Nitrogens_over_Oxygens": self.get_E11_Ring_Nitrogens_over_Oxygens(),
            "E12_SubO_over_SubHA": self.get_E12_SubO_over_SubHA(),
            "E13_PeriphO_over_PeriphHA": self.get_E13_PeriphO_over_PeriphHA(),
            "E14_SubF_over_SubHA": self.get_E14_SubF_over_SubHA(),
            "E15_PeriphF_over_PeriphHA": self.get_E15_PeriphF_over_PeriphHA(),
            "E16_SubCl_over_SubHA": self.get_E16_SubCl_over_SubHA(),
            "E17_PeriphCl_over_PeriphHA": self.get_E17_PeriphCl_over_PeriphHA(),
            "E18_SubBr_over_SubHA": self.get_E18_SubBr_over_SubHA(),
            "E19_PeriphBr_over_PeriphHA": self.get_E19_PeriphBr_over_PeriphHA(),
            "E20_SubN_over_SubHA": self.get_E20_SubN_over_SubHA(),
            "E21_PeriphN_over_PeriphHA": self.get_E21_PeriphN_over_PeriphHA(),
            "E22_SubP_over_SubHA": self.get_E22_SubP_over_SubHA(),
            "E23_PeriphP_over_PeriphHA": self.get_E23_PeriphP_over_PeriphHA(),
            "E24_SubSe_over_SubHA": self.get_E24_SubSe_over_SubHA(),
            "E25_PeriphSe_over_PeriphHA": self.get_E25_PeriphSe_over_PeriphHA(),
            "E26_SubHetero_over_SubHA": self.get_E26_SubHetero_over_SubHA(),
            "E27_PeriphHetero_over_PeriphHA": self.get_E27_PeriphHetero_over_PeriphHA(),
            "E28_rComplxHet": self.get_E28_rComplxHet()

        })
        print("Group E calculations complete!")
        return results