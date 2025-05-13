# Group D：Regarding the Macrocycle Substituents, Following Whitty's Paper 
from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem.Lipinski import HeavyAtomCount
from rdkit.Chem import Descriptors
from .base import _get_macrocycle_ring_mol_2
import pandas as pd

from .base import MacrocycleCalculator
class GroupD(MacrocycleCalculator):
    def get_D01_Num_Large_Substituents(self):
        D01_Num_Large_Substituents = []
        for fragments in tqdm(self.fragment_smiles):
            large_substituents = []
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 5:
                        large_substituents.append(substituent_atoms)
            count_LargeSubs = len(large_substituents)
            D01_Num_Large_Substituents.append(count_LargeSubs)
        return D01_Num_Large_Substituents
    
    def get_D02_Num_Small_Substituents(self):
        D02_Small_Substituents = []
        for fragments in tqdm(self.fragment_smiles):
            small_substituents = []
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if 2 <= substituent_atoms <= 4:
                        small_substituents.append(substituent_atoms)
            count_SmallSubs = len(small_substituents)
            D02_Small_Substituents.append(count_SmallSubs)
        return D02_Small_Substituents
    
    def get_D03_Normalised_Sub_HA(self):
        D03_Normalised_Sub_HAs = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:  
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2 : 
                        sum_fragments_heavy_atoms += substituent_atoms
            if self.HA[i] > 0: 
                normalized_value = sum_fragments_heavy_atoms / self.HA[i]
            else:
                normalized_value = 0
            D03_Normalised_Sub_HAs.append(normalized_value)
        return D03_Normalised_Sub_HAs
    
    def get_D04_Normalised_Num_Sub_MRS(self):
        """Total Number of Sub over MRS"""
        D04_Normalised_Num_Sub_MRSs = []
        for i, (fragments, ring_size) in enumerate(tqdm(zip(self.fragment_smiles, self.ring_size))):
            substituents_count = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:
                        substituents_count += 1
            if ring_size > 0:  
                normalised_num_sub_mrs = substituents_count / ring_size
            else:
                normalised_num_sub_mrs = 0
            D04_Normalised_Num_Sub_MRSs.append(normalised_num_sub_mrs)
        return D04_Normalised_Num_Sub_MRSs
    
    def get_D05_Normalised_Num_Periph_MRS (self):
        
        """Total Number of Periph over MRS"""
        D05_Normalised_Num_Periph_MRSs = []
        for i, (fragments, ring_size) in enumerate(tqdm(zip(self.fragment_smiles, self.ring_size))):
            peripheral_count = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms == 1:
                        peripheral_count += 1
            if ring_size > 0:  
                normalised_num_sub_mrs = peripheral_count / ring_size
            else:
                normalised_num_sub_mrs = 0
            D05_Normalised_Num_Periph_MRSs.append(normalised_num_sub_mrs)
        return D05_Normalised_Num_Periph_MRSs
    
    def get_D06_Ratio_Sub_N_to_O(self):
        D06_Ratio_Sub_N_to_Os = []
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
            D06_Ratio_Sub_N_to_Os.append(ratio_sub_n_to_o)
        return D06_Ratio_Sub_N_to_Os
    def get_D07_Ratio_Periph_N_to_O(self):
        D07_Ratio_Periph_N_to_Os = []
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
            D07_Ratio_Periph_N_to_Os.append(ratio_periph_n_to_o)
        return D07_Ratio_Periph_N_to_Os
    
    def get_D08_Substituent_Fsp3(self):
        """
        Calculate the Substituent Fsp3: Fraction of substituent carbons that are sp3 hybridized
        Returns:
            list: List of Substituent Fsp3 values for each molecule
        """
        D08_Substituent_Fsp3 = []
        for fragments in tqdm(self.fragment_smiles):
            num_substituent_carbons = 0
            num_substituent_sp3_carbons = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    # Consider only substituents (fragments with at least 2 heavy atoms)
                    if HeavyAtomCount(fragment_mol) >= 2:
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetSymbol() == 'C':
                                num_substituent_carbons += 1
                                if atom.GetHybridization() == Chem.HybridizationType.SP3:
                                    num_substituent_sp3_carbons += 1
            # Calculate the fraction of sp3 carbons in substituents
            if num_substituent_carbons == 0:
                substituent_fsp3 = 0
            else:
                substituent_fsp3 = num_substituent_sp3_carbons / num_substituent_carbons
            D08_Substituent_Fsp3.append(substituent_fsp3)
        return D08_Substituent_Fsp3
    def get_D09_Max_Substituent_Size(self):
        """Calculate the number of heavy atoms in the largest substituent."""
        D09_Max_Substituent_Size = []
        for fragments in tqdm(self.fragment_smiles):
            max_size = 0
            if fragments:  # If there are substituents
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                if substituent_sizes:
                    max_size = max(substituent_sizes)
            D09_Max_Substituent_Size.append(max_size)
        return D09_Max_Substituent_Size
    def get_D10_Min_Substituent_Size(self):
        """Calculate the number of heavy atoms in the smallest substituent."""
        D10_Min_Substituent_Size = []
        
        for fragments in tqdm(self.fragment_smiles):
            min_size = 0
            if fragments:  # If there are substituents(Not Periphral)
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                
                if substituent_sizes:
                    min_size = min(substituent_sizes)
                    
            D10_Min_Substituent_Size.append(min_size)
        
        return D10_Min_Substituent_Size
    
    def get_D11_Mean_Substituent_Size(self):
        """Calculate the average number of heavy atoms across all substituents."""
        D11_Mean_Substituent_Size = []
        
        for fragments in tqdm(self.fragment_smiles):
            mean_size = 0
            if fragments:  # If there are substituents
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                
                if substituent_sizes:
                    mean_size = sum(substituent_sizes) / len(substituent_sizes)
                    
            D11_Mean_Substituent_Size.append(mean_size)
        
        return D11_Mean_Substituent_Size
    
    def get_D12_Substituent_Size_StdDev(self):
        """Calculate the standard deviation of substituent sizes."""
        D12_Substituent_Size_StdDev = []
        
        for fragments in tqdm(self.fragment_smiles):
            std_dev = 0
            if fragments and len(fragments) >= 2:  # Need at least 2 substituents for std dev
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                
                if len(substituent_sizes) >= 2:
                    # Calculate population standard deviation
                    mean = sum(substituent_sizes) / len(substituent_sizes)
                    variance = sum((x - mean) ** 2 for x in substituent_sizes) / len(substituent_sizes)
                    std_dev = variance ** 0.5
                    
            D12_Substituent_Size_StdDev.append(std_dev)
        
        return D12_Substituent_Size_StdDev
    
    def get_D13_Substituent_Size_CV(self):
        """Calculate the coefficient of variation (CV) of substituent sizes."""
        D13_Substituent_Size_CV = []
        
        for fragments in tqdm(self.fragment_smiles):
            cv = 0
            if fragments and len(fragments) >= 2:  # Need at least 2 substituents for CV
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                
                if substituent_sizes:
                    mean = sum(substituent_sizes) / len(substituent_sizes)
                    if mean > 0 and len(substituent_sizes) >= 2:
                        variance = sum((x - mean) ** 2 for x in substituent_sizes) / len(substituent_sizes)
                        std_dev = variance ** 0.5
                        cv = std_dev / mean
                    
            D13_Substituent_Size_CV.append(cv)
        
        return D13_Substituent_Size_CV
    
    def get_D14_Sub_Flexibility_Fraction (self):
        '''
        subFlexibility = ((numRotatableBonds)+1)/(HA-N-numPeripheralAtoms+1)
        '''
        D14_Sub_Flexibility_Fraction = []
        for mol, ha, ring_size, fragments in tqdm (zip(self.mols,
                                                        self.HA, 
                                                        self.ring_size, 
                                                        self.fragment_smiles)):
            peripheral_count = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms == 1:
                        peripheral_count += 1
            
            subFlexibility = (Descriptors.NumRotatableBonds(mol)+1)/(ha-ring_size-peripheral_count+1)
            D14_Sub_Flexibility_Fraction.append(subFlexibility)
        
        return D14_Sub_Flexibility_Fraction
    
    def get_D15_Sub_RigidB(self):
        '''
        Count the non-rotatable bonds linking the macrocycle ring and fragment.
        Calculated as total bonds between macrocycle and fragments minus rotatable bonds.
        '''
        D15_Sub_RigidB = []
        for mol in tqdm(self.mols):
            # Get the macrocycle ring atoms
            _, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)
            macrocycle_atoms_set = set(macrocycle_atoms)
            # Count the total number of bonds between ring and fragments
            total_link_count = 0
            # Count the number of rotatable bonds between ring and fragments
            rotatable_count = 0
            for bond in mol.GetBonds():
                begin_idx = bond.GetBeginAtomIdx()
                end_idx = bond.GetEndAtomIdx()
                # Check if bond connects ring to non-ring
                if (begin_idx in macrocycle_atoms_set and end_idx not in macrocycle_atoms_set) or \
                   (end_idx in macrocycle_atoms_set and begin_idx not in macrocycle_atoms_set):
                    # Count total links
                    total_link_count += 1
                    # Check if the bond is rotatable
                    if bond.GetBondType() == Chem.BondType.SINGLE and \
                       not bond.IsInRing() and \
                       not (mol.GetAtomWithIdx(begin_idx).GetAtomicNum() == 1 or 
                            mol.GetAtomWithIdx(end_idx).GetAtomicNum() == 1):  # Not to hydrogen
                        rotatable_count += 1
            # Rigid bonds = total bonds - rotatable bonds
            rigid_count = total_link_count - rotatable_count
            D15_Sub_RigidB.append(rigid_count)
        return D15_Sub_RigidB
    
    def get_D16_Max_Gap_Size(self):
        """Calculate maximum Gap Size between substituted atoms on the macrocycle"""
        D16_Max_Gap_Size = []
        for gaps in tqdm(self.gap_sizes):
            if gaps and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if valid_gaps:
                    max_gap = max(valid_gaps)
                    D16_Max_Gap_Size.append(max_gap)
                else:
                    D16_Max_Gap_Size.append(0)
            else:
                D16_Max_Gap_Size.append(0)
        return D16_Max_Gap_Size
    def get_D17_Min_Gap_Size(self):
        """Calculate minimum Gap Size between substituted atoms on the macrocycle"""
        D17_Min_Gap_Size = []
        for gaps in tqdm(self.gap_sizes):
            if gaps and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if valid_gaps:
                    min_gap = min(valid_gaps)
                    D17_Min_Gap_Size.append(min_gap)
                else:
                    D17_Min_Gap_Size.append(0)
            else:
                D17_Min_Gap_Size.append(0)
        return D17_Min_Gap_Size
    def get_D18_Mean_Gap_Size(self):
        """Calculate average Gap Size between substituted atoms on the macrocycle"""
        D18_Mean_Gap_Size = []
        for gaps in tqdm(self.gap_sizes):
            if gaps and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if valid_gaps:
                    mean_gap = sum(valid_gaps) / len(valid_gaps)
                    D18_Mean_Gap_Size.append(mean_gap)
                else:
                    D18_Mean_Gap_Size.append(0)
            else:
                D18_Mean_Gap_Size.append(0)
        return D18_Mean_Gap_Size
    def get_D19_Gap_Size_StdDev(self):
        """Calculate standard deviation of Gap Sizes on the macrocycle"""
        D19_Gap_Size_StdDev = []
        for gaps in tqdm(self.gap_sizes):
            if gaps and len(gaps) >= 2 and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if len(valid_gaps) >= 2:
                    mean = sum(valid_gaps) / len(valid_gaps)
                    variance = sum((x - mean) ** 2 for x in valid_gaps) / len(valid_gaps)
                    std_dev = variance ** 0.5
                    D19_Gap_Size_StdDev.append(std_dev)
                else:
                    D19_Gap_Size_StdDev.append(0)
            else:
                D19_Gap_Size_StdDev.append(0)
        return D19_Gap_Size_StdDev
    def get_D20_Gap_Size_CV(self):
        """Calculate coefficient of variation for Gap Sizes on the macrocycle"""
        D20_Gap_Size_CV = []
        for gaps in tqdm(self.gap_sizes):
            if gaps and len(gaps) >= 2 and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if len(valid_gaps) >= 2:
                    mean = sum(valid_gaps) / len(valid_gaps)
                    if mean > 0:
                        variance = sum((x - mean) ** 2 for x in valid_gaps) / len(valid_gaps)
                        std_dev = variance ** 0.5
                        cv = std_dev / mean
                        D20_Gap_Size_CV.append(cv)
                    else:
                        D20_Gap_Size_CV.append(0)
                else:
                    D20_Gap_Size_CV.append(0)
            else:
                D20_Gap_Size_CV.append(0)
        return D20_Gap_Size_CV
    
    def calculate_all_group_d(self):
        """Calculate all Group D descriptors and return as a DataFrame"""
        print("Calculating Group D descriptors...")
        results = pd.DataFrame({
            "D01_Num_Large_Substituents": self.get_D01_Num_Large_Substituents(),
            "D02_Num_Small_Substituents": self.get_D02_Num_Small_Substituents(),
            "D03_Normalised_Sub_HA": self.get_D03_Normalised_Sub_HA(),
            "D04_Normalised_Num_Sub_MRS": self.get_D04_Normalised_Num_Sub_MRS(),
            "D05_Normalised_Num_Periph_MRS": self.get_D05_Normalised_Num_Periph_MRS(),
            "D06_Ratio_Sub_N_to_O": self.get_D06_Ratio_Sub_N_to_O(),    
            "D07_Ratio_Periph_N_to_O": self.get_D07_Ratio_Periph_N_to_O(),
            "D08_Substituent_Fsp3": self.get_D08_Substituent_Fsp3(),
            "D09_Max_Substituent_Size": self.get_D09_Max_Substituent_Size(),
            "D10_Min_Substituent_Size": self.get_D10_Min_Substituent_Size(),
            "D11_Mean_Substituent_Size": self.get_D11_Mean_Substituent_Size(),
            "D12_Substituent_Size_StdDev": self.get_D12_Substituent_Size_StdDev(),
            "D13_Substituent_Size_CV": self.get_D13_Substituent_Size_CV(),
            "D14_Sub_Flexibility_Fraction": self.get_D14_Sub_Flexibility_Fraction(),
            "D15_Sub_RigidB": self.get_D15_Sub_RigidB(),
            "D16_Max_Gap_Size": self.get_D16_Max_Gap_Size(),
            "D17_Min_Gap_Size": self.get_D17_Min_Gap_Size(),
            "D18_Mean_Gap_Size": self.get_D18_Mean_Gap_Size(),
            "D19_Gap_Size_StdDev": self.get_D19_Gap_Size_StdDev(),
            "D20_Gap_Size_CV": self.get_D20_Gap_Size_CV(),
        })
        print("Group D calculations complete!")
        return results