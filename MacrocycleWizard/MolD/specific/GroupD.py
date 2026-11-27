"""MacrocycleWizard/MolD/specific/GroupD.py"""
"""
Group D: Macrocycle Fragment Structure MolDs
"""
from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem.Lipinski import HeavyAtomCount
from rdkit.Chem import Descriptors
from ..base import _get_macrocycle_ring_mol_2
from ..base import MacrocycleCalculator
import pandas as pd 


class GroupD(MacrocycleCalculator):
    def get_D01_Substituent_Fsp3_Ratio(self):
        """
        Calculate the Substituent Fsp3: Fraction of substituent carbons that are sp3 hybridised
        Note: Only considers substituents (fragments with ≥2 heavy atoms)
        Returns:
            list: List of Substituent Fsp3 values for each molecule
        """
        D01_Substituent_Fsp3_Ratio = []
        for fragments in tqdm(self.fragment_smiles):
            num_substituent_carbons = 0
            num_substituent_sp3_carbons = 0
            for frag_smi in fragments:
                frag_mol = Chem.MolFromSmiles(frag_smi)
                if frag_mol:
                    frag_heavy_atoms = HeavyAtomCount(frag_mol)
                    # Only consider substituents (≥2 heavy atoms)
                    if frag_heavy_atoms >= 2:
                        for atom in frag_mol.GetAtoms():
                            if atom.GetSymbol() == 'C':
                                num_substituent_carbons += 1
                                if atom.GetHybridization() == Chem.HybridizationType.SP3:
                                    num_substituent_sp3_carbons += 1
            # Calculate the fraction of sp3 carbons in substituents
            if num_substituent_carbons == 0:
                substituent_fsp3 = 0
            else:
                substituent_fsp3 = num_substituent_sp3_carbons / num_substituent_carbons
            D01_Substituent_Fsp3_Ratio.append(substituent_fsp3)
        return D01_Substituent_Fsp3_Ratio
    
    def get_D02_Substituent_Flexibility_Ratio(self):
            '''
            Calculate substituent flexibility fraction
            Formula: subFlexibility = ((numRotatableBonds)+1)/(HA-N-numPeripheralAtoms+1)
            where N is the macrocycle ring size
            '''
            D02_Substituent_Flexibility_Ratio = []
            for mol, ha, ring_size, fragments in tqdm(zip(self.mols,
                                                            self.HA, 
                                                            self.ring_size, 
                                                            self.fragment_smiles)):
                peripheral_count = 0
                for frag_smi in fragments:
                    frag_mol = Chem.MolFromSmiles(frag_smi)
                    if frag_mol:
                        frag_heavy_atoms = HeavyAtomCount(frag_mol)
                        # Count peripherals (=1 heavy atom)
                        if frag_heavy_atoms == 1:
                            peripheral_count += 1

                denom = ha - ring_size - peripheral_count + 1
                subFlexibility = (Descriptors.NumRotatableBonds(mol) + 1) / denom if (mol is not None and denom > 0) else 0.0
                D02_Substituent_Flexibility_Ratio.append(subFlexibility)

            return D02_Substituent_Flexibility_Ratio
    
    def get_D03_Fragment_Rigid_Bond(self):
        '''
        Count the non-rotatable bonds linking the macrocycle ring and all fragments.
        Calculated as total bonds between macrocycle and fragments minus rotatable bonds.
        '''
        D03_Fragment_Rigid_Bond = []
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
                # Check if bond connects ring to non-ring (i.e., to fragments)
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
            D03_Fragment_Rigid_Bond.append(rigid_count)
        return D03_Fragment_Rigid_Bond
        
    def get_D04_Large_Substituent_Count(self):
        """
        Count the number of large substituents (≥5 heavy atoms)
        """
        D04_Large_Substituent_Count = []
        for fragments in tqdm(self.fragment_smiles):
            large_substituents = []
            for frag_smi in fragments:
                frag_mol = Chem.MolFromSmiles(frag_smi)
                if frag_mol:
                    frag_heavy_atoms = HeavyAtomCount(frag_mol)
                    # Large substituents: ≥5 heavy atoms
                    if frag_heavy_atoms >= 5:
                        large_substituents.append(frag_heavy_atoms)
            count_LargeSubs = len(large_substituents)
            D04_Large_Substituent_Count.append(count_LargeSubs)
        return D04_Large_Substituent_Count
    
    def get_D05_Small_Substituent_Count(self):
        """
        Count the number of small substituents (2-4 heavy atoms)
        """
        D05_Small_Substituent_Count = []
        for fragments in tqdm(self.fragment_smiles):
            small_substituents = []
            for frag_smi in fragments:
                frag_mol = Chem.MolFromSmiles(frag_smi)
                if frag_mol:
                    frag_heavy_atoms = HeavyAtomCount(frag_mol)
                    # Small substituents: 2-4 heavy atoms
                    if 2 <= frag_heavy_atoms <= 4:
                        small_substituents.append(frag_heavy_atoms)
            count_SmallSubs = len(small_substituents)
            D05_Small_Substituent_Count.append(count_SmallSubs)
        return D05_Small_Substituent_Count
    
    def get_D06_Normalised_Substituent_Heavy_Atom(self):
            """
            Calculate normalized substituent heavy atoms
            Formula: (Sum of heavy atoms in all substituents) / (Total heavy atoms)
            Note: Only counts substituents (≥2 heavy atoms)
            """
            D06_Normalised_Substituent_Heavy_Atom = []
            for i, fragments in enumerate(tqdm(self.fragment_smiles)):
                sum_substituent_heavy_atoms = 0
                for frag_smi in fragments:
                    frag_mol = Chem.MolFromSmiles(frag_smi)
                    if frag_mol:  
                        frag_heavy_atoms = HeavyAtomCount(frag_mol)
                        # Only count substituents (≥2 heavy atoms)
                        if frag_heavy_atoms >= 2: 
                            sum_substituent_heavy_atoms += frag_heavy_atoms
                if self.HA[i] > 0: 
                    normalized_value = sum_substituent_heavy_atoms / self.HA[i]
                else:
                    normalized_value = 0
                D06_Normalised_Substituent_Heavy_Atom.append(normalized_value)
            return D06_Normalised_Substituent_Heavy_Atom
    
    def get_D07_Normalised_Substituent_to_Macrocycle_Ring_Size(self):
        """
        Calculate normalized number of substituents
        Formula: (Number of substituents) / (Macrocycle ring size)
        Note: Only counts substituents (≥2 heavy atoms)
        """
        D07_Normalised_Substituent_to_Macrocycle_Ring_Size = []
        for i, (fragments, ring_size) in enumerate(tqdm(zip(self.fragment_smiles, self.ring_size))):
            substituents_count = 0
            for frag_smi in fragments:
                frag_mol = Chem.MolFromSmiles(frag_smi)
                if frag_mol:
                    frag_heavy_atoms = HeavyAtomCount(frag_mol)
                    # Only count substituents (≥2 heavy atoms)
                    if frag_heavy_atoms >= 2:
                        substituents_count += 1
            if ring_size > 0:  
                normalised_num_sub_mrs = substituents_count / ring_size
            else:
                normalised_num_sub_mrs = 0
            D07_Normalised_Substituent_to_Macrocycle_Ring_Size.append(normalised_num_sub_mrs)
        return D07_Normalised_Substituent_to_Macrocycle_Ring_Size
    
    def get_D08_Normalised_Peripheral_to_Macrocycle_Ring_Size(self):
        """
        Calculate normalized number of peripherals
        Formula: (Number of peripherals) / (Macrocycle ring size)
        Note: Only counts peripherals (=1 heavy atom)
        """
        D08_Normalised_Peripheral_to_Macrocycle_Ring_Size = []
        for i, (fragments, ring_size) in enumerate(tqdm(zip(self.fragment_smiles, self.ring_size))):
            peripheral_count = 0
            for frag_smi in fragments:
                frag_mol = Chem.MolFromSmiles(frag_smi)
                if frag_mol:
                    frag_heavy_atoms = HeavyAtomCount(frag_mol)
                    # Only count peripherals (=1 heavy atom)
                    if frag_heavy_atoms == 1:
                        peripheral_count += 1
            if ring_size > 0:  
                normalised_num_periph_mrs = peripheral_count / ring_size
            else:
                normalised_num_periph_mrs = 0
            D08_Normalised_Peripheral_to_Macrocycle_Ring_Size.append(normalised_num_periph_mrs)
        return D08_Normalised_Peripheral_to_Macrocycle_Ring_Size

    def get_D09_Max_Substituent_Size(self):
        """
        Calculate the number of heavy atoms in the largest substituent.
        Note: Only considers substituents (≥2 heavy atoms)
        """
        D09_Max_Substituent_Size = []
        for fragments in tqdm(self.fragment_smiles):
            max_size = 0
            if fragments:
                substituent_sizes = []
                for frag_smi in fragments:
                    frag_mol = Chem.MolFromSmiles(frag_smi)
                    if frag_mol:
                        frag_heavy_atoms = HeavyAtomCount(frag_mol)
                        # Only consider substituents (≥2 heavy atoms)
                        if frag_heavy_atoms >= 2:
                            substituent_sizes.append(frag_heavy_atoms)
                if substituent_sizes:
                    max_size = max(substituent_sizes)
            D09_Max_Substituent_Size.append(max_size)
        return D09_Max_Substituent_Size
    
    def get_D10_Min_Substituent_Size(self):
        """
        Calculate the number of heavy atoms in the smallest substituent.
        Note: Only considers substituents (≥2 heavy atoms), excludes peripherals
        """
        D10_Min_Substituent_Size = []
        
        for fragments in tqdm(self.fragment_smiles):
            min_size = 0
            if fragments:
                substituent_sizes = []
                for frag_smi in fragments:
                    frag_mol = Chem.MolFromSmiles(frag_smi)
                    if frag_mol:
                        frag_heavy_atoms = HeavyAtomCount(frag_mol)
                        # Only consider substituents (≥2 heavy atoms)
                        if frag_heavy_atoms >= 2:
                            substituent_sizes.append(frag_heavy_atoms)
                
                if substituent_sizes:
                    min_size = min(substituent_sizes)
                    
            D10_Min_Substituent_Size.append(min_size)
        
        return D10_Min_Substituent_Size
    
    def get_D11_Mean_Substituent_Size(self):
        """
        Calculate the average number of heavy atoms across all substituents.
        Note: Only considers substituents (≥2 heavy atoms)
        """
        D11_Mean_Substituent_Size = []
        
        for fragments in tqdm(self.fragment_smiles):
            mean_size = 0
            if fragments:
                substituent_sizes = []
                for frag_smi in fragments:
                    frag_mol = Chem.MolFromSmiles(frag_smi)
                    if frag_mol:
                        frag_heavy_atoms = HeavyAtomCount(frag_mol)
                        # Only consider substituents (≥2 heavy atoms)
                        if frag_heavy_atoms >= 2:
                            substituent_sizes.append(frag_heavy_atoms)
                
                if substituent_sizes:
                    mean_size = sum(substituent_sizes) / len(substituent_sizes)
                    
            D11_Mean_Substituent_Size.append(mean_size)
        
        return D11_Mean_Substituent_Size
    
    def get_D12_Substituent_Size_Standard_Deviation(self):
        """
        Calculate the standard deviation of substituent sizes.
        Note: Only considers substituents (≥2 heavy atoms)
        """
        D12_Substituent_Size_Standard_Deviation = []
        
        for fragments in tqdm(self.fragment_smiles):
            std_dev = 0
            if fragments and len(fragments) >= 2:
                substituent_sizes = []
                for frag_smi in fragments:
                    frag_mol = Chem.MolFromSmiles(frag_smi)
                    if frag_mol:
                        frag_heavy_atoms = HeavyAtomCount(frag_mol)
                        # Only consider substituents (≥2 heavy atoms)
                        if frag_heavy_atoms >= 2:
                            substituent_sizes.append(frag_heavy_atoms)
                
                if len(substituent_sizes) >= 2:
                    # Calculate population standard deviation
                    mean = sum(substituent_sizes) / len(substituent_sizes)
                    variance = sum((x - mean) ** 2 for x in substituent_sizes) / len(substituent_sizes)
                    std_dev = variance ** 0.5
                    
            D12_Substituent_Size_Standard_Deviation.append(std_dev)
        
        return D12_Substituent_Size_Standard_Deviation
    
    def get_D13_Substituent_Size_Coefficient_of_Variation(self):
        """
        Calculate the coefficient of variation (CV) of substituent sizes.
        Note: Only considers substituents (≥2 heavy atoms)
        """
        D13_Substituent_Size_Coefficient_of_Variation = []
        
        for fragments in tqdm(self.fragment_smiles):
            cv = 0
            if fragments and len(fragments) >= 2:
                substituent_sizes = []
                for frag_smi in fragments:
                    frag_mol = Chem.MolFromSmiles(frag_smi)
                    if frag_mol:
                        frag_heavy_atoms = HeavyAtomCount(frag_mol)
                        # Only consider substituents (≥2 heavy atoms)
                        if frag_heavy_atoms >= 2:
                            substituent_sizes.append(frag_heavy_atoms)
                
                if substituent_sizes:
                    mean = sum(substituent_sizes) / len(substituent_sizes)
                    if mean > 0 and len(substituent_sizes) >= 2:
                        variance = sum((x - mean) ** 2 for x in substituent_sizes) / len(substituent_sizes)
                        std_dev = variance ** 0.5
                        cv = std_dev / mean
                    
            D13_Substituent_Size_Coefficient_of_Variation.append(cv)
        
        return D13_Substituent_Size_Coefficient_of_Variation

    def get_D14_Max_Pair_Spacing(self):
        """Calculate maximum Pair_Spacing between substituted atoms on the macrocycle"""
        D14_Max_Pair_Spacing = []
        for spacing_by_atom_pair in tqdm(self.pair_spacings):
            if spacing_by_atom_pair and any(spacing != float('inf') for spacing in spacing_by_atom_pair.values()):
                # Filter out infinity values, consider only valid Pair_Spacing values
                valid_pair_spacings = [spacing for spacing in spacing_by_atom_pair.values() if spacing != float('inf')]
                if valid_pair_spacings:
                    max_pair_spacing = max(valid_pair_spacings)
                    D14_Max_Pair_Spacing.append(max_pair_spacing)
                else:
                    D14_Max_Pair_Spacing.append(0)
            else:
                D14_Max_Pair_Spacing.append(0)
        return D14_Max_Pair_Spacing
    
    def get_D15_Min_Pair_Spacing(self):
        """Calculate minimum Pair_Spacing between substituted atoms on the macrocycle"""
        D15_Min_Pair_Spacing = []
        for spacing_by_atom_pair in tqdm(self.pair_spacings):
            if spacing_by_atom_pair and any(spacing != float('inf') for spacing in spacing_by_atom_pair.values()):
                # Filter out infinity values, consider only valid Pair_Spacing values
                valid_pair_spacings = [spacing for spacing in spacing_by_atom_pair.values() if spacing != float('inf')]
                if valid_pair_spacings:
                    min_pair_spacing = min(valid_pair_spacings)
                    D15_Min_Pair_Spacing.append(min_pair_spacing)
                else:
                    D15_Min_Pair_Spacing.append(0)
            else:
                D15_Min_Pair_Spacing.append(0)
        return D15_Min_Pair_Spacing
    
    def get_D16_Mean_Pair_Spacing(self):
        """Calculate average Pair_Spacing between substituted atoms on the macrocycle"""
        D16_Mean_Pair_Spacing = []
        for spacing_by_atom_pair in tqdm(self.pair_spacings):
            if spacing_by_atom_pair and any(spacing != float('inf') for spacing in spacing_by_atom_pair.values()):
                # Filter out infinity values, consider only valid Pair_Spacing values
                valid_pair_spacings = [spacing for spacing in spacing_by_atom_pair.values() if spacing != float('inf')]
                if valid_pair_spacings:
                    mean_pair_spacing = sum(valid_pair_spacings) / len(valid_pair_spacings)
                    D16_Mean_Pair_Spacing.append(mean_pair_spacing)
                else:
                    D16_Mean_Pair_Spacing.append(0)
            else:
                D16_Mean_Pair_Spacing.append(0)
        return D16_Mean_Pair_Spacing
    
    def get_D17_Pair_Spacing_Standard_Deviation(self):
        """Calculate standard deviation of Pair_Spacing values on the macrocycle"""
        D17_Pair_Spacing_Standard_Deviation = []
        for spacing_by_atom_pair in tqdm(self.pair_spacings):
            if spacing_by_atom_pair and len(spacing_by_atom_pair) >= 2 and any(spacing != float('inf') for spacing in spacing_by_atom_pair.values()):
                # Filter out infinity values, consider only valid Pair_Spacing values
                valid_pair_spacings = [spacing for spacing in spacing_by_atom_pair.values() if spacing != float('inf')]
                if len(valid_pair_spacings) >= 2:
                    mean = sum(valid_pair_spacings) / len(valid_pair_spacings)
                    variance = sum((x - mean) ** 2 for x in valid_pair_spacings) / len(valid_pair_spacings)
                    std_dev = variance ** 0.5
                    D17_Pair_Spacing_Standard_Deviation.append(std_dev)
                else:
                    D17_Pair_Spacing_Standard_Deviation.append(0)
            else:
                D17_Pair_Spacing_Standard_Deviation.append(0)
        return D17_Pair_Spacing_Standard_Deviation
    
    def get_D18_Pair_Spacing_Coefficient_of_Variation(self):
        """Calculate coefficient of variation for Pair_Spacing values on the macrocycle"""
        D18_Pair_Spacing_Coefficient_of_Variation = []
        for spacing_by_atom_pair in tqdm(self.pair_spacings):
            if spacing_by_atom_pair and len(spacing_by_atom_pair) >= 2 and any(spacing != float('inf') for spacing in spacing_by_atom_pair.values()):
                # Filter out infinity values, consider only valid Pair_Spacing values
                valid_pair_spacings = [spacing for spacing in spacing_by_atom_pair.values() if spacing != float('inf')]
                if len(valid_pair_spacings) >= 2:
                    mean = sum(valid_pair_spacings) / len(valid_pair_spacings)
                    if mean > 0:
                        variance = sum((x - mean) ** 2 for x in valid_pair_spacings) / len(valid_pair_spacings)
                        std_dev = variance ** 0.5
                        cv = std_dev / mean
                        D18_Pair_Spacing_Coefficient_of_Variation.append(cv)
                    else:
                        D18_Pair_Spacing_Coefficient_of_Variation.append(0)
                else:
                    D18_Pair_Spacing_Coefficient_of_Variation.append(0)
            else:
                D18_Pair_Spacing_Coefficient_of_Variation.append(0)
        return D18_Pair_Spacing_Coefficient_of_Variation

    def calculate_all_group_d(self):
        """Calculate all Group D descriptors and return as a DataFrame"""
        results = pd.DataFrame({

          "D01_Substituent_Fsp3_Ratio": self.get_D01_Substituent_Fsp3_Ratio(),
          "D02_Substituent_Flexibility_Ratio": self.get_D02_Substituent_Flexibility_Ratio(),
          "D03_Fragment_Rigid_Bond": self.get_D03_Fragment_Rigid_Bond(),
          "D04_Large_Substituent_Count": self.get_D04_Large_Substituent_Count(),
          "D05_Small_Substituent_Count": self.get_D05_Small_Substituent_Count(),
          "D06_Normalised_Substituent_Heavy_Atom": self.get_D06_Normalised_Substituent_Heavy_Atom(),
          "D07_Normalised_Substituent_to_Macrocycle_Ring_Size": self.get_D07_Normalised_Substituent_to_Macrocycle_Ring_Size(),
          "D08_Normalised_Peripheral_to_Macrocycle_Ring_Size": self.get_D08_Normalised_Peripheral_to_Macrocycle_Ring_Size(),
          "D09_Max_Substituent_Size": self.get_D09_Max_Substituent_Size(),
          "D10_Min_Substituent_Size": self.get_D10_Min_Substituent_Size(),
          "D11_Mean_Substituent_Size": self.get_D11_Mean_Substituent_Size(),
          "D12_Substituent_Size_Standard_Deviation": self.get_D12_Substituent_Size_Standard_Deviation(),
          "D13_Substituent_Size_Coefficient_of_Variation": self.get_D13_Substituent_Size_Coefficient_of_Variation(),
          "D14_Max_Pair_Spacing": self.get_D14_Max_Pair_Spacing(),
          "D15_Min_Pair_Spacing": self.get_D15_Min_Pair_Spacing(),
          "D16_Mean_Pair_Spacing": self.get_D16_Mean_Pair_Spacing(),
          "D17_Pair_Spacing_Standard_Deviation": self.get_D17_Pair_Spacing_Standard_Deviation(),
          "D18_Pair_Spacing_Coefficient_of_Variation": self.get_D18_Pair_Spacing_Coefficient_of_Variation(),


        })
        return results