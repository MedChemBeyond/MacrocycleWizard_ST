"""MacrocycleWizard/MolD/general/GroupI.py """
"""
Group I: Heteroatom related MolD for Overall Macrocycle Molecules
"""
from tqdm import tqdm
from rdkit import Chem
from ..base import MacrocycleCalculator
from rdkit.Chem.Lipinski import HeavyAtomCount
from rdkit.Chem import Descriptors
import pandas as pd

class GroupI(MacrocycleCalculator):
    """
    In the overall molecule layer only count N,O,S,P.
    As F and Cl is not likely to be in macrocycle ring.So we only count them in Group E.
    """
    def get_I01_Heteroatom_to_Heavy_Atom_Ratio(self):
        I01_Heteroatom_to_Heavy_Atom_Ratio = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            hetero_atmo = Chem.rdMolDescriptors.CalcNumHeteroatoms(mol) if mol is not None else 0
            hetero_atmo_ratio = hetero_atmo / ha if ha > 0 else 0.0
            I01_Heteroatom_to_Heavy_Atom_Ratio.append(hetero_atmo_ratio)
        return I01_Heteroatom_to_Heavy_Atom_Ratio
    
    def get_I02_Total_N_to_O_Ratio(self):
        """
        Calculate the ratio of all N atmos over O (TotalN+1)/(TotalO+1)
        Plus 1 to avoid divide 0
        """
        I02_Total_N_to_O_Ratio = []
        for mol in tqdm(self.mols):
            num_nitrogens = 0
            num_oxygens = 0
            for atom in mol.GetAtoms():
                atomic_num = atom.GetAtomicNum()
                if atomic_num == 7:
                    num_nitrogens += 1
                elif atomic_num == 8:
                    num_oxygens += 1
            ratio_total_n_to_o = (num_nitrogens + 1) / (num_oxygens + 1)
            I02_Total_N_to_O_Ratio.append(ratio_total_n_to_o)
        return I02_Total_N_to_O_Ratio
    
    def get_I03_Total_Oxygen_to_Heavy_Atom_Ratio(self):
        """
        Calculate normalised total oxygen count
        """
        I03_Total_Oxygen_to_Heavy_Atom_Ratio = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms() if mol is not None else []
            Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)
            oxygen_ratio = Oxygen / ha if ha > 0 else 0.0
            I03_Total_Oxygen_to_Heavy_Atom_Ratio.append(oxygen_ratio)
        return I03_Total_Oxygen_to_Heavy_Atom_Ratio
    
    def get_I04_Total_Nitrogen_to_Heavy_Atom_Ratio(self):
        """
        Calculate normalised total nitrogen count
        """
        I04_Total_Nitrogen_to_Heavy_Atom_Ratio = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms() if mol is not None else []
            Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)
            nitrogen_ratio = Nitrogen / ha if ha > 0 else 0.0
            I04_Total_Nitrogen_to_Heavy_Atom_Ratio.append(nitrogen_ratio)
        return I04_Total_Nitrogen_to_Heavy_Atom_Ratio
    
    def get_I05_Total_Sulfur_to_Heavy_Atom_Ratio(self):
        """
        Calculate normalised total sulfur count
        """
        I05_Total_Sulfur_to_Heavy_Atom_Ratio = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms() if mol is not None else []
            Sulfur = sum(1 for atom in atoms if atom.GetAtomicNum() == 16)
            sulfur_ratio = Sulfur / ha if ha > 0 else 0.0
            I05_Total_Sulfur_to_Heavy_Atom_Ratio.append(sulfur_ratio)
        return I05_Total_Sulfur_to_Heavy_Atom_Ratio
    
    def get_I06_Total_Phosphorus_to_Heavy_Atom_Ratio(self):
        """
        Calculate normalised total phosphorus count
        """
        I06_Total_Phosphorus_to_Heavy_Atom_Ratio = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms() if mol is not None else []
            Phosphorus = sum(1 for atom in atoms if atom.GetAtomicNum() == 15)
            phosphorus_ratio = Phosphorus / ha if ha > 0 else 0.0
            I06_Total_Phosphorus_to_Heavy_Atom_Ratio.append(phosphorus_ratio)
        return I06_Total_Phosphorus_to_Heavy_Atom_Ratio
    
    def get_I07_Other_Heteroatom_to_Heavy_Atom_Ratio(self):
        """
        Calculate normalised count of other heteroatoms
        (excluding H, C, N, O, S, P, Cl, F)
        """
        I07_Other_Heteroatom_to_Heavy_Atom_Ratio = []
        # Define atomic numbers to exclude: H(1), C(6), N(7), O(8), F(9), P(15), S(16), Cl(17)
        excluded_atoms = {1, 6, 7, 8, 9, 15, 16, 17}
        
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms() if mol is not None else []
            # Count atoms that are NOT in the excluded set
            other_heteroatoms = sum(1 for atom in atoms 
                                   if atom.GetAtomicNum() not in excluded_atoms)
            other_heteroatom_ratio = other_heteroatoms / ha if ha > 0 else 0.0
            I07_Other_Heteroatom_to_Heavy_Atom_Ratio.append(other_heteroatom_ratio)
        
        return I07_Other_Heteroatom_to_Heavy_Atom_Ratio
    


    def get_I08_Heteroatom_with_More_than_Two_Connections_Count(self):
        """
        Count number of heteroatoms with more (not including 2) than 2 connections
        """
        I08_Heteroatom_with_More_than_Two_Connections_Count = []
        for mol in tqdm(self.mols):
            count = 0
            for atom in mol.GetAtoms():
                # Check if it's a heteroatom (not C or H)
                if atom.GetSymbol() not in ['C', 'H']:
                    # Calculate total connections
                    total_connections = 0
                    for bond in atom.GetBonds():
                        bond_type = bond.GetBondType()
                        if bond_type == Chem.BondType.SINGLE:
                            total_connections += 1
                        elif bond_type == Chem.BondType.DOUBLE:
                            total_connections += 2
                        elif bond_type == Chem.BondType.TRIPLE:
                            total_connections += 3
                        elif bond_type == Chem.BondType.AROMATIC:
                            total_connections += 1.5

                    if total_connections > 2:
                        count += 1

            I08_Heteroatom_with_More_than_Two_Connections_Count.append(count)

        return I08_Heteroatom_with_More_than_Two_Connections_Count

    def get_I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count(self):
        """
        Count number of carbon atoms connected to at least 2 heteroatoms
        """
        I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count = []
        for mol in tqdm(self.mols):
            count = 0
            for atom in mol.GetAtoms():
                # Check if it's a carbon atom
                if atom.GetSymbol() == 'C':
                    # Count heteroatom neighbors
                    heteroatom_neighbors = 0
                    for neighbor in atom.GetNeighbors():
                        if neighbor.GetSymbol() not in ['C', 'H']:
                            heteroatom_neighbors += 1

                    if heteroatom_neighbors >= 2:
                        count += 1

            I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count.append(count)

        return I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count

    def get_I10_Bond_Connecting_Two_Heteroatoms_Count(self):
        """
        Count number of bonds connecting 2 heteroatoms
        """
        I10_Bond_Connecting_Two_Heteroatoms_Count = []
        for mol in tqdm(self.mols):
            count = 0
            for bond in mol.GetBonds():
                begin_atom = bond.GetBeginAtom()
                end_atom = bond.GetEndAtom()

                # Check if both atoms are heteroatoms
                if (begin_atom.GetSymbol() not in ['C', 'H'] and 
                    end_atom.GetSymbol() not in ['C', 'H']):
                    count += 1

            I10_Bond_Connecting_Two_Heteroatoms_Count.append(count)

        return I10_Bond_Connecting_Two_Heteroatoms_Count

    def get_I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count(self):
        """
        Count number of carbon-carbon bonds when each carbon contains at least one heteroatom neighbor
        """
        I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count = []
        for mol in tqdm(self.mols):
            count = 0
            for bond in mol.GetBonds():
                begin_atom = bond.GetBeginAtom()
                end_atom = bond.GetEndAtom()

                # Check if both atoms are carbon
                if begin_atom.GetSymbol() == 'C' and end_atom.GetSymbol() == 'C':
                    # Check if begin_atom has at least one heteroatom neighbor
                    begin_has_hetero = False
                    for neighbor in begin_atom.GetNeighbors():
                        if neighbor.GetSymbol() not in ['C', 'H']:
                            begin_has_hetero = True
                            break
                        
                    # Check if end_atom has at least one heteroatom neighbor
                    end_has_hetero = False
                    for neighbor in end_atom.GetNeighbors():
                        if neighbor.GetSymbol() not in ['C', 'H']:
                            end_has_hetero = True
                            break
                        
                    if begin_has_hetero and end_has_hetero:
                        count += 1

            I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count.append(count)

        return I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count
    

    def calculate_all_group_i(self):
        """Calculate all Group I descriptors and return as a DataFrame"""
        results = pd.DataFrame({
          "I01_Heteroatom_to_Heavy_Atom_Ratio": self.get_I01_Heteroatom_to_Heavy_Atom_Ratio(),
          "I02_Total_N_to_O_Ratio": self.get_I02_Total_N_to_O_Ratio(),
          "I03_Total_Oxygen_to_Heavy_Atom_Ratio": self.get_I03_Total_Oxygen_to_Heavy_Atom_Ratio(),
          "I04_Total_Nitrogen_to_Heavy_Atom_Ratio": self.get_I04_Total_Nitrogen_to_Heavy_Atom_Ratio(),
          "I05_Total_Sulfur_to_Heavy_Atom_Ratio": self.get_I05_Total_Sulfur_to_Heavy_Atom_Ratio(),
          "I06_Total_Phosphorus_to_Heavy_Atom_Ratio": self.get_I06_Total_Phosphorus_to_Heavy_Atom_Ratio(),
          "I07_Other_Heteroatom_to_Heavy_Atom_Ratio": self.get_I07_Other_Heteroatom_to_Heavy_Atom_Ratio(),
          "I08_Heteroatom_with_More_than_Two_Connections_Count": self.get_I08_Heteroatom_with_More_than_Two_Connections_Count(),
          "I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count": self.get_I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count(),
          "I10_Bond_Connecting_Two_Heteroatoms_Count": self.get_I10_Bond_Connecting_Two_Heteroatoms_Count(),
          "I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count": self.get_I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count(),

        })
        return results