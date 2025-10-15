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
    def get_I01_Heteroatoms_Normalised(self):
        I01_Heteroatoms_Normalised = []
        for mol,ha in tqdm(zip(self.mols, self.HA)):
            hetero_atmo = Chem.rdMolDescriptors.CalcNumHeteroatoms(mol)
            hetero_atmo_normalised = hetero_atmo/ha
            I01_Heteroatoms_Normalised.append(hetero_atmo_normalised)
        return I01_Heteroatoms_Normalised
    
    def get_I02_Ratio_Total_N_to_O(self):
        """
        Calculate the ratio of all N atmos over O (TotalN+1)/(TotalO+1)
        Plus 1 to avoid divide 0
        """
        I02_Ratio_Total_N_to_Os = []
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
            I02_Ratio_Total_N_to_Os.append(ratio_total_n_to_o)
        return I02_Ratio_Total_N_to_Os
    
    def get_I03_Total_Oxygens_Normalised(self):
        """
        Calculate normalised total oxygen count
        """
        I03_Total_Oxygens_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)
            oxygen_normalised = Oxygen / ha
            I03_Total_Oxygens_Normalised.append(oxygen_normalised)
        return I03_Total_Oxygens_Normalised
    
    def get_I04_Total_Nitrogens_Normalised(self):
        """
        Calculate normalised total nitrogen count
        """
        I04_Total_Nitrogens_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)
            nitrogen_normalised = Nitrogen / ha
            I04_Total_Nitrogens_Normalised.append(nitrogen_normalised)
        return I04_Total_Nitrogens_Normalised
    
    def get_I05_Total_Sulfurs_Normalised(self):
        """
        Calculate normalised total sulfur count
        """
        I05_Total_Sulfurs_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Sulfur = sum(1 for atom in atoms if atom.GetAtomicNum() == 16)
            sulfur_normalised = Sulfur / ha
            I05_Total_Sulfurs_Normalised.append(sulfur_normalised)
        return I05_Total_Sulfurs_Normalised
    
    def get_I06_Total_Phosphorus_Normalised(self):
        """
        Calculate normalised total phosphorus count
        """
        I06_Total_Phosphorus_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Phosphorus = sum(1 for atom in atoms if atom.GetAtomicNum() == 15)
            phosphorus_normalised = Phosphorus / ha
            I06_Total_Phosphorus_Normalised.append(phosphorus_normalised)
        return I06_Total_Phosphorus_Normalised
    
    def get_I07_Num_Other_Heteroatom_Normalised(self):
        """
        Calculate normalised count of other heteroatoms
        (excluding H, C, N, O, S, P, Cl, F)
        """
        I07_Num_Other_Heteroatom_Normalised = []
        # Define atomic numbers to exclude: H(1), C(6), N(7), O(8), F(9), P(15), S(16), Cl(17)
        excluded_atoms = {1, 6, 7, 8, 9, 15, 16, 17}
        
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            # Count atoms that are NOT in the excluded set
            other_heteroatoms = sum(1 for atom in atoms 
                                   if atom.GetAtomicNum() not in excluded_atoms)
            other_heteroatom_normalised = other_heteroatoms / ha
            I07_Num_Other_Heteroatom_Normalised.append(other_heteroatom_normalised)
        
        return I07_Num_Other_Heteroatom_Normalised
    


    def get_I08_Num_heteroatoms_with_more_than_two_connections(self):
        """
        Count number of heteroatoms with more (not including 2) than 2 connections
        """
        I08_Num_heteroatoms_with_more_than_two_connections = []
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

            I08_Num_heteroatoms_with_more_than_two_connections.append(count)

        return I08_Num_heteroatoms_with_more_than_two_connections

    def get_I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms(self):
        """
        Count number of carbon atoms connected to at least 2 heteroatoms
        """
        I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms = []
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

            I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms.append(count)

        return I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms

    def get_I10_Num_bonds_connecting_two_heteroatoms(self):
        """
        Count number of bonds connecting 2 heteroatoms
        """
        I10_Num_bonds_connecting_two_heteroatoms = []
        for mol in tqdm(self.mols):
            count = 0
            for bond in mol.GetBonds():
                begin_atom = bond.GetBeginAtom()
                end_atom = bond.GetEndAtom()

                # Check if both atoms are heteroatoms
                if (begin_atom.GetSymbol() not in ['C', 'H'] and 
                    end_atom.GetSymbol() not in ['C', 'H']):
                    count += 1

            I10_Num_bonds_connecting_two_heteroatoms.append(count)

        return I10_Num_bonds_connecting_two_heteroatoms

    def get_I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom(self):
        """
        Count number of carbon-carbon bonds when each carbon contains at least one heteroatom neighbor
        """
        I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom = []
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

            I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom.append(count)

        return I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom
    

    def calculate_all_group_i(self):
        """Calculate all Group I descriptors and return as a DataFrame"""
        results = pd.DataFrame({
            "I01_Heteroatoms_Normalised": self.get_I01_Heteroatoms_Normalised(),
            "I02_Ratio_Total_N_to_O": self.get_I02_Ratio_Total_N_to_O(),
            "I03_Total_Oxygens_Normalised": self.get_I03_Total_Oxygens_Normalised(),
            "I04_Total_Nitrogens_Normalised": self.get_I04_Total_Nitrogens_Normalised(),
            "I05_Total_Sulfurs_Normalised": self.get_I05_Total_Sulfurs_Normalised(),
            "I06_Total_Phosphorus_Normalised": self.get_I06_Total_Phosphorus_Normalised(),
            "I07_Num_Other_Heteroatom_Normalised": self.get_I07_Num_Other_Heteroatom_Normalised(),
            "I08_Num_heteroatoms_with_more_than_two_connections": self.get_I08_Num_heteroatoms_with_more_than_two_connections(),
            "I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms": self.get_I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms(),
            "I10_Num_bonds_connecting_two_heteroatoms": self.get_I10_Num_bonds_connecting_two_heteroatoms(),
            "I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom": self.get_I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom(),
        })
        return results