"""MacrocycleWizard/MolD/general/GroupH.py"""

"""
Group H: Other general MolD for Overall Macrocycle Molecules
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import rdmolops, Descriptors, rdMolDescriptors
from PyBioMed.PyMolecule import molproperty
import pandas as pd

from ..base import MacrocycleCalculator

class GroupH(MacrocycleCalculator):
    def get_H01_heavy_atom_count(self):
        return self.HA
    
    def get_H02_Num_Carbon_Atoms(self):
        H02_Num_Carbon_Atoms = []
        for mol in tqdm(self.mols):
            Num_Carbon_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')
            H02_Num_Carbon_Atoms.append(Num_Carbon_Atom)
        return H02_Num_Carbon_Atoms
    
    def get_H03_Num_Exocyclic_Atoms(self):
        """
        Count Exocyclic atoms (Connect to the Ring by Multiple Bonds)
        """
        H03_Exocyclic_Atoms = []
        for mol in tqdm(self.mols):
            ring_info = mol.GetRingInfo()
            ring_atoms_set = set()
            for ring in ring_info.AtomRings():
                ring_atoms_set.update(ring)

            exocyclic_atoms = set()
            for bond in mol.GetBonds():
                begin_idx = bond.GetBeginAtomIdx()
                end_idx = bond.GetEndAtomIdx()
                # Check if the bond is a multiple bond (double or triple)
                bond_type = bond.GetBondType()
                if bond_type == Chem.BondType.DOUBLE or bond_type == Chem.BondType.TRIPLE:
                    # One atom in ring, one atom outside
                    if (begin_idx in ring_atoms_set and end_idx not in ring_atoms_set):
                        exocyclic_atoms.add(end_idx)
                    elif (end_idx in ring_atoms_set and begin_idx not in ring_atoms_set):
                        exocyclic_atoms.add(begin_idx)

            H03_Exocyclic_Atoms.append(len(exocyclic_atoms))

        return H03_Exocyclic_Atoms

    def get_H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections(self):
        """
        Count atoms which at least two connected atoms have more than two connections
        Single:1, Double:2, Triple:3,aromatic:1.5
        """
        H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections = []
        for mol in tqdm(self.mols):
            count = 0
            for atom in mol.GetAtoms():
                # Get neighbor atoms
                neighbors = atom.GetNeighbors()

                # Count how many neighbors have more than 2 connections
                branched_neighbors = 0
                for neighbor in neighbors:
                    # Calculate total connections for this neighbor
                    total_connections = 0
                    for bond in neighbor.GetBonds():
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
                        branched_neighbors += 1

                # Check if at least 2 neighbors have more than 2 connections
                if branched_neighbors >= 2:
                    count += 1

            H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections.append(count)

        return H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections
        

    def get_H05_Num_atoms_in_conjugated_rings(self):

        """
        Count atoms in conjugated rings (To simplify, we define aromatic rings or rings with double bonds)
        """

        H05_atoms_in_conjugated_rings = []
        for mol in tqdm(self.mols):
            conjugated_atoms = set()
            ring_info = mol.GetRingInfo()

            for ring in ring_info.AtomRings():
                is_aromatic = all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring)
                has_double_bond = False
                for i in range(len(ring)):
                    atom1_idx = ring[i]
                    atom2_idx = ring[(i + 1) % len(ring)]
                    bond = mol.GetBondBetweenAtoms(atom1_idx, atom2_idx)
                    if bond and bond.GetBondType() == Chem.BondType.DOUBLE:
                        has_double_bond = True
                        break
                if is_aromatic or has_double_bond:
                    conjugated_atoms.update(ring)

            H05_atoms_in_conjugated_rings.append(len(conjugated_atoms))

        return H05_atoms_in_conjugated_rings
    
    def get_H06_Num_bonds(self):
        H06_Num_bonds = []
        for mol in tqdm(self.mols):
            num_bonds = mol.GetNumBonds()
            H06_Num_bonds.append(num_bonds)
        return H06_Num_bonds
    
    def get_H07_Num_bonds_with_at_least_three_connections_on_both_atoms(self):
        """
        Count bonds where both atoms have at least three connections
        Single:1, Double:2, Triple:3,aromatic:1.5
        """
        H07_Num_bonds_with_at_least_three_connections_on_both_atoms = []
        for mol in tqdm(self.mols):
            count = 0
            for bond in mol.GetBonds():
                begin_atom = bond.GetBeginAtom()
                end_atom = bond.GetEndAtom()

                def total_connections(atom):
                    connections = 0
                    for b in atom.GetBonds():
                        bond_type = b.GetBondType()
                        if bond_type == Chem.BondType.SINGLE:
                            connections += 1
                        elif bond_type == Chem.BondType.DOUBLE:
                            connections += 2
                        elif bond_type == Chem.BondType.TRIPLE:
                            connections += 3
                        elif bond_type == Chem.BondType.AROMATIC:
                            connections += 1.5
                    return connections

                if total_connections(begin_atom) >= 3 and total_connections(end_atom) >= 3:
                    count += 1

            H07_Num_bonds_with_at_least_three_connections_on_both_atoms.append(count)

        return H07_Num_bonds_with_at_least_three_connections_on_both_atoms
    

    def get_H08_num_of_rings(self):
        H08_num_rings = []
        for mol in tqdm(self.mols):
            num_ring = mol.GetRingInfo().NumRings()
            H08_num_rings.append(num_ring)
        return H08_num_rings
    
    def get_H09_num_of_aromatic_rings(self):
        """
        Count aromatic rings in each molecule
        Returns:
        list: List of aromatic ring counts for each molecule
        """
        H09_results = []
        for mol in tqdm(self.mols):
            # Find rings where all atoms are aromatic
            aromatic_rings = [ring for ring in mol.GetRingInfo().AtomRings()
                             if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring)]
            # Count the rings for this specific molecule
            H09_results.append(len(aromatic_rings))
        return H09_results
    
    def get_H10_Num_of_Hetero_Rings(self):
        """
        Count hetero rings in each molecule
        Hetero rings are rings containing at least one heteroatom (non-carbon, non-hydrogen)
        Returns:
        list: List of hetero ring counts for each molecule
        """
        H10_hetero_rings = []
        for mol in tqdm(self.mols):
            hetero_ring_count = 0
            # Get all rings in the molecule
            rings = mol.GetRingInfo().AtomRings()
            
            for ring in rings:
                # Check if ring contains at least one heteroatom
                has_hetero = any(mol.GetAtomWithIdx(idx).GetSymbol() not in ['C', 'H'] 
                               for idx in ring)
                if has_hetero:
                    hetero_ring_count += 1
            
            H10_hetero_rings.append(hetero_ring_count)
        
        return H10_hetero_rings
    
    def get_H11_Num_Simple_Rings(self):
        """
        A simple ring is a 1 ring without any exocyclic atoms, nor any fused or bridged rings.
        """
        H11_Num_Simple_Rings = []
        for mol in tqdm(self.mols):
            ring_info = mol.GetRingInfo()
            atom_rings = ring_info.AtomRings()
            
            simple_ring_count = 0
            
            for ring in atom_rings:
                ring_set = set(ring)
                is_simple = True
                
                # Check if this ring shares atoms with other rings (fused/bridged)
                for other_ring in atom_rings:
                    if ring == other_ring:
                        continue
                    other_ring_set = set(other_ring)
                    if ring_set & other_ring_set:  # If there's any shared atoms
                        is_simple = False
                        break
                    
                if not is_simple:
                    continue
                
                # Check for exocyclic atoms (atoms connected by multiple bonds to ring atoms)
                for bond in mol.GetBonds():
                    begin_idx = bond.GetBeginAtomIdx()
                    end_idx = bond.GetEndAtomIdx()
                    bond_type = bond.GetBondType()
                    
                    if bond_type == Chem.BondType.DOUBLE or bond_type == Chem.BondType.TRIPLE:
                        # One atom in ring, one atom outside
                        if (begin_idx in ring_set and end_idx not in ring_set):
                            is_simple = False
                            break
                        elif (end_idx in ring_set and begin_idx not in ring_set):
                            is_simple = False
                            break
                        
                if is_simple:
                    simple_ring_count += 1
            
            H11_Num_Simple_Rings.append(simple_ring_count)
        
        return H11_Num_Simple_Rings
    
    def get_H12_Num_Ring_Systems(self):
        """
        A ring system is defined as a set of rings that are fused or bridged together, or a ring with exocyclic atoms.
        """
        H12_Num_Ring_Systems = []
        for mol in tqdm(self.mols):
            ring_info = mol.GetRingInfo()
            atom_rings = ring_info.AtomRings()
            
            if len(atom_rings) == 0:
                H12_Num_Ring_Systems.append(0)
                continue
            
            # Build a graph of rings where edges represent shared atoms (fused/bridged)
            ring_graph = {i: set() for i in range(len(atom_rings))}
            
            for i in range(len(atom_rings)):
                for j in range(i + 1, len(atom_rings)):
                    ring_i = set(atom_rings[i])
                    ring_j = set(atom_rings[j])
                    if ring_i & ring_j:  # If rings share atoms (fused/bridged)
                        ring_graph[i].add(j)
                        ring_graph[j].add(i)
            
            # Find connected components (ring systems) using DFS
            visited = set()
            ring_systems = 0
            
            def dfs(ring_idx):
                visited.add(ring_idx)
                for neighbor in ring_graph[ring_idx]:
                    if neighbor not in visited:
                        dfs(neighbor)
            
            for i in range(len(atom_rings)):
                if i not in visited:
                    dfs(i)
                    ring_systems += 1
            
            H12_Num_Ring_Systems.append(ring_systems)
        
        return H12_Num_Ring_Systems



    def get_H13_Num_Charged_Atoms(self):
        H13_Num_Charged_Atoms = []
        for mol in tqdm(self.mols):
            Num_Charged_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetFormalCharge() != 0)
            H13_Num_Charged_Atoms.append(Num_Charged_Atom)
        return H13_Num_Charged_Atoms
    
    def get_H14_Net_Charge(self):
        H14_Net_Charge = []
        for mol in tqdm(self.mols):
            net_charge = rdmolops.GetFormalCharge(mol)
            H14_Net_Charge.append(net_charge)
        return H14_Net_Charge
    
    def get_H15_fraction_sp3_carbons(self):
        """
        Calculate the fraction of sp3 hybridized carbon atoms for each molecule
        Returns:
        list: List of sp3 carbon fractions
        """
        H15_fraction_sp3_carbons = []
        for mol in tqdm(self.mols):
            sp3_carbons = 0
            total_carbons = 0
            for atom in mol.GetAtoms():
                if atom.GetSymbol() == 'C':  # Check if carbon atom
                    total_carbons += 1
                    if atom.GetHybridization() == Chem.HybridizationType.SP3:
                        sp3_carbons += 1
            # Calculate fraction for this specific molecule
            if total_carbons == 0:
                fraction_sp3_carbon = 0
            else:
                fraction_sp3_carbon = sp3_carbons / total_carbons
            H15_fraction_sp3_carbons.append(fraction_sp3_carbon)
        return H15_fraction_sp3_carbons
    
    def get_H16_Chiral_Centers_Normalised(self):
        H16_Chiral_Centers_Normalised = []
        for i, mol in enumerate(tqdm(self.mols)):
            chiral_centers = Chem.FindMolChiralCenters(mol)
            num_chiral_centers = len(chiral_centers)
            chiral_centers_normalized = num_chiral_centers / self.HA[i]
            H16_Chiral_Centers_Normalised.append(chiral_centers_normalized)
        return H16_Chiral_Centers_Normalised
    

    def get_H17_Degree_of_Unsaturation(self):
        """
        Here we calculate DOU is further calculated using the (empirical) equation:
        moleculeUnsaturation = (numCarbons) – [(numHydrogens)/2] – [(numHalogens)/2]
        + [(numNitrogens)/2] + [(numPhosphorus)/2] + 1
        We considered P the same as N. Chalcogen (氧组元素) does not contribute to DOU cal.
        """
        H17_Degree_of_Unsaturation = []
        for mol in tqdm(self.mols):
            num_carbons = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')
            # H atoms not shown directly in the SMILES         
            num_hydrogens = 0
            for atom in mol.GetAtoms():
                num_hydrogens += atom.GetTotalNumHs()  
            # Count Pnictogen (氮族元素) atoms
            num_Pnictogen = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() in ['N','P'])
            num_halogens = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() in ['F', 'Cl', 'Br', 'I'])
            molecule_unsaturation = (num_carbons) - (num_hydrogens/2) - (num_halogens/2) + (num_Pnictogen/2) + 1
            H17_Degree_of_Unsaturation.append(molecule_unsaturation)
            #print(num_hydrogens)
        return H17_Degree_of_Unsaturation
    
    def get_H18_Hydrophilic_index(self):
        H18_Hydrophilic_index = []
        for mol in tqdm(self.mols):
            hy = molproperty.CalculateHydrophilicityFactor(mol)
            H18_Hydrophilic_index.append(hy)
        return H18_Hydrophilic_index
    
    def calculate_all_group_h(self):
        """Calculate all Group H descriptors and return as a DataFrame"""
        results = pd.DataFrame({
            "H01_Heavy_Atom_Count": self.get_H01_heavy_atom_count(),
            "H02_Num_Carbon_Atoms": self.get_H02_Num_Carbon_Atoms(),
            "H03_Num_Exocyclic_Atoms": self.get_H03_Num_Exocyclic_Atoms(),
            "H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections": self.get_H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections(),
            "H05_Num_atoms_in_conjugated_rings": self.get_H05_Num_atoms_in_conjugated_rings(),
            "H06_Num_bonds": self.get_H06_Num_bonds(),
            "H07_Num_bonds_with_at_least_three_connections_on_both_atoms": self.get_H07_Num_bonds_with_at_least_three_connections_on_both_atoms(),
            "H08_num_of_rings": self.get_H08_num_of_rings(),
            "H09_num_of_aromatic_rings": self.get_H09_num_of_aromatic_rings(),
            "H10_Num_of_Hetero_Rings": self.get_H10_Num_of_Hetero_Rings(),
            "H11_Num_Simple_Rings": self.get_H11_Num_Simple_Rings(),
            "H12_Num_Ring_Systems": self.get_H12_Num_Ring_Systems(),
            "H13_Num_Charged_Atoms": self.get_H13_Num_Charged_Atoms(),
            "H14_Net_Charge": self.get_H14_Net_Charge(),
            "H15_fraction_sp3_carbons": self.get_H15_fraction_sp3_carbons(),
            "H16_Chiral_Centers_Normalised": self.get_H16_Chiral_Centers_Normalised(),
            "H17_Degree_of_Unsaturation": self.get_H17_Degree_of_Unsaturation(),
            "H18_Hydrophilic_index": self.get_H18_Hydrophilic_index(),
        })
        return results