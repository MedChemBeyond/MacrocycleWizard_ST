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
    @staticmethod
    def _get_exocyclic_atoms_for_ring(mol, ring):
        """
        Get exocyclic atoms connected to a specific ring by multiple bonds.
        The outside atom is defined relative to this ring, not relative to
        the union of all ring atoms in the molecule.
        """
        ring_set = set(ring)
        exocyclic_atoms = set()

        for bond in mol.GetBonds():
            bond_type = bond.GetBondType()
            if bond_type not in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
                continue

            begin_idx = bond.GetBeginAtomIdx()
            end_idx = bond.GetEndAtomIdx()

            if begin_idx in ring_set and end_idx not in ring_set:
                exocyclic_atoms.add(end_idx)
            elif end_idx in ring_set and begin_idx not in ring_set:
                exocyclic_atoms.add(begin_idx)

        return exocyclic_atoms

    @staticmethod
    def _ring_has_exocyclic_atom(mol, ring):
        """
        Check whether a specific ring has at least one exocyclic atom connected
        to the ring by a multiple bond.
        """
        return len(GroupH._get_exocyclic_atoms_for_ring(mol, ring)) > 0

    @staticmethod
    def _ring_is_conjugated(mol, ring):
        """
        A conjugated ring is defined here as:
        1. an aromatic ring; or
        2. a ring in which all ring bonds are marked as conjugated by RDKit.

        This avoids treating a ring with only one isolated double bond as a
        conjugated ring.
        """
        is_aromatic = all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring)
        if is_aromatic:
            return True

        ring_bonds = []
        for i in range(len(ring)):
            atom1_idx = ring[i]
            atom2_idx = ring[(i + 1) % len(ring)]
            bond = mol.GetBondBetweenAtoms(atom1_idx, atom2_idx)
            if bond is None:
                return False
            ring_bonds.append(bond)

        return all(bond.GetIsConjugated() for bond in ring_bonds)

    def get_H01_Heavy_Atom_Count(self):
        return self.HA
    
    def get_H02_Carbon_Atom_Count(self):
        H02_Carbon_Atom_Count = []
        for mol in tqdm(self.mols):
            carbon_atom_count = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')
            H02_Carbon_Atom_Count.append(carbon_atom_count)
        return H02_Carbon_Atom_Count
    
    def get_H03_Exocyclic_Atom_Count(self):
        """
        Count exocyclic atoms connected to rings by multiple bonds.
        Exocyclic atoms are identified relative to each individual ring, not
        relative to the union of all ring atoms in the molecule.
        """
        H03_Exocyclic_Atom_Count = []
        for mol in tqdm(self.mols):
            ring_info = mol.GetRingInfo()

            exocyclic_atoms = set()
            for ring in ring_info.AtomRings():
                exocyclic_atoms.update(self._get_exocyclic_atoms_for_ring(mol, ring))

            H03_Exocyclic_Atom_Count.append(len(exocyclic_atoms))

        return H03_Exocyclic_Atom_Count

    def get_H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count(self):
        """
        Count atoms which at least two connected atoms have more than two connections
        Single:1, Double:2, Triple:3,aromatic:1.5
        """
        H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count = []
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

            H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count.append(count)

        return H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count
        

    def get_H05_Atom_in_Conjugated_Ring_Count(self):
        """
        Count atoms in conjugated rings.
        Here, a conjugated ring is defined as an aromatic ring or a ring in
        which all ring bonds are conjugated according to RDKit. A ring with
        only one isolated double bond is not counted as a conjugated ring.
        """
        H05_Atom_in_Conjugated_Ring_Count = []
        for mol in tqdm(self.mols):
            conjugated_atoms = set()
            ring_info = mol.GetRingInfo()

            for ring in ring_info.AtomRings():
                if self._ring_is_conjugated(mol, ring):
                    conjugated_atoms.update(ring)

            H05_Atom_in_Conjugated_Ring_Count.append(len(conjugated_atoms))

        return H05_Atom_in_Conjugated_Ring_Count
    
    def get_H06_Bond_Count(self):
        H06_Bond_Count = []
        for mol in tqdm(self.mols):
            num_bonds = mol.GetNumBonds()
            H06_Bond_Count.append(num_bonds)
        return H06_Bond_Count
    
    def get_H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count(self):
        """
        Count bonds where both atoms have at least three connections
        Single:1, Double:2, Triple:3,aromatic:1.5
        """
        H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count = []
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

            H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count.append(count)

        return H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count
    

    def get_H08_Ring_Count(self):
        H08_Ring_Count = []
        for mol in tqdm(self.mols):
            num_ring = mol.GetRingInfo().NumRings()
            H08_Ring_Count.append(num_ring)
        return H08_Ring_Count
    
    def get_H09_Aromatic_Ring_Count(self):
        """
        Count aromatic rings in each molecule
        Returns:
        list: List of aromatic ring counts for each molecule
        """
        H09_Aromatic_Ring_Count = []
        for mol in tqdm(self.mols):
            # Find rings where all atoms are aromatic
            aromatic_rings = [ring for ring in mol.GetRingInfo().AtomRings()
                             if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring)]
            # Count the rings for this specific molecule
            H09_Aromatic_Ring_Count.append(len(aromatic_rings))
        return H09_Aromatic_Ring_Count
    
    def get_H10_Hetero_Ring_Count(self):
        """
        Count hetero rings in each molecule
        Hetero rings are rings containing at least one heteroatom (non-carbon, non-hydrogen)
        Returns:
        list: List of hetero ring counts for each molecule
        """
        H10_Hetero_Ring_Count = []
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
            
            H10_Hetero_Ring_Count.append(hetero_ring_count)
        
        return H10_Hetero_Ring_Count
    
    def get_H11_Simple_Ring_Count(self):
        """
        A simple ring is a 1 ring without any exocyclic atoms, nor any fused or bridged rings.
        """
        H11_Simple_Ring_Count = []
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
            
            H11_Simple_Ring_Count.append(simple_ring_count)
        
        return H11_Simple_Ring_Count
    
    def get_H12_Ring_System_Count(self):
        """
        A ring system is defined as:
        1. a set of rings that are fused or bridged together; or
        2. a single ring with at least one exocyclic atom connected to the ring
           by a multiple bond.

        A single isolated ring without exocyclic atoms is not counted as a ring
        system here; it is counted by H11 as a simple ring.
        """
        H12_Ring_System_Count = []
        for mol in tqdm(self.mols):
            ring_info = mol.GetRingInfo()
            atom_rings = ring_info.AtomRings()
            
            if len(atom_rings) == 0:
                H12_Ring_System_Count.append(0)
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

            has_exocyclic_atom = [
                self._ring_has_exocyclic_atom(mol, ring)
                for ring in atom_rings
            ]
            
            # Find connected components using DFS
            visited = set()
            ring_systems = 0
            
            def dfs(ring_idx, component):
                visited.add(ring_idx)
                component.append(ring_idx)
                for neighbor in ring_graph[ring_idx]:
                    if neighbor not in visited:
                        dfs(neighbor, component)
            
            for i in range(len(atom_rings)):
                if i not in visited:
                    component = []
                    dfs(i, component)

                    # Count this component only if it is fused/bridged
                    # or if at least one ring in the component has exocyclic atoms.
                    if len(component) > 1 or any(has_exocyclic_atom[idx] for idx in component):
                        ring_systems += 1
            
            H12_Ring_System_Count.append(ring_systems)
        
        return H12_Ring_System_Count



    def get_H13_Charged_Atom_Count(self):
        H13_Charged_Atom_Count = []
        for mol in tqdm(self.mols):
            charged_atom_count = sum(1 for atom in mol.GetAtoms() if atom.GetFormalCharge() != 0)
            H13_Charged_Atom_Count.append(charged_atom_count)
        return H13_Charged_Atom_Count
    
    def get_H14_Net_Charge(self):
        H14_Net_Charge = []
        for mol in tqdm(self.mols):
            net_charge = rdmolops.GetFormalCharge(mol)
            H14_Net_Charge.append(net_charge)
        return H14_Net_Charge
    
    def get_H15_Carbon_SP3_Hybridisation_Ratio(self):
        """
        Calculate the fraction of sp3 hybridized carbon atoms for each molecule
        Returns:
        list: List of sp3 carbon fractions
        """
        H15_Carbon_SP3_Hybridisation_Ratio = []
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
            H15_Carbon_SP3_Hybridisation_Ratio.append(fraction_sp3_carbon)
        return H15_Carbon_SP3_Hybridisation_Ratio
    
    def get_H16_Chiral_Centre_to_Heavy_Atom_Ratio(self):
        H16_Chiral_Centre_to_Heavy_Atom_Ratio = []
        for i, mol in enumerate(tqdm(self.mols)):
            chiral_centers = Chem.FindMolChiralCenters(
                mol,
                includeUnassigned=True,
                includeCIP=True,
                useLegacyImplementation=False
            )
            num_chiral_centers = len(chiral_centers)
            chiral_centers_normalized = (num_chiral_centers / self.HA[i]) if self.HA[i] > 0 else 0.0
            H16_Chiral_Centre_to_Heavy_Atom_Ratio.append(chiral_centers_normalized)
        return H16_Chiral_Centre_to_Heavy_Atom_Ratio
    

    def get_H17_Degree_of_Unsaturation_Index(self):
        """
        Here we calculate DOU is further calculated using the (empirical) equation:
        moleculeUnsaturation = (numCarbons) – [(numHydrogens)/2] – [(numHalogens)/2]
        + [(numNitrogens)/2] + [(numPhosphorus)/2] + 1 + [(netFormalCharge)/2]
        We considered P the same as N. Chalcogen (氧组元素) does not contribute to DOU cal.

        Hydrogen atoms are counted using both explicit hydrogen atoms and
        implicit/explicit hydrogen counts stored on heavy atoms. Formal charge
        is included as a correction term, but charged molecules may still need
        molecule-specific interpretation.
        """
        H17_Degree_of_Unsaturation_Index = []
        for mol in tqdm(self.mols):
            num_carbons = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')

            # Count explicit H atoms plus H counts attached to heavy atoms.
            num_hydrogens = (
                sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 1)
                + sum(atom.GetTotalNumHs() for atom in mol.GetAtoms() if atom.GetAtomicNum() != 1)
            )

            # Count Pnictogen (氮族元素) atoms
            num_Pnictogen = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() in ['N','P'])
            num_halogens = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() in ['F', 'Cl', 'Br', 'I'])
            net_charge = rdmolops.GetFormalCharge(mol)

            molecule_unsaturation = (
                num_carbons
                - (num_hydrogens / 2)
                - (num_halogens / 2)
                + (num_Pnictogen / 2)
                + 1
                + (net_charge / 2)
            )

            if abs(molecule_unsaturation) < 1e-12:
                molecule_unsaturation = 0.0

            H17_Degree_of_Unsaturation_Index.append(molecule_unsaturation)
        return H17_Degree_of_Unsaturation_Index
    
    def get_H18_Hydrophilic_Index(self):
        H18_Hydrophilic_Index = []
        for mol in tqdm(self.mols):
            hy = molproperty.CalculateHydrophilicityFactor(mol)
            H18_Hydrophilic_Index.append(hy)
        return H18_Hydrophilic_Index
    
    def calculate_all_group_h(self):
        """Calculate all Group H descriptors and return as a DataFrame"""
        results = pd.DataFrame({
          "H01_Heavy_Atom_Count": self.get_H01_Heavy_Atom_Count(),
          "H02_Carbon_Atom_Count": self.get_H02_Carbon_Atom_Count(),
          "H03_Exocyclic_Atom_Count": self.get_H03_Exocyclic_Atom_Count(),
          "H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count": self.get_H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count(),
          "H05_Atom_in_Conjugated_Ring_Count": self.get_H05_Atom_in_Conjugated_Ring_Count(),
          "H06_Bond_Count": self.get_H06_Bond_Count(),
          "H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count": self.get_H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count(),
          "H08_Ring_Count": self.get_H08_Ring_Count(),
          "H09_Aromatic_Ring_Count": self.get_H09_Aromatic_Ring_Count(),
          "H10_Hetero_Ring_Count": self.get_H10_Hetero_Ring_Count(),
          "H11_Simple_Ring_Count": self.get_H11_Simple_Ring_Count(),
          "H12_Ring_System_Count": self.get_H12_Ring_System_Count(),
          "H13_Charged_Atom_Count": self.get_H13_Charged_Atom_Count(),
          "H14_Net_Charge": self.get_H14_Net_Charge(),
          "H15_Carbon_SP3_Hybridisation_Ratio": self.get_H15_Carbon_SP3_Hybridisation_Ratio(),
          "H16_Chiral_Centre_to_Heavy_Atom_Ratio": self.get_H16_Chiral_Centre_to_Heavy_Atom_Ratio(),
          "H17_Degree_of_Unsaturation_Index": self.get_H17_Degree_of_Unsaturation_Index(),
          "H18_Hydrophilic_Index": self.get_H18_Hydrophilic_Index(),
        
        })
        return results