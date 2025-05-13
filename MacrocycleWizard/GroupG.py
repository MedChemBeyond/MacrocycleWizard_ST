# Group G: The RING interactions with the MC RINGs related molecular descriptors.
from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
import pandas as pd
from .base import _get_macrocycle_ring_mol_2, _get_chemically_relevant_rings, _identify_bridge_rings, _count_bridge_atoms_in_macrocycle
from .base import _get_macrocycle_spiro_atom_count, _get_macrocycle_fused_bond_count, _get_macrocycle_bridge_rings_count, _get_macrocycle_bridge_atoms_count
from .base import MacrocycleCalculator

class GroupG(MacrocycleCalculator):
    def get_G01_Spiro_atom_Normalised(self):

        """ 
        If the Spiro Ring is attached to a bridge ring inside the MC Ring, it does not count. 
        The molD Caluculated here is a little different from Viarengo-Baker et al.,2021. Here we
        only count the spiro ATOMS not the RINGS. This is similar while calculate later. 
        """

        G01_Spiro_atom_Normalised = []
        for mol, ring_size in tqdm(zip(self.mols, self.ring_size)):
            spiro_count = _get_macrocycle_spiro_atom_count(mol)
            if ring_size > 0:
                normalised_value = spiro_count / ring_size
            else:
                normalised_value = 0
            G01_Spiro_atom_Normalised.append(normalised_value)

        return G01_Spiro_atom_Normalised
    
    def get_G02_Fused_bond_Normalised(self):
        """
        Here we define the fused ring by: 
        i) There are and only are two shared atoms with the MC ring
        ii) The distance of the shared atoms is 1 (ie form one bond). 
        With the definition, we count the BONDS in the fused ring. 

        Notice ⚠️： we are counting the BONDS, not rings nor atoms.
        """
        G02_Fused_bond_Normalised = []

        for mol, ring_size in tqdm(zip(self.mols, self.ring_size)):
            fused_bond_count = _get_macrocycle_fused_bond_count(mol)
            if ring_size > 0:
                normalised_value = fused_bond_count / ring_size
            else:
                normalised_value = 0
            G02_Fused_bond_Normalised.append(normalised_value)
        return G02_Fused_bond_Normalised
    
    def get_G03_Bridgehead_atoms_Normalised(self):

        """
        In RDKit,calculation of Bridgehead_atoms is provide. We use the the function directly.
        However, if the Bridgehead_atoms is in the MC ring is hard to detect, so we:
        use the Total Bridgehead_atoms - Fragment Bridgehead_atoms
        """

        G03_Bridgehead_atoms_Normalised = []
        
        for mol, ring_mol, ring_size, fragments in tqdm(zip(
            self.mols, 
            self.ring_mol, 
            self.ring_size,
            self.fragment_smiles
        )):
            total_bridgehead = rdMolDescriptors.CalcNumBridgeheadAtoms(mol)
            substituent_bridgehead = 0
            if fragments:
                for frag_smi in fragments:
                    frag_mol = Chem.MolFromSmiles(frag_smi)
                    if frag_mol:
                        frag_ring_info = frag_mol.GetRingInfo()
                        for atom in frag_mol.GetAtoms():
                            if frag_ring_info.NumAtomRings(atom.GetIdx()) >= 2:
                                substituent_bridgehead += 1
            macrocycle_bridgehead = max(0, total_bridgehead - substituent_bridgehead)
            normalised_value = macrocycle_bridgehead / ring_size if ring_size > 0 else 0
            G03_Bridgehead_atoms_Normalised.append(normalised_value)
            
        return G03_Bridgehead_atoms_Normalised
    def get_G04_Bridge_Rings_Normalised(self):
        """
        Define Bridge Ring as:
        i) A ring that has three or more atoms in common with the main ring (MC)
        ii) A ring that has two atoms in common with the main ring, but the two atoms are not adjacent on the main ring

        Count the number of Bridge Rings and normalize them according to the size of the main ring
        """
        G04_Bridge_Rings_Normalised = []

        for mol, ring_size in tqdm(zip(self.mols, self.ring_size)):
            bridge_rings_count = _get_macrocycle_bridge_rings_count(mol)

            if ring_size > 0:
                normalised_value = bridge_rings_count / ring_size
            else:
                normalised_value = 0

            G04_Bridge_Rings_Normalised.append(normalised_value)

        return G04_Bridge_Rings_Normalised
    
    def get_G05_Bridge_Atoms_Normalised(self):
        """
        G05: Normalized count of bridge atoms in the macrocycle

        Counts atoms in the macrocycle that are part of bridge rings,
        including bridge head atoms. Normalized by macrocycle size.
        """
        G05_Bridge_Atoms_Normalised = []
        for mol, ring_size in tqdm(zip(self.mols, self.ring_size)):
            bridge_atoms_count = _get_macrocycle_bridge_atoms_count(mol)
            if ring_size > 0:
                normalised_value = bridge_atoms_count / ring_size
            else:
                normalised_value = 0
            G05_Bridge_Atoms_Normalised.append(normalised_value)
        return G05_Bridge_Atoms_Normalised
    
    def get_G06_Restricted_Fraction(self):
        """
        G06: Restricted Fraction (Restricted/N)

        Count of bonds in the macrocycle that are rigidified:
        - Bonds that are part of a ring fusion
        - Bridge bonds
        - Amide bonds
        - Double, triple and aromatic bonds

        Normalized to the macrocycle size.
        """
        G06_Restricted_Fraction = []

        for mol, ring_size in tqdm(zip(self.mols, self.ring_size)):
            # Skip if no macrocycle
            if ring_size == 0:
                G06_Restricted_Fraction.append(0.0)
                continue

            # Get macrocycle atoms and bonds
            _, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)
            macrocycle_atoms_set = set(macrocycle_atoms)

            # Get macrocycle bonds
            macrocycle_bonds = []
            for i in range(len(macrocycle_atoms)):
                atom1 = macrocycle_atoms[i]
                atom2 = macrocycle_atoms[(i+1) % len(macrocycle_atoms)]
                bond = mol.GetBondBetweenAtoms(atom1, atom2)
                if bond:
                    macrocycle_bonds.append(bond.GetIdx())

            # 1. Fused bonds - reuse existing function
            fused_bond_count = _get_macrocycle_fused_bond_count(mol)
            fused_bonds = []

            # Get the actual fused bonds (not just the count)
            ri = mol.GetRingInfo()
            rings = ri.AtomRings()
            for ring in rings:
                if set(ring) == macrocycle_atoms_set:
                    continue
                
                shared_atoms = set(ring).intersection(macrocycle_atoms_set)
                if len(shared_atoms) == 2:
                    shared_atoms_list = list(shared_atoms)
                    bond = mol.GetBondBetweenAtoms(shared_atoms_list[0], shared_atoms_list[1])
                    if bond and bond.GetIdx() in macrocycle_bonds:
                        fused_bonds.append(bond.GetIdx())

            # 2. Bridge bonds
            bridge_rings = _identify_bridge_rings(mol, _get_chemically_relevant_rings(mol))
            bridge_bonds = []

            # Find bridge head atoms
            for ring in bridge_rings:
                ring_atoms = set(ring)
                bridge_head_atoms = ring_atoms.intersection(macrocycle_atoms_set)

                # For each bridge head atom, find bonds with adjacent atoms in the macrocycle
                for head_idx in bridge_head_atoms:
                    for atom in mol.GetAtomWithIdx(head_idx).GetNeighbors():
                        adj_idx = atom.GetIdx()
                        # Ensure adjacent atom is also in the macrocycle
                        if adj_idx in macrocycle_atoms_set:
                            bond = mol.GetBondBetweenAtoms(head_idx, adj_idx)
                            if bond and bond.GetIdx() in macrocycle_bonds:
                                bridge_bonds.append(bond.GetIdx())

            # 3. Amide bonds
            amide_pattern = Chem.MolFromSmarts('[CX3](=[OX1])[NX3]')
            matches = mol.GetSubstructMatches(amide_pattern)
            amide_bonds = []

            for match in matches:
                c_idx, o_idx, n_idx = match
                # Check if C-N bond is in the macrocycle
                if c_idx in macrocycle_atoms_set and n_idx in macrocycle_atoms_set:
                    bond = mol.GetBondBetweenAtoms(c_idx, n_idx)
                    if bond:
                        amide_bonds.append(bond.GetIdx())

            # 4. Multiple bonds (double, triple, aromatic)
            multiple_bonds = []
            for bond in mol.GetBonds():
                begin_idx = bond.GetBeginAtomIdx()
                end_idx = bond.GetEndAtomIdx()

                # Check if bond is in the macrocycle
                if begin_idx in macrocycle_atoms_set and end_idx in macrocycle_atoms_set:
                    bond_type = bond.GetBondType()
                    if (bond_type == Chem.BondType.DOUBLE or 
                        bond_type == Chem.BondType.TRIPLE or 
                        bond_type == Chem.BondType.AROMATIC):
                        multiple_bonds.append(bond.GetIdx())

            # Combine all restricted bonds (removing duplicates)
            all_restricted_bonds = set(fused_bonds + bridge_bonds + amide_bonds + multiple_bonds)

            # Calculate restricted fraction
            restricted_fraction = len(all_restricted_bonds) / ring_size
            G06_Restricted_Fraction.append(restricted_fraction)

        return G06_Restricted_Fraction
    
    def calculate_all_group_g(self):
        """Calculate all Group G descriptors and return as a DataFrame"""
        print("Calculating Group G descriptors...")
        results = pd.DataFrame({
            "G01_Spiro_atom_Normalised": self.get_G01_Spiro_atom_Normalised(),
            "G02_Fused_bond_Normalised": self.get_G02_Fused_bond_Normalised(),
            "G03_Bridgehead_atoms_Normalised": self.get_G03_Bridgehead_atoms_Normalised(),
            "G04_Bridge_Rings_Normalised": self.get_G04_Bridge_Rings_Normalised(),
            "G05_Bridge_Atoms_Normalised": self.get_G05_Bridge_Atoms_Normalised(),
            "G06_Restricted_Fraction": self.get_G06_Restricted_Fraction()
        })
        print("Group G calculations complete!")
        return results
       