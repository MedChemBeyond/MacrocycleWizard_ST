"""MacrocycleWizard/MolD/specific/GroupB.py"""

"""
Macrocycle Ring Structural Descriptors.
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import Descriptors
from ..base import MacrocycleCalculator
from ..base import _get_macrocycle_ring_mol_2
import pandas as pd


class GroupB(MacrocycleCalculator):
    def _get_sub_amide_count_for_mol(self, mol):
        macrocycle_mol = self.ring_mol[self.mols.index(mol)]
        if macrocycle_mol is None:
            return 0
        sub_amide_smart = Chem.MolFromSmarts('[#6](=[#8])-[#7;H0]')
        return len(macrocycle_mol.GetSubstructMatches(sub_amide_smart))
    
    def _get_free_amide_count_for_mol(self, mol):
        macrocycle_mol = self.ring_mol[self.mols.index(mol)]
        if macrocycle_mol is None:
            return 0
        free_amide_smart = Chem.MolFromSmarts('[Nh][CX3]=[O]')
        return len(macrocycle_mol.GetSubstructMatches(free_amide_smart))
    
 
    def _trace_group_from_atom(self, mol, start_atom_idx, ring_atoms, max_depth=1):
        group_atoms = [start_atom_idx]
        
        start_atom = mol.GetAtomWithIdx(start_atom_idx)
        for neigh in start_atom.GetNeighbors():
            if neigh.GetIdx() in ring_atoms:
                group_atoms.append(neigh.GetIdx())
        
        return group_atoms

    def get_B01_Normalised_Ring_Ratio(self):
        B01_Normalised_Ring_Ratio = []
        for ring_size, ha in tqdm(zip(self.ring_size, self.HA)):
            Normalised_Ring_Size = ring_size / ha if ha > 0 else 0.0
            B01_Normalised_Ring_Ratio.append(Normalised_Ring_Size)
        return B01_Normalised_Ring_Ratio
    
    def get_B02_Macrocycle_Fsp3_Ratio(self):
        B02_Macrocycle_Fsp3_Ratio = []
        for mol, ring_size in tqdm(zip(self.mols, self.ring_size)):
            if ring_size == 0:
                B02_Macrocycle_Fsp3_Ratio.append(0)
                continue

            try:
                _, atoms_ring = _get_macrocycle_ring_mol_2(mol)
            except ValueError:
                B02_Macrocycle_Fsp3_Ratio.append(0)
                continue

            # Count hybridization on the original molecule so atom properties are preserved.
            mc_sp3_carbons = sum(
                1 for orig_idx in atoms_ring
                if mol.GetAtomWithIdx(orig_idx).GetSymbol() == 'C'
                and mol.GetAtomWithIdx(orig_idx).GetHybridization() == Chem.HybridizationType.SP3
            )
    
            macrocycle_fsp3 = mc_sp3_carbons / ring_size
            B02_Macrocycle_Fsp3_Ratio.append(macrocycle_fsp3)
        
        return B02_Macrocycle_Fsp3_Ratio
     
    
    def get_B03_Ring_Chiral_Centre_Normalised(self):
        B03_Ring_Chiral_Centre_Normalised = []

        for i, mol in enumerate(tqdm(self.mols)):
            # Keep the stereochem information 
            mol_copy = Chem.Mol(mol)  
            _, atoms_ring = _get_macrocycle_ring_mol_2(mol_copy)

            all_chiral_centers = Chem.FindMolChiralCenters(
                mol_copy, includeUnassigned=True, useLegacyImplementation=False
            )

            # Original version: only count carbon chiral centers in the ring
            # carbon_chiral_centers_in_ring = []
            # for atom_idx, chirality in all_chiral_centers:
            #     atom = mol_copy.GetAtomWithIdx(atom_idx)
            #     if atom.GetSymbol() == 'C' and atom_idx in atoms_ring:
            #         carbon_chiral_centers_in_ring.append((atom_idx, chirality))
            # num_carbon_chiral_centers = len(carbon_chiral_centers_in_ring)

            # Modified version: count all chiral centers in the ring, not limited to carbon atoms

            chiral_centers_in_ring = []
            for atom_idx, chirality in all_chiral_centers:
                if atom_idx in atoms_ring:
                    chiral_centers_in_ring.append((atom_idx, chirality))

            num_chiral_centers = len(chiral_centers_in_ring)

            ring_size = self.ring_size[i]

            if ring_size > 0:
                chiral_centers_normalised = num_chiral_centers / ring_size
            else:
                chiral_centers_normalised = 0

            B03_Ring_Chiral_Centre_Normalised.append(chiral_centers_normalised)

        return B03_Ring_Chiral_Centre_Normalised

    def get_B04_Ring_Complexity_Carbon(self):
        """
        Calculate Ring Complexity with only consider Carbon (rComplxC).
        
        Formula:
        rComplxC = [2(rC) - rCH ] / [2rC]
        
        Where:
        - rC: Number of carbon atoms in the main macrocycle ring
        - rCH: Number of C-H bonds in the main macrocycle ring (explicit and implicit)
    
        """
        B04_Ring_Complexity_Carbon = []
        
        for mol in tqdm(self.mols):
            if mol is None:
                B04_Ring_Complexity_Carbon.append(0)
                continue
            mol = Chem.AddHs(mol)
            #AllChem.EmbedMolecule(mol)
            rings = mol.GetRingInfo().AtomRings()
            if not rings:
                B04_Ring_Complexity_Carbon.append(0)
                continue
            largest_ring = max(rings, key=len)
            ring_atoms_idx = set(largest_ring)
    
            num_MC_carbons = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                atomic_num = atom.GetAtomicNum()
                if atomic_num == 6:  
                    num_MC_carbons += 1
    
            num_MC_carbon_H_bonds = 0
            for idx in ring_atoms_idx:
                atom = mol.GetAtomWithIdx(idx)
                if atom.GetAtomicNum() == 6:  
                    neighbors = [neigh for neigh in atom.GetNeighbors()]
                    num_h_neighbors = sum(1 for neigh in neighbors if neigh.GetAtomicNum() == 1)
                    num_MC_carbon_H_bonds += num_h_neighbors
    
            numerator = (2 * num_MC_carbons) - num_MC_carbon_H_bonds
    
            denominator = (2 * num_MC_carbons)
            if denominator != 0:
                ring_complexity = numerator / denominator
            
            else:
                ring_complexity = 0
            
            B04_Ring_Complexity_Carbon.append(ring_complexity)
    
        return B04_Ring_Complexity_Carbon
    
    def get_B05_Ring_Complexity_Heteroatom(self):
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
        B05_Ring_Complexity_Heteroatom = []
        
        for mol in tqdm(self.mols):
            if mol is None:
                B05_Ring_Complexity_Heteroatom.append(0)
                continue
            mol = Chem.AddHs(mol)
            #AllChem.EmbedMolecule(mol)
            rings = mol.GetRingInfo().AtomRings()
            if not rings:
                B05_Ring_Complexity_Heteroatom.append(0)
                continue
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
            
            B05_Ring_Complexity_Heteroatom.append(ring_complexity)
        return B05_Ring_Complexity_Heteroatom
    
    def get_B06_Macrocycle_Amide_Ratio(self):
            B06_Macrocycle_Amide_Ratio = []
            for MRS, mol in enumerate(tqdm(self.mols)):
                free_amide_count = self._get_free_amide_count_for_mol(mol)
                sub_amide_count = self._get_sub_amide_count_for_mol(mol)
                overall_amide_count = free_amide_count + sub_amide_count
                ring_size = self.ring_size[MRS]  
                amide_ratio = (overall_amide_count * 3 / ring_size) if ring_size > 0 else 0.0
                B06_Macrocycle_Amide_Ratio.append(amide_ratio)
            return B06_Macrocycle_Amide_Ratio

    def get_B07_Other_Macrocycle_Count(self):
        """
        Calculate the number of other macrocycles (excluding the largest one).
        A macrocycle is defined as a ring with 12 or more atoms.

        Deduplication logic:
        - Two rings are considered duplicates (same macrocycle) if they share ≥3 atoms 
          AND the shared atoms account for >50% of the smaller ring. 
        - This correctly handles cases where a bridge benzene ring is part of a macrocycle,
          avoiding double counting (e.g., paths 1,2,3,4 and 1,6,5,4 in benzene).
        """
        B07_Other_Macrocycle_Count = []
        MACROCYCLE_THRESHOLD = 12
        MIN_SHARED_ATOMS = 3  # Minimum number of shared atoms to consider as duplicate
        OVERLAP_RATIO_THRESHOLD = 0.5  # Shared atoms must be >50% of the smaller ring

        for idx, mol in enumerate(tqdm(self.mols, desc="B07 Num Other Macrocycle")):
            try:
                ri = mol.GetRingInfo()
                bond_rings = ri.BondRings()

                if not bond_rings:
                    B07_Other_Macrocycle_Count.append(0)
                    continue
                
                # Convert bond rings to atom rings
                atom_rings = []
                for bond_ring in bond_rings:
                    atoms_in_ring = set()
                    for bond_idx in bond_ring:
                        bond = mol.GetBondWithIdx(bond_idx)
                        atoms_in_ring.add(bond.GetBeginAtomIdx())
                        atoms_in_ring.add(bond.GetEndAtomIdx())
                    atom_rings.append(tuple(atoms_in_ring))

                # Filter macrocycles (≥12 atoms)
                macrocycles = [ring for ring in atom_rings if len(ring) >= MACROCYCLE_THRESHOLD]

                if not macrocycles:
                    B07_Other_Macrocycle_Count.append(0)
                    continue
                
                # Deduplicate macrocycles using the new logic
                unique_macrocycles = []

                for ring in macrocycles:
                    ring_set = set(ring)
                    is_duplicate = False

                    for unique_ring in unique_macrocycles:
                        unique_set = set(unique_ring)

                        # Calculate shared atoms
                        intersection = len(ring_set & unique_set)

                        # Calculate the size of the smaller ring
                        min_ring_size = min(len(ring_set), len(unique_set))

                        # Calculate overlap ratio relative to the smaller ring
                        overlap_ratio = intersection / min_ring_size if min_ring_size > 0 else 0

                        # Deduplication condition: 
                        # shared atoms ≥ 3 AND overlap ratio > 50%
                        if intersection >= MIN_SHARED_ATOMS and overlap_ratio > OVERLAP_RATIO_THRESHOLD:
                            is_duplicate = True
                            break
                        
                    if not is_duplicate:
                        unique_macrocycles.append(ring)

                # Count "other" macrocycles (excluding the first/largest one)
                other_macrocycles_count = max(0, len(unique_macrocycles) - 1)
                B07_Other_Macrocycle_Count.append(other_macrocycles_count)

            except Exception as e:
                print(f"Error processing molecule {idx}: {type(e).__name__}: {e}")
                B07_Other_Macrocycle_Count.append(0)

        return B07_Other_Macrocycle_Count
    
    def get_B08_Macrocycle_Exocyclic_Atom_Count(self):
        """
        Calculate the number of exocyclic atoms attached to the macrocycle via double or triple bonds.
        """
        B08_Macrocycle_Exocyclic_Atom_Count = []

        for mol in tqdm(self.mols):
            _, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)
            macrocycle_atoms_set = set(macrocycle_atoms)

            exocyclic_count = 0

            for bond in mol.GetBonds():
                begin_idx = bond.GetBeginAtomIdx()
                end_idx = bond.GetEndAtomIdx()

                # Check if the bond is a multiple bond (double or triple)
                bond_type = bond.GetBondType()
                if bond_type == Chem.BondType.DOUBLE or bond_type == Chem.BondType.TRIPLE:
                    # One atom in macrocycle, one atom outside
                    if (begin_idx in macrocycle_atoms_set and end_idx not in macrocycle_atoms_set):
                        exocyclic_count += 1
                    elif (end_idx in macrocycle_atoms_set and begin_idx not in macrocycle_atoms_set):
                        exocyclic_count += 1

            B08_Macrocycle_Exocyclic_Atom_Count.append(exocyclic_count)

        return B08_Macrocycle_Exocyclic_Atom_Count
    


    def calculate_all_group_b(self):
        """Calculate all Group B descriptors and return as a DataFrame"""
        results = pd.DataFrame({
          "B01_Normalised_Ring_Ratio": self.get_B01_Normalised_Ring_Ratio(),
          "B02_Macrocycle_Fsp3_Ratio": self.get_B02_Macrocycle_Fsp3_Ratio(),
          "B03_Ring_Chiral_Centre_Normalised": self.get_B03_Ring_Chiral_Centre_Normalised(),
          "B04_Ring_Complexity_Carbon": self.get_B04_Ring_Complexity_Carbon(),
          "B05_Ring_Complexity_Heteroatom": self.get_B05_Ring_Complexity_Heteroatom(),
          "B06_Macrocycle_Amide_Ratio": self.get_B06_Macrocycle_Amide_Ratio(),
          "B07_Other_Macrocycle_Count": self.get_B07_Other_Macrocycle_Count(),
          "B08_Macrocycle_Exocyclic_Atom_Count": self.get_B08_Macrocycle_Exocyclic_Atom_Count(),

        })
        return results
