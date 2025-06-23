"""
Scaffold module: Based on Group J, provides non-numeric molecular descriptors
Includes macrocycle SMILES, scaffold SMILES, and other structural representations
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold

from .base import MacrocycleCalculator

class ScaffoldAnalyzer(MacrocycleCalculator):
    """
    ScaffoldAnalyzer: Extract and analyze molecule scaffolds
    
    This class provides methods to extract various scaffold representations
    from macrocyclic molecules, including ring SMILES, peripheral structures,
    and Murcko scaffolds.
    """
    
    def get_J01_macrocycle_ring_smiles(self):
        J01_ring_smiles = []
        for mol in tqdm(self.ring_mol_stripped):
            macrocycle_ring_smiles = Chem.MolToSmiles(mol)
            J01_ring_smiles.append(macrocycle_ring_smiles)
        return J01_ring_smiles

    def get_J02_macrocycle_peripheral_smiles(self):
        def get_single_J01_ring_smiles(mol_index):
            """Get J01 ring smiles for a single molecule index for fallback"""
            if hasattr(self, 'ring_mol_stripped') and mol_index < len(self.ring_mol_stripped):
                return Chem.MolToSmiles(self.ring_mol_stripped[mol_index])
            return ""
        
        J02_peripheral_smiles_list = []
        for i, mol in enumerate(tqdm(self.mols)):
            ri = mol.GetRingInfo()
            atoms_ring = set(max(ri.AtomRings(), key=len))
            peripheral_atoms = set()
            peripheral_groups = []
            
            for ring_atom_idx in atoms_ring:
                ring_atom = mol.GetAtomWithIdx(ring_atom_idx)
                for neighbor in ring_atom.GetNeighbors():
                    neighbor_idx = neighbor.GetIdx()
                    if neighbor_idx not in atoms_ring and neighbor.GetSymbol() != 'H':
                        if neighbor.IsInRing():
                            for ring in ri.AtomRings():
                                if neighbor_idx in ring:
                                    if len(ring) <= 3:
                                        connection_points = sum(1 for atom_idx in ring if any(
                                            neigh.GetIdx() in atoms_ring for neigh in mol.GetAtomWithIdx(atom_idx).GetNeighbors()))
                                        if connection_points >= 1:
                                            peripheral_atoms.update(ring)
                        else:
                            peripheral_atoms.add(neighbor_idx)
            
            if peripheral_atoms:
                atoms_to_use = list(peripheral_atoms.union(atoms_ring))
                try:
                    peripheral_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=atoms_to_use)
                    J02_peripheral_smiles_list.append(peripheral_smiles)
                except:
                    J02_peripheral_smiles_list.append(get_single_J01_ring_smiles(i))
            else:
                # If no peripheral atoms found, fallback to J01 ring smiles
                J02_peripheral_smiles_list.append(get_single_J01_ring_smiles(i))
                
        return J02_peripheral_smiles_list
    
    def get_J03_macrocycle_ring_smiles_nonstripped(self):
        J03_macrocycle_ring_smiles_nonstripped = []
        for mol in tqdm(self.ring_mol):
            macrocycle_ring_smiles_nonstripped = Chem.MolToSmiles(mol)
            J03_macrocycle_ring_smiles_nonstripped.append(macrocycle_ring_smiles_nonstripped)
        return J03_macrocycle_ring_smiles_nonstripped
    
    def get_J04_murcko_scaffold_smiles(self):
        """Get Murcko scaffold SMILES for each molecule"""
        J04_murcko_scaffold_smiles = []
        for mol in tqdm(self.mols):
            # Skip invalid molecules
            if mol is None:
                J04_murcko_scaffold_smiles.append(None)
                continue
            # Get scaffold directly from RDKit
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            scaffold_smiles = Chem.MolToSmiles(scaffold)
            J04_murcko_scaffold_smiles.append(scaffold_smiles)
        return J04_murcko_scaffold_smiles

    def get_J05_generic_murcko_scaffold_smiles(self):
        """Get generic Murcko scaffold SMILES for each molecule"""
        J05_generic_murcko_scaffold_smiles = []
        for mol in tqdm(self.mols):
            # Skip invalid molecules
            if mol is None:
                J05_generic_murcko_scaffold_smiles.append(None)
                continue
            # Get scaffold and make it generic directly from RDKit
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            generic_scaffold = MurckoScaffold.MakeScaffoldGeneric(scaffold)
            generic_scaffold_smiles = Chem.MolToSmiles(generic_scaffold)
            J05_generic_murcko_scaffold_smiles.append(generic_scaffold_smiles)
        return J05_generic_murcko_scaffold_smiles
    
    def get_all_scaffolds(self):
        """
        Get all scaffold representations in a single DataFrame
        
        Returns:
            pandas.DataFrame: DataFrame containing all scaffold representations
        """
        import pandas as pd
        
        # Get all scaffold types
        ring_smiles = self.get_J01_macrocycle_ring_smiles()
        peripheral_smiles = self.get_J02_macrocycle_peripheral_smiles()
        ring_smiles_nonstripped = self.get_J03_macrocycle_ring_smiles_nonstripped()
        murcko_scaffolds = self.get_J04_murcko_scaffold_smiles()
        generic_scaffolds = self.get_J05_generic_murcko_scaffold_smiles()
        
        # Create DataFrame with original SMILES and all scaffold representations
        scaffolds_df = pd.DataFrame({
            'J01_Macrocycle_Ring_SMILES': ring_smiles,
            'J02_Macrocycle_Peripheral_SMILES': peripheral_smiles,
            'J03_Macrocycle_Ring_SMILES_Nonstripped': ring_smiles_nonstripped,
            'J04_Murcko_Scaffold_SMILES': murcko_scaffolds,
            'J05_Generic_Murcko_Scaffold_SMILES': generic_scaffolds
        })
        
        return scaffolds_df