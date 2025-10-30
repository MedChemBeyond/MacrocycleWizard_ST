# MacrocycleWizard/Onion/Onion.py

"""
Onion Module: Layered Scaffold Analysis

This module provides methods to extract various scaffold representations
from macrocyclic molecules, including ring SMILES, peripheral structures,
and Murcko scaffolds.
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold

from ..base import MacrocycleCalculator


class OnionAnalyzer(MacrocycleCalculator):
    """
    OnionAnalyzer: Extract and analyze molecule scaffolds layer by layer
    
    This class provides methods to extract various scaffold representations
    from macrocyclic molecules following the same pattern as other descriptor groups.
    """
    
    def get_macrocycle_ring_smiles(self):
        """
        Macrocycle Ring SMILES (Stripped)
        
        Extract the stripped macrocycle ring SMILES for each molecule.
        """
        ring_smiles = []
        for mol in tqdm(self.ring_mol_stripped):
            macrocycle_ring_smiles = Chem.MolToSmiles(mol)
            ring_smiles.append(macrocycle_ring_smiles)
        return ring_smiles
    
    def get_macrocycle_peripheral_smiles(self):
        """
        Macrocycle Peripheral SMILES
        
        Extract the peripheral structure SMILES including side chains
        and small rings attached to the macrocycle.
        """
        def get_single_ring_smiles(mol_index):
            """Helper function to compute single molecule ring SMILES"""
            if hasattr(self, 'ring_mol_stripped') and mol_index < len(self.ring_mol_stripped):
                return Chem.MolToSmiles(self.ring_mol_stripped[mol_index])
            return ""
        
        peripheral_smiles_list = []
        for i, mol in enumerate(tqdm(self.mols)):
            ri = mol.GetRingInfo()
            atoms_ring = set(max(ri.AtomRings(), key=len))
            peripheral_atoms = set()
            
            # Find peripheral atoms connected to the macrocycle
            for ring_atom_idx in atoms_ring:
                ring_atom = mol.GetAtomWithIdx(ring_atom_idx)
                for neighbor in ring_atom.GetNeighbors():
                    neighbor_idx = neighbor.GetIdx()
                    if neighbor_idx not in atoms_ring and neighbor.GetSymbol() != 'H':
                        if neighbor.IsInRing():
                            # Include small rings connected to macrocycle
                            for ring in ri.AtomRings():
                                if neighbor_idx in ring:
                                    if len(ring) <= 3:
                                        connection_points = sum(1 for atom_idx in ring if any(
                                            neigh.GetIdx() in atoms_ring 
                                            for neigh in mol.GetAtomWithIdx(atom_idx).GetNeighbors()
                                        ))
                                        if connection_points >= 1:
                                            peripheral_atoms.update(ring)
                        else:
                            peripheral_atoms.add(neighbor_idx)
            
            # Generate SMILES for peripheral structure
            if peripheral_atoms:
                atoms_to_use = list(peripheral_atoms.union(atoms_ring))
                try:
                    peripheral_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=atoms_to_use,kekuleSmiles=True)
                    peripheral_smiles_list.append(peripheral_smiles)
                except:
                    # Fallback to ring SMILES if error occurs
                    peripheral_smiles_list.append(get_single_ring_smiles(i))
            else:
                # No peripheral atoms found, use ring SMILES
                peripheral_smiles_list.append(get_single_ring_smiles(i))
                
        return peripheral_smiles_list
    
    def get_macrocycle_ring_smiles_nonstripped(self):
        """
        Macrocycle Ring SMILES (Non-stripped)
        
        Extract the non-stripped macrocycle ring SMILES for each molecule.
        """
        ring_smiles_nonstripped = []
        for mol in tqdm(self.ring_mol):
            macrocycle_ring_smiles_nonstripped = Chem.MolToSmiles(mol)
            ring_smiles_nonstripped.append(macrocycle_ring_smiles_nonstripped)
        return ring_smiles_nonstripped
    
    def get_murcko_scaffold_smiles(self):
        """
        Murcko Scaffold SMILES
        
        Get Murcko scaffold SMILES for each molecule.
        The Murcko scaffold is the core structure obtained by removing
        side chains while retaining all ring systems and linkers.
        """
        murcko_scaffold_smiles = []
        for mol in tqdm(self.mols):
            # Skip invalid molecules
            if mol is None:
                murcko_scaffold_smiles.append(None)
                continue
            # Get scaffold directly from RDKit
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            scaffold_smiles = Chem.MolToSmiles(scaffold)
            murcko_scaffold_smiles.append(scaffold_smiles)
        return murcko_scaffold_smiles

    def get_generic_murcko_scaffold_smiles(self):
        """
        Generic Murcko Scaffold SMILES
        
        Get generic Murcko scaffold SMILES for each molecule.
        The generic scaffold replaces all atoms with carbon and all
        bonds with single bonds, representing only the topological skeleton.
        """
        generic_murcko_scaffold_smiles = []
        for mol in tqdm(self.mols):
            # Skip invalid molecules
            if mol is None:
                generic_murcko_scaffold_smiles.append(None)
                continue
            # Get scaffold and make it generic
            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
            generic_scaffold = MurckoScaffold.MakeScaffoldGeneric(scaffold)
            generic_scaffold_smiles = Chem.MolToSmiles(generic_scaffold)
            generic_murcko_scaffold_smiles.append(generic_scaffold_smiles)
        return generic_murcko_scaffold_smiles
    
    def get_all_onion_layers(self):
        """
        Get all onion layer representations in a single DataFrame
        
        Returns:
            pandas.DataFrame: DataFrame containing all onion layer representations
                from the core ring to peripheral structures and Murcko scaffolds
        """
        import pandas as pd
        
        # Get all onion layers
        ring_smiles = self.get_macrocycle_ring_smiles()
        peripheral_smiles = self.get_macrocycle_peripheral_smiles()
        ring_smiles_nonstripped = self.get_macrocycle_ring_smiles_nonstripped()
        #murcko_scaffolds = self.get_murcko_scaffold_smiles()
        #generic_scaffolds = self.get_generic_murcko_scaffold_smiles()
        
        # Create DataFrame with original SMILES and all onion layers
        onion_df = pd.DataFrame({
            'SMILES': self.smiles,
            'Macrocycle_Ring_SMILES': ring_smiles,
            'Macrocycle_Peripheral_SMILES': peripheral_smiles,
            'Macrocycle_Ring_SMILES_Nonstripped': ring_smiles_nonstripped,
            #'Murcko_Scaffold_SMILES': murcko_scaffolds,
            #'Generic_Murcko_Scaffold_SMILES': generic_scaffolds
        })
        
        return onion_df