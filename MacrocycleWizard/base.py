"""MacrocycleWizard/Base.py"""
import os
import sys
import glob
import io
import subprocess
import multiprocessing
from itertools import chain
# Third-party imports
import numpy as np
import pandas as pd
from tqdm import tqdm
from rdkit import Chem, DataStructs, rdBase, RDLogger
from rdkit.Chem import (
    Draw, PandasTools, AllChem, rdDepictor, rdMolDescriptors,
    rdFMCS, rdmolops, Descriptors, FragmentOnBonds
)

from rdkit.Chem.Draw import IPythonConsole, rdMolDraw2D
from rdkit.Chem.Lipinski import HeavyAtomCount, NumHAcceptors, NumHDonors
from rdkit.Chem.Descriptors import ExactMolWt, TPSA
from rdkit.Chem.Crippen import MolLogP
from rdkit.Chem.rdMolDescriptors import (
    CalcNumRotatableBonds, CalcKappa1, CalcKappa2,
    CalcNumHeteroatoms, CalcFractionCSP3
)
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from molvs import standardize_smiles
from PyBioMed.PyMolecule import topology,connectivity,molproperty
import networkx as nx
import warnings
warnings.filterwarnings("ignore", category=UserWarning, module="rdkit")
RDLogger.DisableLog('rdApp.*')



# Std the SMILES
def standardise(smiles):
    std_smiles = standardize_smiles(smiles)
    return standardize_smiles (smiles)

# Auxiliary Functions

## Get Macrocycle's Ring
def _get_macrocycle_ring_mol(mol, strip=False):
    if mol is None:
        return None
    mol = Chem.Mol(mol) # Make a copy
    Chem.RemoveStereochemistry(mol) 
    Chem.Kekulize(mol, clearAromaticFlags=True)
    ri = mol.GetRingInfo()
    atom_rings = ri.AtomRings()
    if not atom_rings:
        return None
    atoms_ring = max(atom_rings, key=len)
    if strip:
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=list(atoms_ring))
    else:
        query = Chem.MolFromSmarts('[!#1;!#7]~[R]*')
        matches = mol.GetSubstructMatches(query)
        atoms_to_use = list(atoms_ring) + [m[0] for m in matches]
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=atoms_to_use)
    macrocycle_mol = Chem.MolFromSmiles(macrocycle_smiles)
    if macrocycle_mol is None:
        return None
    # In some cases, the macrocycle fragment may be disconnected due to the presence of substituents. 
    # We need to ensure we get the largest connected component as the macrocycle ring.
    mol_frags = rdmolops.GetMolFrags(macrocycle_mol, asMols=True) 
    largest_mol = max(mol_frags, default=macrocycle_mol, key=lambda m: m.GetNumAtoms())
    return largest_mol

def _get_macrocycle_ring_mol_2(mol, strip=True):
    if mol is None:
        return None, ()
    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    ri = mol.GetRingInfo()
    atom_rings = ri.AtomRings()
    if not atom_rings:
        return None, ()
    atoms_ring = max(atom_rings, key=len)
    
    if strip:
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=list(atoms_ring))
    else:
        query = Chem.MolFromSmarts('[!#1;!#7]~[R]*')
        matches = mol.GetSubstructMatches(query)
        atoms_to_use = list(atoms_ring) + [m[0] for m in matches]
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=atoms_to_use)
    
    macrocycle_mol = Chem.MolFromSmiles(macrocycle_smiles)
    if macrocycle_mol is None:
        return None, ()
    mol_frags = rdmolops.GetMolFrags(macrocycle_mol, asMols=True)
    largest_mol = max(mol_frags, default=macrocycle_mol, key=lambda m: m.GetNumAtoms())
    return largest_mol, atoms_ring  # Return both

def _get_R_fragment_from_macrocycle(mol):
    R_fragments = []
    if mol is None:
        return R_fragments
    macrocycle_mol, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)
    if not macrocycle_atoms:
        return R_fragments
    remaining_atoms = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in macrocycle_atoms]
    
    if remaining_atoms:
        fragment_smi = AllChem.MolFragmentToSmiles(
            mol, 
            atomsToUse=remaining_atoms,
            bondsToUse=[b.GetIdx() for b in mol.GetBonds()],
            isomericSmiles=True,
            kekuleSmiles=True
        )

        for smi in fragment_smi.split('.'):
            try:
                cleaned = standardize_smiles(smi)
            except Exception:
                cleaned = smi
            if cleaned:  
                R_fragments.append(cleaned)
                #print(cleaned)
    
    return R_fragments


def _get_macrocycle_ring_size(mol):
    if mol is None:
        return 0
    atom_rings = mol.GetRingInfo().AtomRings()
    if not atom_rings:
        return 0
    return len(max(atom_rings, key=len))

def _get_heavy_atom_count(mol):
    if mol is None:
        return 0
    heavy_atom_count = mol.GetNumHeavyAtoms()
    return heavy_atom_count


def _get_macrocycle_spiro_atom_count(mol):

    _, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)
    macrocycle_atoms_set = set(macrocycle_atoms)
    ri = mol.GetRingInfo()
    rings = ri.AtomRings()
    
    # Check macrocycle spiro
    spiro_count = 0
    for atom_idx in macrocycle_atoms:
        rings_with_atom = [ring for ring in rings if atom_idx in ring]
        
        if len(rings_with_atom) < 2:
            continue  
        is_spiro = False
        for i, ring1 in enumerate(rings_with_atom):
            for ring2 in rings_with_atom[i+1:]:
                shared_atoms = set(ring1).intersection(set(ring2))
                if len(shared_atoms) == 1 and atom_idx in shared_atoms:
                    is_spiro = True
                    break
            if is_spiro:
                break
        if is_spiro:
            spiro_count += 1
    return spiro_count

def _get_macrocycle_fused_bond_count(mol):
    _, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)
    macrocycle_atoms_set = set(macrocycle_atoms)
    macrocycle_bonds = set()
    for i in range(len(macrocycle_atoms)):
        atom1 = macrocycle_atoms[i]
        atom2 = macrocycle_atoms[(i+1) % len(macrocycle_atoms)]
        bond = mol.GetBondBetweenAtoms(atom1, atom2)
        if bond:
            macrocycle_bonds.add(bond.GetIdx())
    counted_fused_bonds = set()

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
                counted_fused_bonds.add(bond.GetIdx())
    
    return len(counted_fused_bonds)

def _get_macrocycle_bridge_rings_count(mol):
    chem_rings = _get_chemically_relevant_rings(mol)
    if not chem_rings:
        return 0
    main_ring = max(chem_rings, key=len)
    main_ring_atoms = set(main_ring)
    bridge_rings = []
    for ring in chem_rings:
        if ring == main_ring:
            continue     
        ring_atoms = set(ring)
        common_atoms = ring_atoms.intersection(main_ring_atoms)
        if len(common_atoms) >= 3:
            bridge_rings.append(ring)
            continue
        if len(common_atoms) == 2:
            common_list = list(common_atoms)
            is_adjacent = False

            for bond in mol.GetBonds():
                begin_idx = bond.GetBeginAtomIdx()
                end_idx = bond.GetEndAtomIdx()
                if begin_idx in common_atoms and end_idx in common_atoms:
                    is_adjacent = True
                    break
            
            if not is_adjacent:
                bridge_rings.append(ring)
    
    return len(bridge_rings)

def _get_chemically_relevant_rings(mol):
    #sssr = Chem.GetSSSR(mol)
    sssr = mol.GetRingInfo().AtomRings() 
    chem_rings = []
    covered_bonds = set()
    
    for ring in sssr:
        ring_atoms = list(ring)
        is_aromatic = True
        for atom_idx in ring_atoms:
            if not mol.GetAtomWithIdx(atom_idx).GetIsAromatic():
                is_aromatic = False
                break
        
        if is_aromatic:
            ring_bonds = set()
            for bond in mol.GetBonds():
                begin_idx = bond.GetBeginAtomIdx()
                end_idx = bond.GetEndAtomIdx()
                if begin_idx in ring_atoms and end_idx in ring_atoms:
                    ring_bonds.add(bond.GetIdx())
            chem_rings.append(ring)
            covered_bonds.update(ring_bonds)
    
    for ring in sssr:
        ring_atoms = list(ring)
        if ring in chem_rings:
            continue
        
        ring_bonds = set()
        for bond in mol.GetBonds():
            begin_idx = bond.GetBeginAtomIdx()
            end_idx = bond.GetEndAtomIdx()
            if begin_idx in ring_atoms and end_idx in ring_atoms:
                ring_bonds.add(bond.GetIdx())
        if not ring_bonds.issubset(covered_bonds):
            chem_rings.append(ring)
            covered_bonds.update(ring_bonds)
    
    return chem_rings

def _identify_bridge_rings(mol, chem_rings):
    if not chem_rings:
        return []
    

    main_ring = max(chem_rings, key=len)
    main_ring_atoms = set(main_ring)
    
    #  Label bridge rings
    bridge_rings = []
    
    for ring in chem_rings:
        if ring == main_ring:
            continue
        
        ring_atoms = set(ring)
        common_atoms = ring_atoms.intersection(main_ring_atoms)
        
      
        if len(common_atoms) >= 3:
            bridge_rings.append(ring)
            continue
            
      
        if len(common_atoms) == 2:
            common_list = list(common_atoms)
            is_adjacent = False
            
    
            for bond in mol.GetBonds():
                begin_idx = bond.GetBeginAtomIdx()
                end_idx = bond.GetEndAtomIdx()
                if (begin_idx in common_atoms and end_idx in common_atoms):
                    is_adjacent = True
                    break
            
            if not is_adjacent:
                bridge_rings.append(ring)
    
    return bridge_rings


def _count_bridge_atoms_in_macrocycle(mol, macrocycle_atoms, bridge_rings):
    bridge_atoms_in_macrocycle = set()
    bridge_head_atoms = set()
    
    for ring in bridge_rings:
        ring_atoms = set(ring)
        shared = ring_atoms.intersection(macrocycle_atoms)
        outside = ring_atoms - macrocycle_atoms
        bridge_atoms_in_macrocycle.update(shared)
        # Bridgehead atoms are shared atoms directly bonded to non-macrocycle atoms of the bridge ring
        for atom_idx in shared:
            atom = mol.GetAtomWithIdx(atom_idx)
            if any(nb.GetIdx() in outside for nb in atom.GetNeighbors()):
                bridge_head_atoms.add(atom_idx)
    
    return bridge_atoms_in_macrocycle, bridge_head_atoms

def _get_macrocycle_bridge_atoms_count(mol):
    chem_rings = _get_chemically_relevant_rings(mol)
    
    if not chem_rings:
        return 0
    
    # Assume the largest ring is the macrocycle
    macrocycle = max(chem_rings, key=len)
    macrocycle_atoms = set(macrocycle)
    
    # Identify bridge rings
    bridge_rings = _identify_bridge_rings(mol, chem_rings)
    
    # Count bridge atoms in the macrocycle
    bridge_atoms_in_macro, _ = _count_bridge_atoms_in_macrocycle(mol, macrocycle_atoms, bridge_rings)
    
    return len(bridge_atoms_in_macro)

def _calculate_pair_spacing_for_bridged_rings(mol, connection_atoms, macrocycle_atoms):
    """
    Calculate distances (Pair_Spacing) between substituted atoms on the macrocycle,
    using a graph representation to handle bridged structures

    Note⚠️：The definition of Pair_Spacing is not same as (Viarengo-Baker et al.,2021) in that paper,
    the detour(the longest distance) are also consider. For example, in a 6-member ring, if 1,3 Sub
    the distance is both 1 and 3 

    """

    
    # Extract macrocycle atoms connected to substituents
    # If a macrocycle atom connects to multiple substituents, only use the first one
    connection_ring_atoms = []
    seen_ring_atoms = set()
    
    for _, ring_atom_idx in connection_atoms:
        if ring_atom_idx not in seen_ring_atoms:
            connection_ring_atoms.append(ring_atom_idx)
            seen_ring_atoms.add(ring_atom_idx)
    
    # Create graph structure for the macrocycle
    G = nx.Graph()
    
    # Add all macrocycle nodes
    for atom_idx in macrocycle_atoms:
        G.add_node(atom_idx)
    
    # Add all macrocycle edges
    for atom_idx in macrocycle_atoms:
        atom = mol.GetAtomWithIdx(atom_idx)
        for neighbor in atom.GetNeighbors():
            neighbor_idx = neighbor.GetIdx()
            if neighbor_idx in macrocycle_atoms:
                G.add_edge(atom_idx, neighbor_idx)
    
    # Dictionary to store Pair_Spacing values
    pair_spacings = {}
    
    # Calculate Pair_Spacing for each pair of substituted atoms
    n = len(connection_ring_atoms)
    for i in range(n):
        for j in range(i+1, n):
            atom1 = connection_ring_atoms[i]
            atom2 = connection_ring_atoms[j]
            
            # Use NetworkX to calculate shortest path
            if nx.has_path(G, atom1, atom2):
                shortest_path = nx.shortest_path(G, source=atom1, target=atom2)
                
                # Pair_Spacing = path length - 2
                pair_spacing = len(shortest_path) - 1 - 1  # First -1 for endpoints, second -1 as required
                
                # Store result
                pair_spacings[(atom1, atom2)] = pair_spacing
            else:
                # If no path exists, atoms are not on the same ring
                pair_spacings[(atom1, atom2)] = float('inf')
    
    return pair_spacings


class MacrocycleCalculator:
    # 类级别变量，用于存储预计算结果
    _cache = {}
    _initialized = False
    
    def __init__(self, list_of_smiles):
        cache_key = f"{list_of_smiles}"
        
        if cache_key not in MacrocycleCalculator._cache:
            print("Pre-calculating (only once)...\n")
            self.smiles = list_of_smiles
            self.mols = [Chem.MolFromSmiles(smi) for smi in self.smiles]
            self.ring_mol = [_get_macrocycle_ring_mol(mol, strip=False) for mol in tqdm(self.mols)]
            self.ring_mol_stripped = [_get_macrocycle_ring_mol(mol, strip=True) for mol in tqdm(self.mols)]
            self.ring_size = [mol.GetNumBonds() if mol is not None else 0 for mol in tqdm(self.ring_mol_stripped)]
            self.fragment_smiles = [_get_R_fragment_from_macrocycle(mol) for mol in tqdm(self.mols)]
            self.HA = [_get_heavy_atom_count(mol) for mol in tqdm(self.mols)]
            
            self.pair_spacings = []
            for mol in tqdm(self.mols):
                _, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)
                if mol is None or not macrocycle_atoms:
                    self.pair_spacings.append({})
                    continue
                connection_atoms = []
                for atom_idx in range(mol.GetNumAtoms()):
                    if atom_idx not in macrocycle_atoms:
                        for neighbor in mol.GetAtomWithIdx(atom_idx).GetNeighbors():
                            if neighbor.GetIdx() in macrocycle_atoms:
                                connection_atoms.append((atom_idx, neighbor.GetIdx()))
                pair_spacing = _calculate_pair_spacing_for_bridged_rings(mol, connection_atoms, macrocycle_atoms)
                self.pair_spacings.append(pair_spacing)
            
            # Store the pre-calculated results in the cache
            MacrocycleCalculator._cache[cache_key] = {
                'smiles': self.smiles,
                'mols': self.mols,
                'ring_mol': self.ring_mol,
                'ring_mol_stripped': self.ring_mol_stripped,
                'ring_size': self.ring_size,
                'fragment_smiles': self.fragment_smiles,
                'HA': self.HA,
                'pair_spacings': self.pair_spacings
            }
            print("\nPre-calculation Done. Now MolD calculation can start!\n")
        else:
            print("Using cached pre-calculations...\n")
            cached_data = MacrocycleCalculator._cache[cache_key]
            self.smiles = cached_data['smiles']
            self.mols = cached_data['mols']
            self.ring_mol = cached_data['ring_mol']
            self.ring_mol_stripped = cached_data['ring_mol_stripped']
            self.ring_size = cached_data['ring_size']
            self.fragment_smiles = cached_data['fragment_smiles']
            self.HA = cached_data['HA']
            self.pair_spacings = cached_data['pair_spacings']
