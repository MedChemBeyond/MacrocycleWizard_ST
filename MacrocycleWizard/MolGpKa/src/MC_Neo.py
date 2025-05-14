""" 
⚠️：Please notice  that this python script is for internal use only.It is NOT ❌ ready for publish yet. 
Author : Qiushi Feng （冯秋实），from MedChem beyond lab, UniTo, Torino, Italy🇮🇹
Last Update : 2025-04-30
"""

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
import predict_pka  

import warnings
warnings.filterwarnings("ignore", category=UserWarning, module="rdkit")
RDLogger.DisableLog('rdApp.*')


# Import Test Data
sample_data = pd.read_csv('Test.csv',encoding='utf_8_sig')

# Test the data (Internal test only)
#sample_data = sample_data.sample(n=20000, random_state=42)

print("Calculation Start! Keep Clam and take a coffee☕️\n")
print('Standardising the compounds... Please Wait')
# Std the SMILES
def standardise(smiles):
    std_smiles = standardize_smiles(smiles)
    return standardize_smiles (smiles)

sample_data['Standardise_SMILES'] = sample_data['SMILES'].apply(standardise)
smiles_list = sample_data['Standardise_SMILES']

mols = [Chem.MolFromSmiles(smi) for smi in tqdm(smiles_list)]

# Auxiliary Functions

## Get Macrocycle's Ring
def _get_macrocycle_ring_mol(mol, strip=False):
    mol = Chem.Mol(mol) # Make a copy
    Chem.RemoveStereochemistry(mol) 
    Chem.Kekulize(mol, clearAromaticFlags=True)
    ri = mol.GetRingInfo()
    atoms_ring = max(ri.AtomRings(), key=len)
    if strip:
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=list(atoms_ring))
    else:
        query = Chem.MolFromSmarts('[!#1;!#7]~[R]*')
        matches = mol.GetSubstructMatches(query)
        atoms_to_use = list(atoms_ring) + [m[0] for m in matches]
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=atoms_to_use)
    macrocycle_mol = Chem.MolFromSmiles(macrocycle_smiles)
    mol_frags = rdmolops.GetMolFrags(macrocycle_mol, asMols=True)
    largest_mol = max(mol_frags, default=macrocycle_mol, key=lambda m: m.GetNumAtoms())
    return largest_mol

def _get_macrocycle_ring_mol_2(mol, strip=True):

    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    ri = mol.GetRingInfo()
    atoms_ring = max(ri.AtomRings(), key=len)
    
    if strip:
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=list(atoms_ring))
    else:
        query = Chem.MolFromSmarts('[!#1;!#7]~[R]*')
        matches = mol.GetSubstructMatches(query)
        atoms_to_use = list(atoms_ring) + [m[0] for m in matches]
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=atoms_to_use)
    
    macrocycle_mol = Chem.MolFromSmiles(macrocycle_smiles)
    mol_frags = rdmolops.GetMolFrags(macrocycle_mol, asMols=True)
    largest_mol = max(mol_frags, default=macrocycle_mol, key=lambda m: m.GetNumAtoms())
    return largest_mol, atoms_ring  # Return both

def _get_R_fragment_from_macrocycle(mol):
    R_fragments = []
    macrocycle_mol, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)
    
    remaining_atoms = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in macrocycle_atoms]
    
    if remaining_atoms:
        fragment_smi = AllChem.MolFragmentToSmiles(
            mol, 
            atomsToUse=remaining_atoms,
            bondsToUse=[b.GetIdx() for b in mol.GetBonds()],
            isomericSmiles=True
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
    #Chem.Kekulize(mol,clearAromaticFlags=True)
    macrocycle_mol = _get_macrocycle_ring_mol(mol)
    ring_size_count = macrocycle_mol.GetNumBonds()
    return ring_size_count

def _get_heavy_atom_count(mol):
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
    sssr = Chem.GetSymmSSSR(mol)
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
    bridge_atoms = set()
    bridge_head_atoms = set()
    
    for ring in bridge_rings:
        ring_atoms = set(ring)
        # Find bridge head atoms (common atoms between ring and macrocycle)
        heads = ring_atoms.intersection(macrocycle_atoms)
        bridge_head_atoms.update(heads)
        
        # Add all ring atoms to the bridge atoms set
        bridge_atoms.update(ring_atoms)
    
    # Get bridge atoms that are part of the macrocycle
    bridge_atoms_in_macrocycle = bridge_atoms.intersection(macrocycle_atoms)
    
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

def _calculate_gap_sizes_for_bridged_rings(mol, connection_atoms, macrocycle_atoms):
    """
    Calculate distances (Gap Size) between substituted atoms on the macrocycle,
    using a graph representation to handle bridged structures

    Note⚠️：The definition of Gap is not same as (Viarengo-Baker et al.,2021) in that paper,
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
    
    # Dictionary to store Gap Sizes
    gap_sizes = {}
    
    # Calculate Gap Size for each pair of substituted atoms
    n = len(connection_ring_atoms)
    for i in range(n):
        for j in range(i+1, n):
            atom1 = connection_ring_atoms[i]
            atom2 = connection_ring_atoms[j]
            
            # Use NetworkX to calculate shortest path
            if nx.has_path(G, atom1, atom2):
                shortest_path = nx.shortest_path(G, source=atom1, target=atom2)
                
                # Gap Size = path length - 2
                gap_size = len(shortest_path) - 1 - 1  # First -1 for endpoints, second -1 as required
                
                # Store result
                gap_sizes[(atom1, atom2)] = gap_size
            else:
                # If no path exists, atoms are not on the same ring
                gap_sizes[(atom1, atom2)] = float('inf')
    
    return gap_sizes


class process:
    def __init__(self, list_of_smiles):
        print("Pre-calculating...\n")
        self.smiles = list_of_smiles
        self.mols = [Chem.MolFromSmiles(smi) for smi in self.smiles]
        self.ring_mol = [_get_macrocycle_ring_mol(mol, strip=False) for mol in tqdm(self.mols)]
        self.ring_mol_stripped = [_get_macrocycle_ring_mol(mol, strip=True) for mol in tqdm(self.mols)]
        self.ring_size = [mol.GetNumBonds() for mol in tqdm(self.ring_mol_stripped)]
        self.fragment_smiles = [_get_R_fragment_from_macrocycle(mol) for mol in tqdm(self.mols)]
        self.HA = [_get_heavy_atom_count(mol) for mol in tqdm(self.mols)]
        self.gap_sizes = []
        for mol in tqdm(self.mols):
            # Get macrocycle structure and atom indices
            _, macrocycle_atoms = _get_macrocycle_ring_mol_2(mol)

            # Find atoms connected to the macrocycle
            connection_atoms = []
            for atom_idx in range(mol.GetNumAtoms()):
                if atom_idx not in macrocycle_atoms:  # Not a macrocycle atom
                    for neighbor in mol.GetAtomWithIdx(atom_idx).GetNeighbors():
                        if neighbor.GetIdx() in macrocycle_atoms:  # Connected to macrocycle
                            connection_atoms.append((atom_idx, neighbor.GetIdx()))

            # Calculate Gap Sizes
            gaps = _calculate_gap_sizes_for_bridged_rings(mol, connection_atoms, macrocycle_atoms)
            self.gap_sizes.append(gaps)
        print("\nPre-calculation Done. Now MolD calculation start!\n")
        

    # Group A Basic Descriptors: Linpinski, Veber and Macrocycle Ring Size and Kier's Index 
    def get_A01_molecular_weight(self):
        A01_molecular_weights = []
        for mol in tqdm(self.mols):
            A01_molecular_weight = Descriptors.MolWt(mol)
            A01_molecular_weights.append(A01_molecular_weight)
        return A01_molecular_weights
    
    def get_A02_cLogP(self):
        A02_cLogP = []
        for mol in tqdm(self.mols):
            A02_cLogP.append(Descriptors.MolLogP(mol))
        return A02_cLogP
    
    def get_A03_Num_H_donors(self):
        A03_Num_H_donors = []
        for mol in tqdm(self.mols):
            A03_Num_H_donor = Descriptors.NumHDonors(mol)
            A03_Num_H_donors.append(A03_Num_H_donor)
        return A03_Num_H_donors 
    
    def get_A04_Num_H_Acceptors(self):
        A04_Num_H_Acceptors = []
        for mol in tqdm(self.mols):
            A04_Num_H_Acceptor = Descriptors.NumHAcceptors(mol)
            A04_Num_H_Acceptors.append(A04_Num_H_Acceptor)
        return A04_Num_H_Acceptors

    def get_A05_TPSA(self):
        A05_TPSA = []
        for mol in tqdm(self.mols):
            tpsa = Descriptors.TPSA(mol, includeSandP=True)
            A05_TPSA.append(tpsa)
        return A05_TPSA
    
    def get_A06_Num_Rotatable_Bonds(self):
        A06_Num_Rotatable_Bonds = []
        for mol in tqdm(self.mols):
            Num_Rotatable_Bond = Descriptors.NumRotatableBonds(mol)
            A06_Num_Rotatable_Bonds.append(Num_Rotatable_Bond)
        return A06_Num_Rotatable_Bonds
    
    def get_A07_macrocycle_ring_size(self):
        return self.ring_size
    
    def get_A08_Kier_index(self):
        A08_Kier_index = []
        for mol in tqdm(self.mols):
            kier_index = Descriptors.Kappa1(mol)*Descriptors.Kappa2(mol)/Descriptors.HeavyAtomCount(mol)
            A08_Kier_index.append(kier_index)
        return A08_Kier_index
        

    # Group B Descriptors Related to the Macrocycle


    def _get_sub_amide_count_for_mol(self, mol):
        macrocycle_mol = self.ring_mol[self.mols.index(mol)]
        free_amide_count = self._get_free_amide_count_for_mol(mol)
        all_amide_smart = Chem.MolFromSmarts('[#6](=[#8])-[#7]-[#6]')
        all_amide_count = len(macrocycle_mol.GetSubstructMatches(all_amide_smart))
        sub_amide_count = (all_amide_count - free_amide_count) / 2
        return sub_amide_count
    
    def _get_free_amide_count_for_mol(self, mol):
        macrocycle_mol = self.ring_mol[self.mols.index(mol)]
        free_amide_smart = Chem.MolFromSmarts('[Nh][CX3]=[O]')
        return len(macrocycle_mol.GetSubstructMatches(free_amide_smart))
    
 
    def _trace_group_from_atom(self, mol, start_atom_idx, ring_atoms, max_depth=1):
        group_atoms = [start_atom_idx]
        
        start_atom = mol.GetAtomWithIdx(start_atom_idx)
        for neigh in start_atom.GetNeighbors():
            if neigh.GetIdx() in ring_atoms:
                group_atoms.append(neigh.GetIdx())
        
        return group_atoms

    def get_B01_free_amide_count(self):
            B01_free_amide_counts = []
            for mol in tqdm(self.mols):
                macrocycle_mol = self.ring_mol[self.mols.index(mol)]
                free_amide_smart = Chem.MolFromSmarts('[Nh][CX3]=[O]')
                free_amide_count = len(macrocycle_mol.GetSubstructMatches(free_amide_smart))
                B01_free_amide_counts.append(free_amide_count)
            return B01_free_amide_counts

    def get_B02_sub_amide_count(self):
        B02_sub_amide_counts = []
        for mol in tqdm(self.mols):
            macrocycle_mol = self.ring_mol[self.mols.index(mol)]
            free_amide_count = self._get_free_amide_count_for_mol(mol)
            all_amide_smart = Chem.MolFromSmarts('[#6](=[#8])-[#7]-[#6]')
            all_amide_count = len(macrocycle_mol.GetSubstructMatches(all_amide_smart))
            sub_amide_count = (all_amide_count - free_amide_count) / 2
            B02_sub_amide_counts.append(sub_amide_count)
        return B02_sub_amide_counts

    def get_B03_overall_amide_count(self):
        B03_overall_amide_counts = []
        for mol in tqdm(self.mols):
            macrocycle_mol = self.ring_mol[self.mols.index(mol)]
            free_amide_count = self._get_free_amide_count_for_mol(mol)
            sub_amide_count = self._get_sub_amide_count_for_mol(mol)
            overall_amide_count = free_amide_count + sub_amide_count
            B03_overall_amide_counts.append(overall_amide_count)
        return B03_overall_amide_counts

    def get_B04_macrocycle_free_amide_ratio(self):
        B04_macrocycle_free_amide_ratios = []
        for MRS, mol in enumerate(tqdm(self.mols)):
            free_amide_count = self._get_free_amide_count_for_mol(mol)
            ring_size = self.ring_size[MRS]  # 直接使用预计算的 ring_size
            free_amide_ratio = free_amide_count * 3 / ring_size
            B04_macrocycle_free_amide_ratios.append(free_amide_ratio)
        return B04_macrocycle_free_amide_ratios

    def get_B05_macrocycle_amide_ratio(self):
        B05_macrocycle_amide_ratios = []
        for MRS, mol in enumerate(tqdm(self.mols)):
            free_amide_count = self._get_free_amide_count_for_mol(mol)
            sub_amide_count = self._get_sub_amide_count_for_mol(mol)
            overall_amide_count = free_amide_count + sub_amide_count
            ring_size = self.ring_size[MRS]  
            amide_ratio = overall_amide_count * 3 / ring_size
            B05_macrocycle_amide_ratios.append(amide_ratio)
        return B05_macrocycle_amide_ratios
    
    def get_B06_Ring_Chiral_Centers_Normalised(self):
        B06_Ring_Chiral_Centers_Normalised = []
        for i, mol in enumerate(tqdm(self.mols)):
            # Keep the sterochem information 
            mol_copy = Chem.Mol(mol)  
            _, atoms_ring = _get_macrocycle_ring_mol_2(mol_copy)
            all_chiral_centers = Chem.FindMolChiralCenters(mol_copy)
            carbon_chiral_centers_in_ring = []
            for atom_idx, chirality in all_chiral_centers:
                atom = mol_copy.GetAtomWithIdx(atom_idx)
                if atom.GetSymbol() == 'C' and atom_idx in atoms_ring:
                    carbon_chiral_centers_in_ring.append((atom_idx, chirality))
            num_carbon_chiral_centers = len(carbon_chiral_centers_in_ring)
            ring_size = self.ring_size[i]
            if ring_size > 0:  
                chiral_centers_normalized = num_carbon_chiral_centers / ring_size
            else:
                chiral_centers_normalized = 0

            B06_Ring_Chiral_Centers_Normalised.append(chiral_centers_normalized)

        return B06_Ring_Chiral_Centers_Normalised

    def get_B07_Normalised_Ring_Size (self):
        B07_Normalised_Ring_Sizes = []
        for ring_size, ha in tqdm(zip(self.ring_size,self.HA)):
            Normalised_Ring_Size = ring_size/ha
            B07_Normalised_Ring_Sizes.append(Normalised_Ring_Size)
        return B07_Normalised_Ring_Sizes
    
    def get_B08_Ring_Hetero_Normalised(self):
        B08_Ring_Hetero_Normalised = []
        for ring_mol,ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            hetero_atmo = Chem.rdMolDescriptors.CalcNumHeteroatoms(ring_mol)
            hetero_atmo_normalised = hetero_atmo/ring_size
            B08_Ring_Hetero_Normalised.append(hetero_atmo_normalised)
        return B08_Ring_Hetero_Normalised
    
    def get_B09_Macrocycle_Fsp3(self):
        B09_Macrocycle_Fsp3 = []
        for mol, ring_mol_stripped, ring_size in tqdm(zip(self.mols, self.ring_mol_stripped, self.ring_size)):
            if ring_size == 0 or ring_mol_stripped.GetNumAtoms() == 0:
                macrocycle_fsp3 = 0
                B09_Macrocycle_Fsp3.append(macrocycle_fsp3)
                continue
            ring_atoms = set()
            for atom in ring_mol_stripped.GetAtoms():
                if atom.GetSymbol() == 'C' and atom.GetHybridization() == Chem.HybridizationType.SP3:
                    ring_atoms.add(atom.GetIdx())
            mc_sp3_carbons = len(ring_atoms)
            macrocycle_fsp3 = mc_sp3_carbons / ring_size if ring_size > 0 else 0
            B09_Macrocycle_Fsp3.append(macrocycle_fsp3)
            
        return B09_Macrocycle_Fsp3
    
    def get_B10_rComplxC(self):
        """
        Calculate Ring Complexity with only consider Carbon (rComplxC).
        
        Formula:
        rComplxHet = [2(rC) - rCH ] / [2rC
        
        Where:
        - rC: Number of carbon atoms in the main macrocycle ring
        - rCH: Number of C-H bonds in the main macrocycle ring (explicit and implicit)

        """
        B10_rComplxC = []
        
        for mol in tqdm(self.mols):
            mol = Chem.AddHs(mol)
            #AllChem.EmbedMolecule(mol)
            rings = mol.GetRingInfo().AtomRings()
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
            
            B10_rComplxC.append(ring_complexity)

        return B10_rComplxC

        
    # Group C: Other MolD for the overall macrocycle 

    def get_C01_heavy_atom_count(self):
        return self.HA
    
    def get_C02_Num_Carbon_Atoms(self):
        C02_Num_Carbon_Atoms = []
        for mol in tqdm(self.mols):
            Num_Carbon_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')
            C02_Num_Carbon_Atoms.append(Num_Carbon_Atom)
        return C02_Num_Carbon_Atoms

    def get_C03_Num_Nitrogen_Atoms(self):
        C03_Num_Nitrogen_Atoms = []
        for mol in tqdm(self.mols):
            Num_Nitrogen_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'N')
            C03_Num_Nitrogen_Atoms.append(Num_Nitrogen_Atom)
        return C03_Num_Nitrogen_Atoms

    def get_C04_Num_Oxygen_Atoms(self):
        C04_Num_Oxygen_Atoms = []
        for mol in tqdm(self.mols):
            Num_Oxygen_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'O')
            C04_Num_Oxygen_Atoms.append(Num_Oxygen_Atom)
        return C04_Num_Oxygen_Atoms

    def get_C05_Num_Sulfur_Atoms(self):
        C05_Num_Sulfur_Atoms = []
        for mol in tqdm(self.mols):
            Num_Sulfur_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'S')
            C05_Num_Sulfur_Atoms.append(Num_Sulfur_Atom)
        return C05_Num_Sulfur_Atoms

    def get_C06_Num_Phosphorus_Atoms(self):
        C06_Num_Phosphorus_Atoms = []
        for mol in tqdm(self.mols):
            Num_Phosphorus_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'P')
            C06_Num_Phosphorus_Atoms.append(Num_Phosphorus_Atom)
        return C06_Num_Phosphorus_Atoms

    def get_C07_num_of_rings(self):
        C07_num_rings = []
        for mol in tqdm(self.mols):
            num_ring = mol.GetRingInfo().NumRings()
            C07_num_rings.append(num_ring)
        return C07_num_rings

    def get_C08_num_of_aromatic_rings(self):
        """
        Count aromatic rings in each molecule
        Returns:
        list: List of aromatic ring counts for each molecule
        """
        C08_results = []
        for mol in tqdm(self.mols):
            # Find rings where all atoms are aromatic
            aromatic_rings = [ring for ring in mol.GetRingInfo().AtomRings()
                             if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring)]
            # Count the rings for this specific molecule
            C08_results.append(len(aromatic_rings))
        return C08_results

    def get_C09_Num_Charged_Atoms(self):
        C09_Num_Charged_Atoms = []
        for mol in tqdm(self.mols):
            Num_Charged_Atom = sum(1 for atom in mol.GetAtoms() if atom.GetFormalCharge() != 0)
            C09_Num_Charged_Atoms.append(Num_Charged_Atom)
        return C09_Num_Charged_Atoms

    def get_C10_Net_Charge(self):
        C10_Net_Charge = []
        for mol in tqdm(self.mols):
            net_charge = rdmolops.GetFormalCharge(mol)
            C10_Net_Charge.append(net_charge)
        return C10_Net_Charge

    def get_C11_fraction_sp3_carbons(self):
        """
        Calculate the fraction of sp3 hybridized carbon atoms for each molecule
        Returns:
        list: List of sp3 carbon fractions
        """
        C11_fraction_sp3_carbons = []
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
            C11_fraction_sp3_carbons.append(fraction_sp3_carbon)
        return C11_fraction_sp3_carbons
    
    def get_C12_Ratio_Total_N_to_O(self):
        """
        Calculate the ratio of all N atmos over O (TotalN+1)/(TotalO+1)
        Plus 1 to avoid divide 0
        """
        C12_Ratio_Total_N_to_Os = []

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
            C12_Ratio_Total_N_to_Os.append(ratio_total_n_to_o)

        return C12_Ratio_Total_N_to_Os
    
    def get_C13_Chiral_Centers_Normalised(self):
        C13_Chiral_Centers_Normalised = []
        for i, mol in enumerate(tqdm(self.mols)):
            chiral_centers = Chem.FindMolChiralCenters(mol)
            num_chiral_centers = len(chiral_centers)
            chiral_centers_normalized = num_chiral_centers / self.HA[i]
            C13_Chiral_Centers_Normalised.append(chiral_centers_normalized)
        return C13_Chiral_Centers_Normalised

    def get_C14_Heteroatoms_Normalised(self):
        C14_Heteroatoms_Normalised = []
        for mol,ha in tqdm(zip(self.mols, self.HA)):
            hetero_atmo = Chem.rdMolDescriptors.CalcNumHeteroatoms(mol)
            hetero_atmo_normalised = hetero_atmo/ha
            C14_Heteroatoms_Normalised.append(hetero_atmo_normalised)
        return C14_Heteroatoms_Normalised
    
    def get_C15_Degree_of_Unsaturation(self):
        """
        Here we calculate DOU is further calculated using the (empirical) equation:
        moleculeUnsaturation = (numCarbons) – [(numHydrogens)/2] – [(numHalogens)/2]
        + [(numNitrogens)/2] + [(numPhosphorus)/2] + 1
        We considered P the same as N. Chalcogen (氧组元素) does not contribute to DOU cal.
        """
        C15_Degree_of_Unsaturation = []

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
            C15_Degree_of_Unsaturation.append(molecule_unsaturation)
            #print(num_hydrogens)
        return C15_Degree_of_Unsaturation
    
    def get_C16_Hydrophilic_index (self):
        C16_Hydrophilic_index = []
        for mol in tqdm(self.mols):
            hy = molproperty.CalculateHydrophilicityFactor(mol)
            C16_Hydrophilic_index.append(hy)
        return C16_Hydrophilic_index


    # Group D：Regarding the Macrocycle Substituents, Following Whitty's Paper 

    
    def get_D01_Num_Large_Substituents(self):
        D01_Num_Large_Substituents = []
        for fragments in tqdm(self.fragment_smiles):
            large_substituents = []
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 5:
                        large_substituents.append(substituent_atoms)
            count_LargeSubs = len(large_substituents)
            D01_Num_Large_Substituents.append(count_LargeSubs)
        return D01_Num_Large_Substituents
    
    def get_D02_Num_Small_Substituents(self):
        D02_Small_Substituents = []
        for fragments in tqdm(self.fragment_smiles):
            large_substituents = []
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if 2 <= substituent_atoms <= 4:
                        large_substituents.append(substituent_atoms)
            count_SmallSubs = len(large_substituents)
            D02_Small_Substituents.append(count_SmallSubs)
        return D02_Small_Substituents
    
    def get_D03_Normalised_Sub_HA(self):
        D03_Normalised_Sub_HAs = []
        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:  
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2 : 
                        sum_fragments_heavy_atoms += substituent_atoms
            if self.HA[i] > 0: 
                normalized_value = sum_fragments_heavy_atoms / self.HA[i]
            else:
                normalized_value = 0
            D03_Normalised_Sub_HAs.append(normalized_value)
        return D03_Normalised_Sub_HAs
    
    def get_D04_Normalised_Num_Sub_MRS(self):
        """Total Number of Sub over MRS"""
        D04_Normalised_Num_Sub_MRSs = []
        for i, (fragments, ring_size) in enumerate(tqdm(zip(self.fragment_smiles, self.ring_size))):
            substituents_count = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:
                        substituents_count += 1
            if ring_size > 0:  
                normalised_num_sub_mrs = substituents_count / ring_size
            else:
                normalised_num_sub_mrs = 0
            D04_Normalised_Num_Sub_MRSs.append(normalised_num_sub_mrs)
        return D04_Normalised_Num_Sub_MRSs
    
    def get_D05_Normalised_Num_Periph_MRS (self):
        
        """Total Number of Periph over MRS"""
        D05_Normalised_Num_Periph_MRSs = []
        for i, (fragments, ring_size) in enumerate(tqdm(zip(self.fragment_smiles, self.ring_size))):
            peripheral_count = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms == 1:
                        peripheral_count += 1
            if ring_size > 0:  
                normalised_num_sub_mrs = peripheral_count / ring_size
            else:
                normalised_num_sub_mrs = 0
            D05_Normalised_Num_Periph_MRSs.append(normalised_num_sub_mrs)
        return D05_Normalised_Num_Periph_MRSs
  
    def get_D06_Ratio_Sub_N_to_O(self):
        D06_Ratio_Sub_N_to_Os = []

        for fragments in tqdm(self.fragment_smiles):
            num_substituent_nitrogens = 0
            num_substituent_oxygens = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    if HeavyAtomCount(fragment_mol) >= 2:
                        for atom in fragment_mol.GetAtoms():
                            atomic_num = atom.GetAtomicNum()
                            if atomic_num == 7:  
                                num_substituent_nitrogens += 1
                            elif atomic_num == 8:  
                                num_substituent_oxygens += 1
            ratio_sub_n_to_o = (num_substituent_nitrogens + 1) / (num_substituent_oxygens + 1)
            D06_Ratio_Sub_N_to_Os.append(ratio_sub_n_to_o)

        return D06_Ratio_Sub_N_to_Os

    def get_D07_Ratio_Periph_N_to_O(self):
        D07_Ratio_Periph_N_to_Os = []

        for fragments in tqdm(self.fragment_smiles):
            num_peripheral_nitrogens = 0
            num_peripheral_oxygens = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    if HeavyAtomCount(fragment_mol) == 1:
                        for atom in fragment_mol.GetAtoms():
                            atomic_num = atom.GetAtomicNum()
                            if atomic_num == 7:  
                                num_peripheral_nitrogens += 1
                            elif atomic_num == 8:  
                                num_peripheral_oxygens += 1
            ratio_periph_n_to_o = (num_peripheral_nitrogens + 1) / (num_peripheral_oxygens + 1)
            D07_Ratio_Periph_N_to_Os.append(ratio_periph_n_to_o)

        return D07_Ratio_Periph_N_to_Os
    
    def get_D08_Substituent_Fsp3(self):
        """
        Calculate the Substituent Fsp3: Fraction of substituent carbons that are sp3 hybridized

        Returns:
            list: List of Substituent Fsp3 values for each molecule
        """
        D08_Substituent_Fsp3 = []

        for fragments in tqdm(self.fragment_smiles):
            num_substituent_carbons = 0
            num_substituent_sp3_carbons = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    # Consider only substituents (fragments with at least 2 heavy atoms)
                    if HeavyAtomCount(fragment_mol) >= 2:
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetSymbol() == 'C':
                                num_substituent_carbons += 1
                                if atom.GetHybridization() == Chem.HybridizationType.SP3:
                                    num_substituent_sp3_carbons += 1

            # Calculate the fraction of sp3 carbons in substituents
            if num_substituent_carbons == 0:
                substituent_fsp3 = 0
            else:
                substituent_fsp3 = num_substituent_sp3_carbons / num_substituent_carbons

            D08_Substituent_Fsp3.append(substituent_fsp3)

        return D08_Substituent_Fsp3

    def get_D09_Max_Substituent_Size(self):
        """Calculate the number of heavy atoms in the largest substituent."""
        D09_Max_Substituent_Size = []

        for fragments in tqdm(self.fragment_smiles):
            max_size = 0
            if fragments:  # If there are substituents
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)

                if substituent_sizes:
                    max_size = max(substituent_sizes)

            D09_Max_Substituent_Size.append(max_size)

        return D09_Max_Substituent_Size

    def get_D10_Min_Substituent_Size(self):
        """Calculate the number of heavy atoms in the smallest substituent."""
        D10_Min_Substituent_Size = []
        
        for fragments in tqdm(self.fragment_smiles):
            min_size = 0
            if fragments:  # If there are substituents(Not Periphral)
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                
                if substituent_sizes:
                    min_size = min(substituent_sizes)
                    
            D10_Min_Substituent_Size.append(min_size)
        
        return D10_Min_Substituent_Size
    
    def get_D11_Mean_Substituent_Size(self):
        """Calculate the average number of heavy atoms across all substituents."""
        D11_Mean_Substituent_Size = []
        
        for fragments in tqdm(self.fragment_smiles):
            mean_size = 0
            if fragments:  # If there are substituents
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                
                if substituent_sizes:
                    mean_size = sum(substituent_sizes) / len(substituent_sizes)
                    
            D11_Mean_Substituent_Size.append(mean_size)
        
        return D11_Mean_Substituent_Size
    
    def get_D12_Substituent_Size_StdDev(self):
        """Calculate the standard deviation of substituent sizes."""
        D12_Substituent_Size_StdDev = []
        
        for fragments in tqdm(self.fragment_smiles):
            std_dev = 0
            if fragments and len(fragments) >= 2:  # Need at least 2 substituents for std dev
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                
                if len(substituent_sizes) >= 2:
                    # Calculate population standard deviation
                    mean = sum(substituent_sizes) / len(substituent_sizes)
                    variance = sum((x - mean) ** 2 for x in substituent_sizes) / len(substituent_sizes)
                    std_dev = variance ** 0.5
                    
            D12_Substituent_Size_StdDev.append(std_dev)
        
        return D12_Substituent_Size_StdDev
    
    def get_D13_Substituent_Size_CV(self):
        """Calculate the coefficient of variation (CV) of substituent sizes."""
        D13_Substituent_Size_CV = []
        
        for fragments in tqdm(self.fragment_smiles):
            cv = 0
            if fragments and len(fragments) >= 2:  # Need at least 2 substituents for CV
                substituent_sizes = []
                for fragment_smi in fragments:
                    fragment_mol = Chem.MolFromSmiles(fragment_smi)
                    if fragment_mol:
                        substituent_atoms = HeavyAtomCount(fragment_mol)
                        if substituent_atoms >= 2:
                            substituent_sizes.append(substituent_atoms)
                
                if substituent_sizes:
                    mean = sum(substituent_sizes) / len(substituent_sizes)
                    if mean > 0 and len(substituent_sizes) >= 2:
                        variance = sum((x - mean) ** 2 for x in substituent_sizes) / len(substituent_sizes)
                        std_dev = variance ** 0.5
                        cv = std_dev / mean
                    
            D13_Substituent_Size_CV.append(cv)
        
        return D13_Substituent_Size_CV
    
    def get_D14_Sub_Flexibility_Fraction (self):
        '''
        subFlexibility = ((numRotatableBonds)+1)/(HA-N-numPeripheralAtoms+1)
        '''
        D14_Sub_Flexibility_Fraction = []
        for mol, ha, ring_size, fragments in tqdm (zip(self.mols,
                                                        self.HA, 
                                                        self.ring_size, 
                                                        self.fragment_smiles)):
            peripheral_count = 0
            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms == 1:
                        peripheral_count += 1
            
            subFlexibility = (Descriptors.NumRotatableBonds(mol)+1)/(ha-ring_size-peripheral_count+1)
            D14_Sub_Flexibility_Fraction.append(subFlexibility)
        
        return D14_Sub_Flexibility_Fraction
    
    def get_D15_Sub_RigidB(self):
        '''
        Count the non-rotatable bonds linking the macrocycle ring and fragment.
        Calculated as total bonds between macrocycle and fragments minus rotatable bonds.
        '''
        D15_Sub_RigidB = []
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

                # Check if bond connects ring to non-ring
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
            D15_Sub_RigidB.append(rigid_count)

        return D15_Sub_RigidB
    

    def get_D16_Max_Gap_Size(self):
        """Calculate maximum Gap Size between substituted atoms on the macrocycle"""
        D16_Max_Gap_Size = []

        for gaps in tqdm(self.gap_sizes):
            if gaps and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if valid_gaps:
                    max_gap = max(valid_gaps)
                    D16_Max_Gap_Size.append(max_gap)
                else:
                    D16_Max_Gap_Size.append(0)
            else:
                D16_Max_Gap_Size.append(0)

        return D16_Max_Gap_Size

    def get_D17_Min_Gap_Size(self):
        """Calculate minimum Gap Size between substituted atoms on the macrocycle"""
        D17_Min_Gap_Size = []

        for gaps in tqdm(self.gap_sizes):
            if gaps and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if valid_gaps:
                    min_gap = min(valid_gaps)
                    D17_Min_Gap_Size.append(min_gap)
                else:
                    D17_Min_Gap_Size.append(0)
            else:
                D17_Min_Gap_Size.append(0)

        return D17_Min_Gap_Size

    def get_D18_Mean_Gap_Size(self):
        """Calculate average Gap Size between substituted atoms on the macrocycle"""
        D18_Mean_Gap_Size = []

        for gaps in tqdm(self.gap_sizes):
            if gaps and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if valid_gaps:
                    mean_gap = sum(valid_gaps) / len(valid_gaps)
                    D18_Mean_Gap_Size.append(mean_gap)
                else:
                    D18_Mean_Gap_Size.append(0)
            else:
                D18_Mean_Gap_Size.append(0)

        return D18_Mean_Gap_Size

    def get_D19_Gap_Size_StdDev(self):
        """Calculate standard deviation of Gap Sizes on the macrocycle"""
        D19_Gap_Size_StdDev = []

        for gaps in tqdm(self.gap_sizes):
            if gaps and len(gaps) >= 2 and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if len(valid_gaps) >= 2:
                    mean = sum(valid_gaps) / len(valid_gaps)
                    variance = sum((x - mean) ** 2 for x in valid_gaps) / len(valid_gaps)
                    std_dev = variance ** 0.5
                    D19_Gap_Size_StdDev.append(std_dev)
                else:
                    D19_Gap_Size_StdDev.append(0)
            else:
                D19_Gap_Size_StdDev.append(0)

        return D19_Gap_Size_StdDev

    def get_D20_Gap_Size_CV(self):
        """Calculate coefficient of variation for Gap Sizes on the macrocycle"""
        D20_Gap_Size_CV = []

        for gaps in tqdm(self.gap_sizes):
            if gaps and len(gaps) >= 2 and any(gap != float('inf') for gap in gaps.values()):
                # Filter out infinity values, consider only valid Gap Sizes
                valid_gaps = [gap for gap in gaps.values() if gap != float('inf')]
                if len(valid_gaps) >= 2:
                    mean = sum(valid_gaps) / len(valid_gaps)
                    if mean > 0:
                        variance = sum((x - mean) ** 2 for x in valid_gaps) / len(valid_gaps)
                        std_dev = variance ** 0.5
                        cv = std_dev / mean
                        D20_Gap_Size_CV.append(cv)
                    else:
                        D20_Gap_Size_CV.append(0)
                else:
                    D20_Gap_Size_CV.append(0)
            else:
                D20_Gap_Size_CV.append(0)

        return D20_Gap_Size_CV

    

        
    # Group E：Here is some the heteroatmos group related MolD
    """
    I know some of them have already caclulated before, in group C
    but here we followed Whitty's MolD, the users can decide which MolDs to keep 
    """    
    def get_E01_Ring_Oxygens_Normalised(self):
        """The ratio of oxygen atoms in the macrocycle ring to ring size in the molecule"""
        E01_Ring_Oxygens_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)  # 8是氧的原子序数
            oxygen_normalised = Ring_Oxygen / ring_size
            E01_Ring_Oxygens_Normalised.append(oxygen_normalised)
        return E01_Ring_Oxygens_Normalised
    
    def get_E02_Total_Oxygens_Normalised(self):
        E02_Total_Oxygens_Normalised = []
        for mol,ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)
            oxygen_normalised =Oxygen/ha
            E02_Total_Oxygens_Normalised.append(oxygen_normalised)
        return E02_Total_Oxygens_Normalised
    
    def get_E03_Ring_Nitrogens_Normalised(self):
        """The ratio of nitrogen atoms in the macrocycle ring to ring size in the molecule"""
        E03_Ring_Nitrogens_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)  # 7是氮的原子序数
            nitrogen_normalised = Ring_Nitrogen / ring_size
            E03_Ring_Nitrogens_Normalised.append(nitrogen_normalised)
        return E03_Ring_Nitrogens_Normalised

    def get_E04_Total_Nitrogens_Normalised(self):
        E04_Total_Nitrogens_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)
            nitrogen_normalised = Nitrogen / ha
            E04_Total_Nitrogens_Normalised.append(nitrogen_normalised)
        return E04_Total_Nitrogens_Normalised

    def get_E05_Ring_Sulfurs_Normalised(self):
        """The ratio of sulfur atoms in the macrocycle ring to ring size in the molecule"""
        E05_Ring_Sulfurs_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Sulfur = sum(1 for atom in atoms if atom.GetAtomicNum() == 16)  # 16是硫的原子序数
            sulfur_normalised = Ring_Sulfur / ring_size
            E05_Ring_Sulfurs_Normalised.append(sulfur_normalised)
        return E05_Ring_Sulfurs_Normalised

    def get_E06_Total_Sulfurs_Normalised(self):
        E06_Total_Sulfurs_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Sulfur = sum(1 for atom in atoms if atom.GetAtomicNum() == 16)
            sulfur_normalised = Sulfur / ha
            E06_Total_Sulfurs_Normalised.append(sulfur_normalised)
        return E06_Total_Sulfurs_Normalised

    def get_E07_Ring_Phosphorus_Normalised(self):
        """The ratio of phosphorus atoms in the macrocycle ring to ring size in the molecule"""
        E07_Ring_Phosphorus_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Phosphorus = sum(1 for atom in atoms if atom.GetAtomicNum() == 15)  # 15是磷的原子序数
            phosphorus_normalised = Ring_Phosphorus / ring_size
            E07_Ring_Phosphorus_Normalised.append(phosphorus_normalised)
        return E07_Ring_Phosphorus_Normalised

    def get_E08_Total_Phosphorus_Normalised(self):
        E08_Total_Phosphorus_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Phosphorus = sum(1 for atom in atoms if atom.GetAtomicNum() == 15)
            phosphorus_normalised = Phosphorus / ha
            E08_Total_Phosphorus_Normalised.append(phosphorus_normalised)
        return E08_Total_Phosphorus_Normalised
    
    def get_E09_Ring_Selenium_Normalised(self):
        """The ratio of selenium atoms in the macrocycle ring to ring size in the molecule"""
        E09_Ring_Selenium_Normalised = []
        for ring_mol, ring_size in tqdm(zip(self.ring_mol_stripped, self.ring_size)):
            atoms = ring_mol.GetAtoms()
            Ring_Selenium = sum(1 for atom in atoms if atom.GetAtomicNum() == 34)  # 34是硒的原子序数
            selenium_normalised = Ring_Selenium / ring_size
            E09_Ring_Selenium_Normalised.append(selenium_normalised)
        return E09_Ring_Selenium_Normalised

    def get_E10_Total_Selenium_Normalised(self):
        E10_Total_Selenium_Normalised = []
        for mol, ha in tqdm(zip(self.mols, self.HA)):
            atoms = mol.GetAtoms()
            Selenium = sum(1 for atom in atoms if atom.GetAtomicNum() == 34)
            selenium_normalised = Selenium / ha
            E10_Total_Selenium_Normalised.append(selenium_normalised)
        return E10_Total_Selenium_Normalised
    
    def get_E11_Ring_Nitrogens_over_Oxygens(self):
        """Calculate the ratio of N atoms in ring over O atoms in Ring"""
        E11_Ring_Nitrogens_over_Oxygens = []
        for ring_mol in tqdm(self.ring_mol_stripped):
            atoms = ring_mol.GetAtoms()
            Ring_Nitrogen = sum(1 for atom in atoms if atom.GetAtomicNum() == 7)  # 7是氮的原子序数
            Ring_Oxygen = sum(1 for atom in atoms if atom.GetAtomicNum() == 8)  # 8是氧的原子序数
            nitrogen_over_oxygen = (Ring_Nitrogen + 1) / (Ring_Oxygen + 1)
            E11_Ring_Nitrogens_over_Oxygens.append(nitrogen_over_oxygen)
        return E11_Ring_Nitrogens_over_Oxygens
    
    def get_E12_SubO_over_SubHA(self):
        E12_SubO_over_SubHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_oxygen_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms

                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 8: 
                                sum_fragments_oxygen_atoms += 1

            if sum_fragments_heavy_atoms > 0:  
                normalized_value = sum_fragments_oxygen_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0

            E12_SubO_over_SubHA.append(normalized_value)

        return E12_SubO_over_SubHA

    def get_E13_PeriphO_over_PeriphHA(self):

        E13_PeriphO_over_PeriphHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_oxygen_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms

                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 8: 
                                sum_peripheral_oxygen_atoms += 1

            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_oxygen_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0

            E13_PeriphO_over_PeriphHA.append(normalized_value)

        return E13_PeriphO_over_PeriphHA

    def get_E14_SubF_over_SubHA(self):
        E14_SubF_over_SubHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_f_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms

                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 9:  
                                sum_fragments_f_atoms += 1

            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_f_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0

            E14_SubF_over_SubHA.append(normalized_value)

        return E14_SubF_over_SubHA

    def get_E15_PeriphF_over_PeriphHA(self):
        E15_PeriphF_over_PeriphHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_f_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 9:  
                                sum_peripheral_f_atoms += 1

            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_f_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0

            E15_PeriphF_over_PeriphHA.append(normalized_value)

        return E15_PeriphF_over_PeriphHA

    def get_E16_SubCl_over_SubHA(self):
        E16_SubCl_over_SubHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_cl_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 17:  
                                sum_fragments_cl_atoms += 1

            if sum_fragments_heavy_atoms > 0:  
                normalized_value = sum_fragments_cl_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0

            E16_SubCl_over_SubHA.append(normalized_value)

        return E16_SubCl_over_SubHA

    def get_E17_PeriphCl_over_PeriphHA(self):
        E17_PeriphCl_over_PeriphHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_cl_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 17: 
                                sum_peripheral_cl_atoms += 1
            if sum_peripheral_heavy_atoms > 0:  
                normalized_value = sum_peripheral_cl_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0

            E17_PeriphCl_over_PeriphHA.append(normalized_value)

        return E17_PeriphCl_over_PeriphHA

    def get_E18_SubBr_over_SubHA(self):
        E18_SubBr_over_SubHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_br_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 35: 
                                sum_fragments_br_atoms += 1

            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_br_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0

            E18_SubBr_over_SubHA.append(normalized_value)

        return E18_SubBr_over_SubHA

    def get_E19_PeriphBr_over_PeriphHA(self):
        E19_PeriphBr_over_PeriphHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_br_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 35: 
                                sum_peripheral_br_atoms += 1

            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_br_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0

            E19_PeriphBr_over_PeriphHA.append(normalized_value)

        return E19_PeriphBr_over_PeriphHA

    def get_E20_SubN_over_SubHA(self):
        E20_SubN_over_SubHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_n_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 7:  
                                sum_fragments_n_atoms += 1

            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_n_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0

            E20_SubN_over_SubHA.append(normalized_value)

        return E20_SubN_over_SubHA

    def get_E21_PeriphN_over_PeriphHA(self):
        E21_PeriphN_over_PeriphHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_n_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 7:  
                                sum_peripheral_n_atoms += 1

            if sum_peripheral_heavy_atoms > 0:
                normalized_value = sum_peripheral_n_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0

            E21_PeriphN_over_PeriphHA.append(normalized_value)

        return E21_PeriphN_over_PeriphHA

    def get_E22_SubP_over_SubHA(self):
        E22_SubP_over_SubHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_p_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 15:  
                                sum_fragments_p_atoms += 1

            if sum_fragments_heavy_atoms > 0:  
                normalized_value = sum_fragments_p_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0

            E22_SubP_over_SubHA.append(normalized_value)

        return E22_SubP_over_SubHA

    def get_E23_PeriphP_over_PeriphHA(self):
        E23_PeriphP_over_PeriphHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_p_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 15:  
                                sum_peripheral_p_atoms += 1

            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_p_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0

            E23_PeriphP_over_PeriphHA.append(normalized_value)

        return E23_PeriphP_over_PeriphHA

    def get_E24_SubSe_over_SubHA(self):
        E24_SubSe_over_SubHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_se_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 34:  
                                sum_fragments_se_atoms += 1

            if sum_fragments_heavy_atoms > 0: 
                normalized_value = sum_fragments_se_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0

            E24_SubSe_over_SubHA.append(normalized_value)

        return E24_SubSe_over_SubHA

    def get_E25_PeriphSe_over_PeriphHA(self):
        E25_PeriphSe_over_PeriphHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_se_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1:  
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        for atom in fragment_mol.GetAtoms():
                            if atom.GetAtomicNum() == 34:  
                                sum_peripheral_se_atoms += 1

            if sum_peripheral_heavy_atoms > 0: 
                normalized_value = sum_peripheral_se_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0

            E25_PeriphSe_over_PeriphHA.append(normalized_value)

        return E25_PeriphSe_over_PeriphHA

    def get_E26_SubHetero_over_SubHA(self):
        E26_SubHetero_over_SubHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_fragments_heavy_atoms = 0
            sum_fragments_hetero_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    substituent_atoms = HeavyAtomCount(fragment_mol)
                    if substituent_atoms >= 2:  
                        sum_fragments_heavy_atoms += substituent_atoms
                        hetero_atoms = Chem.rdMolDescriptors.CalcNumHeteroatoms(fragment_mol)
                        sum_fragments_hetero_atoms += hetero_atoms

            if sum_fragments_heavy_atoms > 0:  
                normalized_value = sum_fragments_hetero_atoms / sum_fragments_heavy_atoms
            else:
                normalized_value = 0

            E26_SubHetero_over_SubHA.append(normalized_value)

        return E26_SubHetero_over_SubHA

    def get_E27_PeriphHetero_over_PeriphHA(self):
        E27_PeriphHetero_over_PeriphHA = []

        for i, fragments in enumerate(tqdm(self.fragment_smiles)):
            sum_peripheral_heavy_atoms = 0
            sum_peripheral_hetero_atoms = 0

            for fragment_smi in fragments:
                fragment_mol = Chem.MolFromSmiles(fragment_smi)
                if fragment_mol:
                    peripheral_atoms = HeavyAtomCount(fragment_mol)
                    if peripheral_atoms == 1: 
                        sum_peripheral_heavy_atoms += peripheral_atoms
                        hetero_atoms = Chem.rdMolDescriptors.CalcNumHeteroatoms(fragment_mol)
                        sum_peripheral_hetero_atoms += hetero_atoms

            if sum_peripheral_heavy_atoms > 0:  
                normalized_value = sum_peripheral_hetero_atoms / sum_peripheral_heavy_atoms
            else:
                normalized_value = 0

            E27_PeriphHetero_over_PeriphHA.append(normalized_value)

        return E27_PeriphHetero_over_PeriphHA
    
    def get_E28_rComplxHet(self):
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
        E28_rComplxHet = []
        
        for mol in tqdm(self.mols):
            mol = Chem.AddHs(mol)
            #AllChem.EmbedMolecule(mol)
            rings = mol.GetRingInfo().AtomRings()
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
            
            E28_rComplxHet.append(ring_complexity)

        return E28_rComplxHet

    
        
    # Group F：Count the functional Group related information
    def get_F01_Num_Carbonyls(self):

        F01_Num_Carbonyls = []
        carbonyl_pattern = Chem.MolFromSmarts('[#6;!$([#6](=[#8])([#8]))]=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(carbonyl_pattern)
                F01_Num_Carbonyls.append(len(matches))
            else:
                F01_Num_Carbonyls.append(0)
        return F01_Num_Carbonyls

    def get_F02_Num_Carboxylates(self):

        F02_Num_Carboxylates = []
        carboxylate_pattern = Chem.MolFromSmarts('[#6](=[#8])[#8;H1]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(carboxylate_pattern)
                F02_Num_Carboxylates.append(len(matches))
            else:
                F02_Num_Carboxylates.append(0)
        return F02_Num_Carboxylates

    def get_F03_Num_Alcohols(self):

        F03_Num_Alcohols = []
        # SMARTS to detect alcohols (C-O-H)，exclude Phenols
        alcohol_pattern = Chem.MolFromSmarts('[#6X4][OX2H]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(alcohol_pattern)
                F03_Num_Alcohols.append(len(matches))
            else:
                F03_Num_Alcohols.append(0)
        return F03_Num_Alcohols

    def get_F04_Num_Phenols(self):

        F04_Num_Phenols = []
        # SMARTS to find (aromatic C-O-H)
        phenol_pattern = Chem.MolFromSmarts('[c][#8;H1]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(phenol_pattern)
                F04_Num_Phenols.append(len(matches))
            else:
                F04_Num_Phenols.append(0)
        return F04_Num_Phenols

    def get_F05_Num_NH2(self):

        F05_Num_NH2 = []
        nh2_pattern = Chem.MolFromSmarts('[#7;H2;v3]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(nh2_pattern)
                F05_Num_NH2.append(len(matches))
            else:
                F05_Num_NH2.append(0)
        return F05_Num_NH2

    def get_F06_Num_NO2(self):

        F06_Num_NO2 = []
        no2_pattern = Chem.MolFromSmarts('[#6][#7](=[#8])~[#8]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(no2_pattern)
                F06_Num_NO2.append(len(matches))
            else:
                F06_Num_NO2.append(0)
        return F06_Num_NO2

    def get_F07_Num_CN(self):
        F07_Num_CN = []
        cn_pattern = Chem.MolFromSmarts('[#6]#[#7]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(cn_pattern)
                F07_Num_CN.append(len(matches))
            else:
                F07_Num_CN.append(0)
        return F07_Num_CN
    
    def get_F08_Cyclopropyl(self):
        F08_Cyclopropyl = []
        cyclopropyl_pattern = Chem.MolFromSmarts('[C]1[C][C]1')
        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(cyclopropyl_pattern)
                F08_Cyclopropyl.append(len(matches))
            else:
                F08_Cyclopropyl.append(0)
        return F08_Cyclopropyl
    def get_F09_Sulfonyl_Count(self):
        F09_Sulfonyl_Count = []
        sulfonyl_pattern = Chem.MolFromSmarts('[S](=[O])(=[O])-[*]')
        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(sulfonyl_pattern)
                F09_Sulfonyl_Count.append(len(matches))
            else:
                F09_Sulfonyl_Count.append(0)
        return F09_Sulfonyl_Count

    def get_F10_Pyranose_Count(self):
        """
         Calculate the number of six-membered sugar rings (pyran，吡喃环，rings) in a molecule
         It might be useful for macrolide anti-botics.
         It's hard to define the exact structure of sugar so we 2-Hydroxytetrahydropyran instead 
         """
        F10_Pyranose_Count = []
        sugar_pattern = Chem.MolFromSmarts('[O;r6]1[#6;r6][#6;r6][#6;r6][#6;r6][#6;r6]1-[O;!r]-[*]')
        for mol in tqdm(self.mols):
            if mol:
                count = len(mol.GetSubstructMatches(sugar_pattern))
                F10_Pyranose_Count.append(count)
            else:
                F10_Pyranose_Count.append(0)
        return F10_Pyranose_Count

    """
     Pan Assay Interference Compounds (or PAINS) are molecules that display non-specific binding,
     leading to unwanted side effects and false-positives in virtual screening.
     Common PAINS motifs include toxoflavin, isothiazolones, hydroxyphenyl hydrazones,
     curcumin, phenolsulfonamides, rhodanines, enones, quinones, and catechols.
     The Brenk filter removes molecules containing substructures
     with undesirable pharmacokinetics or toxicity. These include sulfates
     and phosphates that contribute to unfavourable pharmacokinetics, nitro groups which are mutagenic
     and 2-halopyridines and thiols which are both reactive.
     The NIH filter defined a list of functional groups with undesirable properties.
     These are split into those with reactive functionalities (including Michael acceptors, aldehydes, epoxides, alkyl halides, metals,
     2-halo pyridines, phosphorus nitrogen bonds, α-chloroketones and β-lactams)
     and medicinal chemistry exclusions (including oximes, crown ethers, hydrazines,
     flavanoids, polyphenols, primary halide sulfates and multiple nitro groups).
     """
    def get_F11_PAINS_Count(self):
        F11_PAINS_Count = []
        params_pains = FilterCatalogParams()
        params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_A)
        catalog_pains = FilterCatalog(params_pains)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_pains.GetMatches(mol)
                F11_PAINS_Count.append(len(matches))
            else:
                F11_PAINS_Count.append(0)
        return F11_PAINS_Count

    def get_F12_Brenk_Count(self):
        F12_Brenk_Count = []
        params_brenk = FilterCatalogParams()
        params_brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
        catalog_brenk = FilterCatalog(params_brenk)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_brenk.GetMatches(mol)
                F12_Brenk_Count.append(len(matches))
            else:
                F12_Brenk_Count.append(0)
        return F12_Brenk_Count

    def get_F13_NIH_Count(self):
        F13_NIH_Count = []
        params_nih = FilterCatalogParams()
        params_nih.AddCatalog(FilterCatalogParams.FilterCatalogs.NIH)
        catalog_nih = FilterCatalog(params_nih)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_nih.GetMatches(mol)
                F13_NIH_Count.append(len(matches))
            else:
                F13_NIH_Count.append(0)
        return F13_NIH_Count


        
    # Group G: The RING interactions with the MC RINGs related molecular descriptors.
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
    
    # Group H：Topological and connectivity descriptors.

    """ 
    Here we calculate topological and connectivity MolD for the macrocycle molecules
    The molecular descriptions can be found in : https://www.researchgate.net/publication/235919348_manual_for_chemopy
    The package is from https://github.com/gadsbyfly/PyBioMed
    """

    def get_H01_Balaban_J_Index(self):
        """
        H01: Balaban's J Index (J)
        A topological index sensitive to ring structures and substituent distribution patterns.
        Particularly useful for macrocycles to optimize substituent arrangement.
        """
        H01_Balaban_J_Index = []
        for mol in tqdm(self.mols):
            balaban_j = topology.CalculateBalaban(mol)
            H01_Balaban_J_Index.append(balaban_j)
        return H01_Balaban_J_Index

    def get_H02_BertzCT(self):
        """
        H02: BertzCT Index
        Quantifies topological complexity of macrocycles, correlating with synthetic 
        feasibility and conformational diversity. Useful for ranking candidate structures.
        """
        H02_BertzCT = []
        for mol in tqdm(self.mols):
            bertz_ct = topology.CalculateBertzCT(mol)
            H02_BertzCT.append(bertz_ct)
        return H02_BertzCT

    def get_H03_Petitjean_Index(self):
        """
        H03: Petitjean Index (petitjeant)
        Characterizes ring shape through diameter/radius ratio, helping to match
        macrocycles to target binding pocket geometry.
        """
        H03_Petitjean_Index = []
        for mol in tqdm(self.mols):
            petitjean = topology.CalculatePetitjean(mol)
            H03_Petitjean_Index.append(petitjean)
        return H03_Petitjean_Index

    def get_H04_Gutman_Index(self):
        """
        H04: Gutman Index (GMTI)
        Based on simple vertex degree to characterize topological features,
        useful for structural classification of macrocycles.
        """
        H04_Gutman_Index = []
        for mol in tqdm(self.mols):
            gutman = topology.CalculateGutmanTopo(mol)
            H04_Gutman_Index.append(gutman)
        return H04_Gutman_Index

    def get_H05_Radius_and_Diameter(self):
        """
        H05: Radius (radiust) & Diameter (diametert)
        Direct quantification of macrocycle size parameters, useful for
        excluding molecules that don't match target binding pocket dimensions.
        """
        H05_Radius = []
        H05_Diameter = []
        for mol in tqdm(self.mols):
            radius = topology.CalculateRadius(mol)
            diameter = topology.CalculateDiameter(mol)
            H05_Radius.append(radius)
            H05_Diameter.append(diameter)
        # Returning both as a tuple
        return (H05_Radius, H05_Diameter)

    def get_H06_Graph_Distance_Index(self):
        """
        H06: Graph Distance Index (Tigdi)
        Focuses on local distance features, reflecting the arrangement patterns
        of atoms within the macrocycle. Alternative to Wiener index.
        """
        H06_Graph_Distance = []
        for mol in tqdm(self.mols):
            graph_distance = topology.CalculateGraphDistance(mol)
            H06_Graph_Distance.append(graph_distance)
        return H06_Graph_Distance

    def get_H07_Xu_Index(self):
        """
        H07: Xu Index (Xu)
        Weights polar atom distribution, balancing membrane permeability and
        target binding. Essential for transmembrane macrocycles.
        """
        H07_Xu_Index = []
        for mol in tqdm(self.mols):
            xu_index = topology.CalculateXuIndex(mol)
            H07_Xu_Index.append(xu_index)
        return H07_Xu_Index

    def get_H08_Harary_Number(self):
        """
        H08: Harary Number (Thara)
        Captures short-range interactions (hydrogen bonds/π-π stacking),
        essential for designing self-folding macrocycles like cyclic peptides.
        """
        H08_Harary_Number = []
        for mol in tqdm(self.mols):
            harary = topology.CalculateHarary(mol)
            H08_Harary_Number.append(harary)
        return H08_Harary_Number
    
    def get_H09_Chi0(self):
        """
        H09: Chi0 (Zero-order connectivity index)
        Reflects basic topological size and complexity of macrocycles.
        Selected for its ability to characterize overall molecular size,
        directly impacting pharmacokinetic properties like solubility.
        """
        H09_Chi0 = []
        for mol in tqdm(self.mols):
            chi0 = connectivity.CalculateChi0(mol)
            H09_Chi0.append(chi0)
        return H09_Chi0

    def get_H10_Chi4pc(self):
        """
        H10: Chi4pc (Path/cluster connectivity index)
        Measures mixed path/cluster topological features in macrocycles.
        Chosen to capture complex ring systems with branching, distinguishing
        between rigid rings and flexible chains relevant for target binding.
        """
        H10_Chi4pc = []
        for mol in tqdm(self.mols):
            chi4pc = connectivity.CalculateChi4pc(mol)
            H10_Chi4pc.append(chi4pc)
        return H10_Chi4pc

    def get_H11_Chiv3c(self):
        """
        H11: Chiv3c (Valence-modified cluster connectivity)
        Valence-adjusted connectivity for 3-atom clusters.
        Incorporates electronic properties of atoms, capturing hydrogen bond
        donors/acceptors and polarity features crucial for macrocycle binding.
        """
        H11_Chiv3c = []
        for mol in tqdm(self.mols):
            chiv3c = connectivity.CalculateChiv3c(mol)
            H11_Chiv3c.append(chiv3c)
        return H11_Chiv3c

    def get_H12_DeltaChi0(self):
        """
        H12: DeltaChi0 (Difference between valence and non-valence Chi0)
        Measures deviation between electronic distribution and topological structure.
        Selected for potential correlation with molecular polarity and charge distribution,
        predicting macrocycle solubility and membrane permeability.
        """
        H12_DeltaChi0 = []
        for mol in tqdm(self.mols):
            delta_chi0 = connectivity.CalculateDeltaChi0(mol)
            H12_DeltaChi0.append(delta_chi0)
        return H12_DeltaChi0

    def get_H13_Chi6p(self):
        """
        H13: Chi6p (Sixth-order path connectivity)
        Characterizes extended continuous atom chains in macrocycles.
        Higher-order path descriptors reflect ring extensibility and conformational
        flexibility, influencing binding mode and pocket size matching.
        """
        H13_Chi6p = []
        for mol in tqdm(self.mols):
            chi6p = connectivity.CalculateChi6p(mol)
            H13_Chi6p.append(chi6p)
        return H13_Chi6p
    
    ### Count these index again for the ring structure


    def get_H14_Balaban_J_Index_Ring(self):
        """
        H14: Balaban's J Index (J) for ring-stripped molecules
        """
        H14_Balaban_J_Index_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                balaban_j = topology.CalculateBalaban(mol)
                H14_Balaban_J_Index_Ring.append(balaban_j)
            else:
                H14_Balaban_J_Index_Ring.append(None)
        return H14_Balaban_J_Index_Ring

    def get_H15_BertzCT_Ring(self):
        """
        H15: BertzCT Index for ring-stripped molecules
        """
        H15_BertzCT_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                bertz_ct = topology.CalculateBertzCT(mol)
                H15_BertzCT_Ring.append(bertz_ct)
            else:
                H15_BertzCT_Ring.append(None)
        return H15_BertzCT_Ring

    def get_H16_Gutman_Index_Ring(self):
        """
        H16: Gutman Index for ring-stripped molecules
        """
        H16_Gutman_Index_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                gutman = topology.CalculateGutmanTopo(mol)
                H16_Gutman_Index_Ring.append(gutman)
            else:
                H16_Gutman_Index_Ring.append(None)
        return H16_Gutman_Index_Ring

    def get_H17_Radius_and_Diameter_Ring(self):
        """
        H17: Radius & Diameter for ring-stripped molecules
        """
        H17_Radius_Ring = []
        H17_Diameter_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                radius = topology.CalculateRadius(mol)
                diameter = topology.CalculateDiameter(mol)
                H17_Radius_Ring.append(radius)
                H17_Diameter_Ring.append(diameter)
            else:
                H17_Radius_Ring.append(None)
                H17_Diameter_Ring.append(None)
        return (H17_Radius_Ring, H17_Diameter_Ring)

    def get_H18_Graph_Distance_Index_Ring(self):
        """
        H18: Graph Distance Index for ring-stripped molecules
        """
        H18_Graph_Distance_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                graph_distance = topology.CalculateGraphDistance(mol)
                H18_Graph_Distance_Ring.append(graph_distance)
            else:
                H18_Graph_Distance_Ring.append(None)
        return H18_Graph_Distance_Ring

    def get_H19_Xu_Index_Ring(self):
        """
        H19: Xu Index for ring-stripped molecules
        """
        H19_Xu_Index_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                xu_index = topology.CalculateXuIndex(mol)
                H19_Xu_Index_Ring.append(xu_index)
            else:
                H19_Xu_Index_Ring.append(None)
        return H19_Xu_Index_Ring

    def get_H20_Harary_Number_Ring(self):
        """
        H20: Harary Number for ring-stripped molecules
        """
        H20_Harary_Number_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                harary = topology.CalculateHarary(mol)
                H20_Harary_Number_Ring.append(harary)
            else:
                H20_Harary_Number_Ring.append(None)
        return H20_Harary_Number_Ring

    def get_H21_Chi0_Ring(self):
        """
        H21: Chi0 for ring-stripped molecules
        """
        H21_Chi0_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                chi0 = connectivity.CalculateChi0(mol)
                H21_Chi0_Ring.append(chi0)
            else:
                H21_Chi0_Ring.append(None)
        return H21_Chi0_Ring

    def get_H22_DeltaChi0_Ring(self):
        """
        H22: DeltaChi0 for ring-stripped molecules
        """
        H22_DeltaChi0_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                delta_chi0 = connectivity.CalculateDeltaChi0(mol)
                H22_DeltaChi0_Ring.append(delta_chi0)
            else:
                H22_DeltaChi0_Ring.append(None)
        return H22_DeltaChi0_Ring

    def get_H23_Chi6p_Ring(self):
        """
        H23: Chi6p for ring-stripped molecules
        """
        H23_Chi6p_Ring = []
        for mol in tqdm(self.ring_mol_stripped):
            if mol is not None:
                chi6p = connectivity.CalculateChi6p(mol)
                H23_Chi6p_Ring.append(chi6p)
            else:
                H23_Chi6p_Ring.append(None)
        return H23_Chi6p_Ring

    # Group I：pKa Related MolD
    def get_I01_acid_count(self):
        """Calculate number of acidic centers for each molecule"""
        results = []
        for i, (smiles, mol) in enumerate(tqdm(zip(self.smiles, self.mols))):
            if mol is None:
                results.append(0)
                continue
                
            try:
                base_centers, acid_centers = self._predict_with_fallback(mol)
                results.append(len(acid_centers))
            except Exception:
                results.append(0)
                
        return results
    
    def get_I02_base_count(self):
        """Calculate number of basic centers for each molecule"""
        results = []
        for i, (smiles, mol) in enumerate(tqdm(zip(self.smiles, self.mols))):
            if mol is None:
                results.append(0)
                continue
                
            try:
                base_centers, acid_centers = self._predict_with_fallback(mol)
                results.append(len(base_centers))
            except Exception:
                results.append(0)
                
        return results
    
    def get_I03_most_acidic(self):
        """Calculate most acidic pKa value for each molecule"""
        results = []
        for i, (smiles, mol) in enumerate(tqdm(zip(self.smiles, self.mols))):
            if mol is None:
                results.append(None)
                continue
                
            try:
                base_centers, acid_centers = self._predict_with_fallback(mol)
                acid_values = [float(pka) for pka in acid_centers.values()]
                results.append(min(acid_values) if acid_values else 14)
            except Exception:
                results.append(14)
                
        return results
    
    def get_I04_most_basic(self):
        """Calculate most basic pKa value for each molecule"""
        results = []
        for i, (smiles, mol) in enumerate(tqdm(zip(self.smiles, self.mols))):
            if mol is None:
                results.append(None)
                continue
                
            try:
                base_centers, acid_centers = self._predict_with_fallback(mol)
                base_values = [float(pka) for pka in base_centers.values()]
                results.append(max(base_values) if base_values else 14)
            except Exception:
                results.append(14)
                
        return results
    
    def _predict_with_fallback(self, mol):
        """Helper method to predict pKa values with fallback for uncharged molecules"""
        try:
            return predict_pka.predict(mol)
        except Exception as predict_error:
            if "Uncharger.uncharge" in str(predict_error):
                return predict_pka.predict(mol, uncharged=False)
            else:
                raise predict_error
    
    def get_validity_status(self):
        """Return validity status for each molecule"""
        results = []
        for i, (smiles, mol) in enumerate(zip(self.smiles, self.mols)):
            if mol is None:
                results.append(False)
                continue
                
            try:
                self._predict_with_fallback(mol)
                results.append(True)
            except Exception:
                results.append(False)
                
        return results

    # Group J：Non-numeric MolD

    def get_J01_macrocycle_ring_smiles(self):
        J01_ring_smiles = []
        for mol in tqdm(self.ring_mol_stripped):
            macrocycle_ring_smiles = Chem.MolToSmiles(mol)
            J01_ring_smiles.append(macrocycle_ring_smiles)
        return J01_ring_smiles

    def get_J02_macrocycle_peripheral_smiles(self):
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
                    J02_peripheral_smiles_list.append("")
            else:
                J02_peripheral_smiles_list.append("")
                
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


    def result(self):
        A01_molecular_weights = self.get_A01_molecular_weight()
        A02_cLogP = self.get_A02_cLogP()
        A03_Num_H_donors = self.get_A03_Num_H_donors()
        A04_Num_H_Acceptors = self.get_A04_Num_H_Acceptors()
        A05_TPSA = self.get_A05_TPSA()
        A06_Num_Rotatable_Bonds = self.get_A06_Num_Rotatable_Bonds()
        A07_ring_sizes = self.get_A07_macrocycle_ring_size()
        A08_Kier_index = self.get_A08_Kier_index()
        print("Hooray! 🎉 Group A MolD calculation succeed!!")
        
    ##
        B01_free_amide_counts = self.get_B01_free_amide_count()
        B02_sub_amide_counts = self.get_B02_sub_amide_count()
        B03_overall_amide_counts = self.get_B03_overall_amide_count()
        B04_macrocycle_free_amide_ratios = self.get_B04_macrocycle_free_amide_ratio()
        B05_macrocycle_amide_ratios = self.get_B05_macrocycle_amide_ratio()
        B06_Ring_Chiral_Centers_Normalised = self.get_B06_Ring_Chiral_Centers_Normalised()
        B07_Normalised_Ring_Sizes = self.get_B07_Normalised_Ring_Size()
        B08_Ring_Heteros_Normalised = self.get_B08_Ring_Hetero_Normalised()
        B09_Macrocycle_Fsp3 = self.get_B09_Macrocycle_Fsp3()
        B10_rComplxC = self.get_B10_rComplxC()
        print("Hooray! 🎉 Group B MolD calculation succeed!!")
    ##
        C01_heavy_atom_counts = self.get_C01_heavy_atom_count()
        C02_Num_Carbon_Atoms = self.get_C02_Num_Carbon_Atoms()
        C03_Num_Nitrogen_Atoms = self.get_C03_Num_Nitrogen_Atoms()
        C04_Num_Oxygen_Atoms = self.get_C04_Num_Oxygen_Atoms()
        C05_Num_Sulfur_Atoms = self.get_C05_Num_Sulfur_Atoms()
        C06_Num_Phosphorus_Atoms = self.get_C06_Num_Phosphorus_Atoms()
        C07_num_rings = self.get_C07_num_of_rings()
        C08_num_aromatic_rings = self.get_C08_num_of_aromatic_rings()
        C09_Num_Charged_Atoms = self.get_C09_Num_Charged_Atoms()
        C10_Net_Charge = self.get_C10_Net_Charge()
        C11_fraction_sp3_carbons = self.get_C11_fraction_sp3_carbons()
        C12_Ratio_Total_N_to_Os = self.get_C12_Ratio_Total_N_to_O()
        C13_Chiral_Centers_Normalised = self.get_C13_Chiral_Centers_Normalised()
        C14_Heteroatoms_Normalised = self.get_C14_Heteroatoms_Normalised()
        C15_Degree_of_Unsaturation = self.get_C15_Degree_of_Unsaturation()
        C16_Hydrophilic_index = self.get_C16_Hydrophilic_index()
        print("Hooray! 🎉 Group C MolD calculation succeed!!")
    ##
        D01_Num_Large_Substituents = self.get_D01_Num_Large_Substituents()
        D02_Num_Small_Substituents = self.get_D02_Num_Small_Substituents()
        D03_Normalised_Sub_HAs = self.get_D03_Normalised_Sub_HA()
        D04_Normalised_Num_Sub_MRSs = self.get_D04_Normalised_Num_Sub_MRS()
        D05_Normalised_Num_Periph_MRSs =self.get_D05_Normalised_Num_Periph_MRS()
        D06_Ratio_Sub_N_to_Os = self.get_D06_Ratio_Sub_N_to_O()
        D07_Ratio_Periph_N_to_Os = self.get_D07_Ratio_Periph_N_to_O()
        D08_Substituent_Fsp3 = self.get_D08_Substituent_Fsp3()
        D09_Max_Substituent_Size = self.get_D09_Max_Substituent_Size()
        D10_Min_Substituent_Size = self.get_D10_Min_Substituent_Size()
        D11_Mean_Substituent_Size = self.get_D11_Mean_Substituent_Size()
        D12_Substituent_Size_StdDev = self.get_D12_Substituent_Size_StdDev()
        D13_Substituent_Size_CV = self.get_D13_Substituent_Size_CV() 
        D14_Sub_Flexibility_Fraction = self.get_D14_Sub_Flexibility_Fraction()
        D15_Sub_RigidB = self.get_D15_Sub_RigidB()
        D16_Max_Gap_Size = self.get_D16_Max_Gap_Size()
        D17_Min_Gap_Size = self.get_D17_Min_Gap_Size()
        D18_Mean_Gap_Size = self.get_D18_Mean_Gap_Size()
        D19_Gap_Size_StdDev = self.get_D19_Gap_Size_StdDev()
        D20_Gap_Size_CV = self.get_D20_Gap_Size_CV()
        print("Hooray! 🎉 Group D MolD calculation succeed!!")
     #
    ##
        E01_Ring_Oxygens_Normalised = self.get_E01_Ring_Oxygens_Normalised()
        E02_Total_Oxygens_Normalised = self.get_E02_Total_Oxygens_Normalised()
        E03_Ring_Nitrogens_Normalised = self.get_E03_Ring_Nitrogens_Normalised()
        E04_Total_Nitrogens_Normalised = self.get_E04_Total_Nitrogens_Normalised()
        E05_Ring_Sulfurs_Normalised = self.get_E05_Ring_Sulfurs_Normalised()
        E06_Total_Sulfurs_Normalised = self.get_E06_Total_Sulfurs_Normalised()
        E07_Ring_Phosphorus_Normalised = self.get_E07_Ring_Phosphorus_Normalised()
        E08_Total_Phosphorus_Normalised = self.get_E08_Total_Phosphorus_Normalised()
        E09_Ring_Selenium_Normalised = self.get_E09_Ring_Selenium_Normalised()
        E10_Total_Selenium_Normalised = self.get_E10_Total_Selenium_Normalised()
        E11_Ring_Nitrogens_over_Oxygens = self.get_E11_Ring_Nitrogens_over_Oxygens()
        E12_SubO_over_SubHA = self.get_E12_SubO_over_SubHA()
        E13_PeriphO_over_PeriphHA = self.get_E13_PeriphO_over_PeriphHA()
        E14_SubF_over_SubHA = self.get_E14_SubF_over_SubHA()
        E15_PeriphF_over_PeriphHA = self.get_E15_PeriphF_over_PeriphHA()
        E16_SubCl_over_SubHA = self.get_E16_SubCl_over_SubHA()
        E17_PeriphCl_over_PeriphHA = self.get_E17_PeriphCl_over_PeriphHA()
        E18_SubBr_over_SubHA = self.get_E18_SubBr_over_SubHA()
        E19_PeriphBr_over_PeriphHA = self.get_E19_PeriphBr_over_PeriphHA()
        E20_SubN_over_SubHA = self.get_E20_SubN_over_SubHA()
        E21_PeriphN_over_PeriphHA = self.get_E21_PeriphN_over_PeriphHA()
        E22_SubP_over_SubHA = self.get_E22_SubP_over_SubHA()
        E23_PeriphP_over_PeriphHA = self.get_E23_PeriphP_over_PeriphHA()
        E24_SubSe_over_SubHA = self.get_E24_SubSe_over_SubHA()
        E25_PeriphSe_over_PeriphHA = self.get_E25_PeriphSe_over_PeriphHA()
        E26_SubHetero_over_SubHA = self.get_E26_SubHetero_over_SubHA()
        E27_PeriphHetero_over_PeriphHA = self.get_E27_PeriphHetero_over_PeriphHA()
        E28_rComplxHet = self.get_E28_rComplxHet()
        print("Hooray! 🎉 Group E MolD calculation succeed!!")
    #
        F01_Num_Carbonyls = self.get_F01_Num_Carbonyls()
        F02_Num_Carboxylates = self.get_F02_Num_Carboxylates()
        F03_Num_Alcohols = self.get_F03_Num_Alcohols()
        F04_Num_Phenols = self.get_F04_Num_Phenols()
        F05_Num_NH2 = self.get_F05_Num_NH2()
        F06_Num_NO2 = self.get_F06_Num_NO2()
        F07_Num_CN = self.get_F07_Num_CN()
        F08_Cyclopropyl = self.get_F08_Cyclopropyl()
        F09_Sulfonyl_Count = self.get_F09_Sulfonyl_Count()
        F10_Pyranose_Count = self.get_F10_Pyranose_Count()
        F11_PAINS_Count = self.get_F11_PAINS_Count()
        F12_Brenk_Count = self.get_F12_Brenk_Count()
        F13_NIH_Count = self.get_F13_NIH_Count()
        print("Hooray! 🎉 Group F MolD calculation succeed!!")

        print("Group G MolD calculation started! This process might take a little longer time...🍵")
        G01_Spiro_atom_Normalised = self.get_G01_Spiro_atom_Normalised()
        G02_Fused_bond_Normalised = self.get_G02_Fused_bond_Normalised()
        G03_Bridgehead_atoms_Normalised = self.get_G03_Bridgehead_atoms_Normalised()
        G04_Bridge_Rings_Normalised = self.get_G04_Bridge_Rings_Normalised()     
        G05_Bridge_Atoms_Normalised = self.get_G05_Bridge_Atoms_Normalised()
        G06_Restricted_Fraction = self.get_G06_Restricted_Fraction()
        print("Hooray! 🎉 Group G MolD calculation succeed!!")

        H01_Balaban_J_Index = self.get_H01_Balaban_J_Index()
        H02_BertzCT = self.get_H02_BertzCT()
        H03_Petitjean_Index = self.get_H03_Petitjean_Index()
        H04_Gutman_Index = self.get_H04_Gutman_Index()
        H05_Radius, H05_Diameter = self.get_H05_Radius_and_Diameter()
        H06_Graph_Distance = self.get_H06_Graph_Distance_Index()
        H07_Xu_Index = self.get_H07_Xu_Index()
        H08_Harary_Number = self.get_H08_Harary_Number()
        H09_Chi0 = self.get_H09_Chi0()
        H10_Chi4pc = self.get_H10_Chi4pc()
        H11_Chiv3c = self.get_H11_Chiv3c()
        H12_DeltaChi0 = self.get_H12_DeltaChi0()
        H13_Chi6p = self.get_H13_Chi6p()
        H14_Balaban_J_Index_Ring = self.get_H14_Balaban_J_Index_Ring()
        H15_BertzCT_Ring = self.get_H15_BertzCT_Ring()
        H16_Gutman_Index_Ring = self.get_H16_Gutman_Index_Ring()
        H17_Radius_Ring, H17_Diameter_Ring = self.get_H17_Radius_and_Diameter_Ring()
        H18_Graph_Distance_Ring = self.get_H18_Graph_Distance_Index_Ring()
        H19_Xu_Index_Ring = self.get_H19_Xu_Index_Ring()
        H20_Harary_Number_Ring = self.get_H20_Harary_Number_Ring()
        H21_Chi0_Ring = self.get_H21_Chi0_Ring()
        H22_DeltaChi0_Ring = self.get_H22_DeltaChi0_Ring()
        H23_Chi6p_Ring = self.get_H23_Chi6p_Ring()

        print("Hooray! 🎉 Group H MolD calculation succeed!!")

        print("Attention ⚠️： Please Calculate Group I MolD in another Jupyter Notebook")
        
        J01_ring_smiles = self.get_J01_macrocycle_ring_smiles()
        J02_peripheral_smiles_list = self.get_J02_macrocycle_peripheral_smiles()
        J03_macrocycle_ring_smiles_nonstripped = self.get_J03_macrocycle_ring_smiles_nonstripped()
        J04_murcko_scaffold_smiles = self.get_J04_murcko_scaffold_smiles()
        J05_generic_murcko_scaffold_smiles = self.get_J05_generic_murcko_scaffold_smiles()
        print("Hooray! 🎉 Group J MolD calculation succeed!!")
        # Generate the DataFrame
        
        result_df = pd.DataFrame(
            {
          "A01_MW": A01_molecular_weights,
          "A02_cLogP": A02_cLogP,
          "A03_HBD": A03_Num_H_donors,
          "A04_HBA": A04_Num_H_Acceptors,
          "A05_TPSA": A05_TPSA,
          "A06_NRB": A06_Num_Rotatable_Bonds,
          "A07_MRS": A07_ring_sizes,
          "A08_KI": A08_Kier_index,
          
          "B01_free_amide_counts": B01_free_amide_counts,
          "B02_sub_amide_counts": B02_sub_amide_counts,
          "B03_overall_amide_counts": B03_overall_amide_counts,
          "B04_macrocycle_free_amide_ratios": B04_macrocycle_free_amide_ratios,
          "B05_macrocycle_amide_ratios": B05_macrocycle_amide_ratios,
          "B06_Ring_Chiral_Centers_Normalised": B06_Ring_Chiral_Centers_Normalised,
          "B07_Normalised_Ring_Sizes": B07_Normalised_Ring_Sizes,
          "B08_Ring_Heteros_Normalised": B08_Ring_Heteros_Normalised,
          "B09_Macrocycle_Fsp3": B09_Macrocycle_Fsp3,
          "B10_rComplxC": B10_rComplxC,
          
          "C01_heavy_atom_count": C01_heavy_atom_counts,
          "C02_C_count": C02_Num_Carbon_Atoms,
          "C03_N_count": C03_Num_Nitrogen_Atoms,
          "C04_O_count": C04_Num_Oxygen_Atoms,
          "C05_S_count": C05_Num_Sulfur_Atoms,
          "C06_P_count": C06_Num_Phosphorus_Atoms,
          "C07_ring_count": C07_num_rings,
          "C08_aromatic_ring_count": C08_num_aromatic_rings,
          "C09_charged_atom_count": C09_Num_Charged_Atoms,
          "C10_net_charge": C10_Net_Charge,
          "C11_fraction_sp3_carbons": C11_fraction_sp3_carbons,
          "C12_Ratio_Total_N_to_Os": C12_Ratio_Total_N_to_Os,
          "C13_Chiral_Centers_Normalised": C13_Chiral_Centers_Normalised,
          "C14_Heteroatoms_Normalised": C14_Heteroatoms_Normalised,
          "C15_Degree_of_Unsaturation": C15_Degree_of_Unsaturation,
          "C16_Hydrophilic_index": C16_Hydrophilic_index,
#
          
#
#
#
          "D01_Num_Large_Substituents":D01_Num_Large_Substituents,
          "D02_Num_Small_Substituents":D02_Num_Small_Substituents,
          "D03_Normalised_Sub_HAs":D03_Normalised_Sub_HAs,
          "D04_Normalised_Num_Sub_MRSs":D04_Normalised_Num_Sub_MRSs,
          "D05_Normalised_Num_Periph_MRSs":D05_Normalised_Num_Periph_MRSs,
          "D06_Ratio_Sub_N_to_Os":D06_Ratio_Sub_N_to_Os,
          "D07_Ratio_Periph_N_to_Os":D07_Ratio_Periph_N_to_Os,
          "D08_Substituent_Fsp3":D08_Substituent_Fsp3,
          "D09_Max_Substituent_Size": D09_Max_Substituent_Size,
          "D10_Min_Substituent_Size": D10_Min_Substituent_Size,
          "D11_Mean_Substituent_Size": D11_Mean_Substituent_Size,
          "D12_Substituent_Size_StdDev": D12_Substituent_Size_StdDev,
          "D13_Substituent_Size_CV": D13_Substituent_Size_CV,
          "D14_Sub_Flexibility_Fraction": D14_Sub_Flexibility_Fraction,
          "D15_Sub_RigidB":D15_Sub_RigidB,
          "D16_Max_Gap_Size": D16_Max_Gap_Size,
          "D17_Min_Gap_Size": D17_Min_Gap_Size,
          "D18_Mean_Gap_Size": D18_Mean_Gap_Size,
          "D19_Gap_Size_StdDev": D19_Gap_Size_StdDev,
          "D20_Gap_Size_CV": D20_Gap_Size_CV,
           #
           "E01_Ring_Oxygens_Normalised": E01_Ring_Oxygens_Normalised,
           "E02_Total_Oxygens_Normalised": E02_Total_Oxygens_Normalised,
           "E03_Ring_Nitrogens_Normalised": E03_Ring_Nitrogens_Normalised,
           "E04_Total_Nitrogens_Normalised": E04_Total_Nitrogens_Normalised,
           "E05_Ring_Sulfurs_Normalised": E05_Ring_Sulfurs_Normalised,
           "E06_Total_Sulfurs_Normalised": E06_Total_Sulfurs_Normalised,
           "E07_Ring_Phosphorus_Normalised": E07_Ring_Phosphorus_Normalised,
           "E08_Total_Phosphorus_Normalised": E08_Total_Phosphorus_Normalised,
           "E09_Ring_Selenium_Normalised": E09_Ring_Selenium_Normalised,
           "E10_Total_Selenium_Normalised": E10_Total_Selenium_Normalised,    
           "E11_Ring_Nitrogens_over_Oxygens":E11_Ring_Nitrogens_over_Oxygens,
           "E12_SubO_over_SubHA": E12_SubO_over_SubHA,
           "E13_PeriphO_over_PeriphHA": E13_PeriphO_over_PeriphHA,
           "E14_SubF_over_SubHA": E14_SubF_over_SubHA,
           "E15_PeriphF_over_PeriphHA": E15_PeriphF_over_PeriphHA,
           "E16_SubCl_over_SubHA": E16_SubCl_over_SubHA,
           "E17_PeriphCl_over_PeriphHA": E17_PeriphCl_over_PeriphHA,
           "E18_SubBr_over_SubHA": E18_SubBr_over_SubHA,
           "E19_PeriphBr_over_PeriphHA": E19_PeriphBr_over_PeriphHA,
           "E20_SubN_over_SubHA": E20_SubN_over_SubHA,
           "E21_PeriphN_over_PeriphHA": E21_PeriphN_over_PeriphHA,
           "E22_SubP_over_SubHA": E22_SubP_over_SubHA,
           "E23_PeriphP_over_PeriphHA": E23_PeriphP_over_PeriphHA,
           "E24_SubSe_over_SubHA": E24_SubSe_over_SubHA,
           "E25_PeriphSe_over_PeriphHA": E25_PeriphSe_over_PeriphHA,
           "E26_SubHetero_over_SubHA": E26_SubHetero_over_SubHA,
           "E27_PeriphHetero_over_PeriphHA": E27_PeriphHetero_over_PeriphHA,
           "E28_rComplxHet":E28_rComplxHet,
#
           "F01_Num_Carbonyls": F01_Num_Carbonyls,
           "F02_Num_Carboxylates": F02_Num_Carboxylates,
           "F03_Num_Alcohols": F03_Num_Alcohols, 
           "F04_Num_Phenols": F04_Num_Phenols,
           "F05_Num_NH2": F05_Num_NH2,
           "F06_Num_NO2": F06_Num_NO2,
           "F07_Num_CN": F07_Num_CN,
           "F08_Cyclopropyl":F08_Cyclopropyl,
           "F09_Sulfonyl_Count": F09_Sulfonyl_Count,
           "F10_Pyranose_Count": F10_Pyranose_Count,
           "F11_PAINS_Count": F11_PAINS_Count,
           "F12_Brenk_Count": F12_Brenk_Count,
           "F13_NIH_Count": F13_NIH_Count,
          
           "G01_Spiro_atom_Normalised":G01_Spiro_atom_Normalised,
           "G02_Fused_bond_Normalised":G02_Fused_bond_Normalised,
           "G03_Bridgehead_atoms_Normalised":G03_Bridgehead_atoms_Normalised,
           "G04_Bridge_Rings_Normalised":G04_Bridge_Rings_Normalised,
           "G05_Bridge_Atoms_Normalised": G05_Bridge_Atoms_Normalised,
           "G06_Restricted_Fraction":G06_Restricted_Fraction,

            "H01_Balaban_J_Index": H01_Balaban_J_Index,
            "H02_BertzCT": H02_BertzCT,
            "H03_Petitjean_Index": H03_Petitjean_Index,
            "H04_Gutman_Index": H04_Gutman_Index,
            "H05_Radius": H05_Radius,
            "H05_Diameter": H05_Diameter,
            "H06_Graph_Distance": H06_Graph_Distance,
            "H07_Xu_Index": H07_Xu_Index,
            "H08_Harary_Number": H08_Harary_Number,
            "H09_Chi0": H09_Chi0,
            "H10_Chi4pc": H10_Chi4pc,
            "H11_Chiv3c": H11_Chiv3c,
            "H12_DeltaChi0": H12_DeltaChi0,
            "H13_Chi6p": H13_Chi6p,
            "H14_Balaban_J_Index_Ring": H14_Balaban_J_Index_Ring,
            "H15_BertzCT_Ring": H15_BertzCT_Ring,
            "H16_Gutman_Index_Ring": H16_Gutman_Index_Ring,
            "H17_Radius_Ring": H17_Radius_Ring,
            "H17_Diameter_Ring": H17_Diameter_Ring,
            "H18_Graph_Distance_Ring": H18_Graph_Distance_Ring,
            "H19_Xu_Index_Ring": H19_Xu_Index_Ring,
            "H20_Harary_Number_Ring": H20_Harary_Number_Ring,
            "H21_Chi0_Ring": H21_Chi0_Ring,
            "H22_DeltaChi0_Ring": H22_DeltaChi0_Ring,
            "H23_Chi6p_Ring": H23_Chi6p_Ring,
            "I01_acid_count": self.get_I01_acid_count(),
            "I02_base_count": self.get_I02_base_count(),
            "I03_most_acidic": self.get_I03_most_acidic(),
            "I04_most_basic": self.get_I04_most_basic(),

            "J01_Macrocycle_Ring_SMILES": J01_ring_smiles,
            "J02_Macrocycle_Peripheral_Smiles": J02_peripheral_smiles_list,
            "J03_macrocycle_ring_smiles_nonstripped": J03_macrocycle_ring_smiles_nonstripped,
            "J04_Murcko_Scaffold_SMILES": J04_murcko_scaffold_smiles,
            "J05_Generic_Murcko_Scaffold_SMILES": J05_generic_murcko_scaffold_smiles,
            }

        )
        return result_df
    
rdkit_featurizer = process(smiles_list)
rdkit_features = rdkit_featurizer.result()
result_df = pd.concat([sample_data, rdkit_features], axis =1)
result_df.to_csv("TestResult.csv",encoding='utf_8_sig')

print("\n \n 🍾🍾🍾 \nAll descriptor calculation completed!( •̀ ω •́ )✧ \nPlease check the result!\n👏👏👏\n \n")

