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


def _get_macrocycle_ring_mol_2(mol, strip=True):
    """
    Helper to identify the macrocycle ring and its atoms.

    Stereochemistry is removed.
    The molecule is kekulized before extracting the macrocycle ring so that
    the macrocycle ring has a fixed single/double bond representation.
    """
    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)

    try:
        Chem.Kekulize(mol, clearAromaticFlags=True)
    except Exception:
        pass

    ri = mol.GetRingInfo()
    if not ri.AtomRings():
        return None, set()

    atoms_ring = max(ri.AtomRings(), key=len)

    if strip:
        macrocycle_smiles = AllChem.MolFragmentToSmiles(
            mol,
            atomsToUse=list(atoms_ring),
            isomericSmiles=False,
            kekuleSmiles=True,
            canonical=True,
        )
    else:
        query = Chem.MolFromSmarts('[!#1;!#7]~[R]*')
        matches = mol.GetSubstructMatches(query)
        atoms_to_use = list(atoms_ring) + [m[0] for m in matches]
        macrocycle_smiles = AllChem.MolFragmentToSmiles(
            mol,
            atomsToUse=atoms_to_use,
            isomericSmiles=False,
            kekuleSmiles=True,
            canonical=True,
        )

    macrocycle_mol = Chem.MolFromSmiles(macrocycle_smiles)

    if macrocycle_mol:
        mol_frags = rdmolops.GetMolFrags(macrocycle_mol, asMols=True)
        largest_mol = max(
            mol_frags,
            default=macrocycle_mol,
            key=lambda m: m.GetNumAtoms()
        )
        return largest_mol, set(atoms_ring)

    return None, set(atoms_ring)


class OnionAnalyzer(MacrocycleCalculator):
    """
    OnionAnalyzer: Extract and analyse molecule scaffolds layer by layer.
    """

    def _fallback_ring_smiles(self, mol_index):
        """
        Fallback to the precomputed first-layer macrocycle ring.
        """
        if hasattr(self, 'ring_mol_stripped') and mol_index < len(self.ring_mol_stripped):
            return Chem.MolToSmiles(
                self.ring_mol_stripped[mol_index],
                isomericSmiles=False
            )
        return ""

    def _prepare_layer_mol_and_ring(self, mol):
        """
        Prepare a molecule for all macrocycle layers.

        This is the key consistency step.

        All layer functions should use this molecule when generating
        SMILES/SMARTS fragments so that the macrocycle ring internal
        single/double bond pattern is the same across:

        - macrocycle ring;
        - peripheral layer;
        - alpha atom layer;
        - substituent layer;
        - alpha SMARTS layers.

        The molecule is copied, stereochemistry is removed, and aromatic
        systems are kekulized once with clearAromaticFlags=True.
        """
        layer_mol = Chem.Mol(mol)
        Chem.RemoveStereochemistry(layer_mol)

        kekule_mol = Chem.Mol(layer_mol)
        try:
            Chem.Kekulize(kekule_mol, clearAromaticFlags=True)
            layer_mol = kekule_mol
        except Exception:
            # If kekulization fails, keep the stereo-stripped molecule.
            # Downstream MolFragmentToSmiles(..., kekuleSmiles=True) will
            # still attempt a kekulized representation.
            pass

        ri = layer_mol.GetRingInfo()
        if not ri.AtomRings():
            return layer_mol, set()

        atoms_ring = set(max(ri.AtomRings(), key=len))
        return layer_mol, atoms_ring

    def _is_peripheral_atom(self, atom, ring_atom_idx, atoms_ring):
        """
        Same peripheral definition used by get_macrocycle_peripheral_smiles().

        A peripheral atom is:
        - outside the macrocycle ring;
        - not hydrogen;
        - not itself in any ring;
        - attached only to the macrocycle ring atom and hydrogens.
        """
        atom_idx = atom.GetIdx()

        if atom_idx in atoms_ring:
            return False
        if atom.GetAtomicNum() == 1:
            return False
        if atom.IsInRing():
            return False

        return all(
            nb.GetAtomicNum() == 1 or nb.GetIdx() == ring_atom_idx
            for nb in atom.GetNeighbors()
        )

    def _force_ring_to_target_bonds_single(self, mol, atoms_ring, target_atoms):
        """
        Return a copy of mol where bonds between macrocycle ring atoms and
        target atoms are forced to simple single bonds.

        This does not modify macrocycle ring internal bonds.
        """
        rw_mol = Chem.RWMol(mol)

        for bond in rw_mol.GetBonds():
            begin_idx = bond.GetBeginAtomIdx()
            end_idx = bond.GetEndAtomIdx()

            begin_is_ring = begin_idx in atoms_ring
            end_is_ring = end_idx in atoms_ring
            begin_is_target = begin_idx in target_atoms
            end_is_target = end_idx in target_atoms

            is_ring_target_bond = (
                begin_is_ring and end_is_target
            ) or (
                end_is_ring and begin_is_target
            )

            if is_ring_target_bond:
                bond.SetBondType(Chem.rdchem.BondType.SINGLE)
                bond.SetIsAromatic(False)
                bond.SetStereo(Chem.rdchem.BondStereo.STEREONONE)

        new_mol = rw_mol.GetMol()
        new_mol.UpdatePropertyCache(strict=False)
        return new_mol

    def _alpha_atom_smarts(self, atom, ring_info):
        """
        Detailed SMARTS token for one alpha atom.
        """
        symbol = atom.GetSymbol()
        if atom.GetIsAromatic():
            symbol = symbol.lower()

        #deg = atom.GetDegree()
        #num_hs = atom.GetTotalNumHs()
#
        #ring_sizes = [
        #    len(ring)
        #    for ring in ring_info.AtomRings()
        #    if atom.GetIdx() in ring
        #]
        #ring_str = "".join(f"&r{size}" for size in sorted(ring_sizes))

        hyb = atom.GetHybridization()
        hyb_map = {
            Chem.HybridizationType.SP: "&^1",
            Chem.HybridizationType.SP2: "&^2",
            Chem.HybridizationType.SP3: "&^3",
            Chem.HybridizationType.SP3D: "&^4",
            Chem.HybridizationType.SP3D2: "&^5",
        }
        hyb_str = hyb_map.get(hyb, "")

        return f"[{symbol}{hyb_str}]"

    @staticmethod
    def _layer_bond_symbol(bond):
        """
        Bond token for a bond of the shared kekulized layer molecule.

        This mirrors the token RDKit's SMILES/SMARTS writer would emit on its
        own, so that passing an explicit ``bondSymbols`` list (needed to force
        the macrocycle-ring-to-alpha-atom bonds to '-') does not erase the
        macrocycle ring double/triple bond information.

        Single bonds stay implicit, exactly like the default writer.
        """
        bond_type = bond.GetBondType()

        if bond_type == Chem.BondType.DOUBLE:
            return "="
        if bond_type == Chem.BondType.TRIPLE:
            return "#"
        if bond_type == Chem.BondType.AROMATIC:
            return ":"

        return ""

    def get_macrocycle_ring_smiles(self):
        """
        Macrocycle Ring SMILES, first layer.

        This remains the reference layer.
        """
        ring_smiles = []

        for mol in tqdm(self.ring_mol_stripped):
            ring_smiles.append(
                Chem.MolToSmiles(
                    mol,
                    isomericSmiles=False
                )
            )

        return ring_smiles

    def get_macrocycle_peripheral_smiles(self):
        """
        Macrocycle Peripheral SMILES.

        Rule:
        - keep the macrocycle ring;
        - keep only single-heavy-atom peripheral substituents;
        - preserve the macrocycle ring internal single/double bond pattern
          from the shared kekulized layer molecule.
        """
        peripheral_smiles_list = []

        for i, mol in enumerate(tqdm(self.mols)):
            layer_mol, atoms_ring = self._prepare_layer_mol_and_ring(mol)

            if not atoms_ring:
                peripheral_smiles_list.append(self._fallback_ring_smiles(i))
                continue

            peripheral_atoms = set()

            for ring_atom_idx in atoms_ring:
                ring_atom = layer_mol.GetAtomWithIdx(ring_atom_idx)

                for neighbor in ring_atom.GetNeighbors():
                    ni = neighbor.GetIdx()

                    if self._is_peripheral_atom(
                        atom=neighbor,
                        ring_atom_idx=ring_atom_idx,
                        atoms_ring=atoms_ring
                    ):
                        peripheral_atoms.add(ni)

            atoms_to_use = atoms_ring | peripheral_atoms

            try:
                peripheral_smiles = Chem.MolFragmentToSmiles(
                    layer_mol,
                    atomsToUse=list(atoms_to_use),
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                )
                peripheral_smiles_list.append(peripheral_smiles)

            except Exception:
                peripheral_smiles_list.append(self._fallback_ring_smiles(i))

        return peripheral_smiles_list

    def get_macrocycle_alpha_atoms_smiles(self):
        """
        Macrocycle Alpha Atoms SMILES.

        Output contains:
        1. the macrocycle ring itself;
        2. all first heavy atoms directly attached to the macrocycle ring.

        Rules:
        - macrocycle ring internal single/double bonds are preserved from the
          shared kekulized layer molecule;
        - every macrocycle-ring-to-alpha-atom bond is forced to a simple
          single bond;
        - bonds between alpha atoms are not shown, even when those atoms are
          part of the same bridge ring on the macrocycle;
        - alpha atom chemical environment is deliberately ignored.
        """
        alpha_smiles_list = []

        for i, mol in enumerate(tqdm(self.mols)):
            layer_mol, atoms_ring = self._prepare_layer_mol_and_ring(mol)

            if not atoms_ring:
                alpha_smiles_list.append(self._fallback_ring_smiles(i))
                continue

            alpha_atoms = set()

            for ring_atom_idx in atoms_ring:
                ring_atom = layer_mol.GetAtomWithIdx(ring_atom_idx)

                for neighbor in ring_atom.GetNeighbors():
                    neighbor_idx = neighbor.GetIdx()

                    if neighbor_idx in atoms_ring:
                        continue
                    if neighbor.GetAtomicNum() == 1:
                        continue

                    # Keep every first directly attached heavy atom.
                    # This includes aromatic atoms, ketone oxygen atoms,
                    # atoms connected by multiple bonds, and atoms that belong
                    # to another ring, including fused aromatic systems.
                    alpha_atoms.add(neighbor_idx)

            atoms_to_use = atoms_ring | alpha_atoms

            try:
                alpha_mol = self._force_ring_to_target_bonds_single(
                    mol=layer_mol,
                    atoms_ring=atoms_ring,
                    target_atoms=alpha_atoms
                )

                bonds_to_use = []
                for bond in alpha_mol.GetBonds():
                    begin_idx = bond.GetBeginAtomIdx()
                    end_idx = bond.GetEndAtomIdx()

                    if begin_idx not in atoms_to_use or end_idx not in atoms_to_use:
                        continue

                    # Alpha atoms are intentionally rendered as isolated first
                    # atoms attached to the macrocycle. This avoids showing
                    # bridge-ring bonds between selected alpha atoms.
                    if begin_idx in alpha_atoms and end_idx in alpha_atoms:
                        continue

                    bonds_to_use.append(bond.GetIdx())

                alpha_smiles = Chem.MolFragmentToSmiles(
                    alpha_mol,
                    atomsToUse=list(atoms_to_use),
                    bondsToUse=bonds_to_use,
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                )

                alpha_smiles_list.append(alpha_smiles)

            except Exception:
                alpha_smiles_list.append(self._fallback_ring_smiles(i))

        return alpha_smiles_list


    def get_macrocycle_alpha_atoms_smarts(self):
        """
        Detailed SMARTS pattern for the macrocycle ring plus alpha atoms.

        The atom SMARTS tokens preserve rich atom information from the original
        molecule, but the bond framework is generated from the same kekulized
        layer molecule used by the SMILES layers.

        Rules:
        - macrocycle ring internal single/double bond pattern is consistent
          with the other layers;
        - macrocycle-ring-to-alpha-atom bonds are forced to single bonds.
        """
        smarts_list = []

        for i, mol in enumerate(tqdm(self.mols)):
            query_mol = Chem.Mol(mol)
            Chem.RemoveStereochemistry(query_mol)

            query_ri = query_mol.GetRingInfo()
            if not query_ri.AtomRings():
                smarts_list.append(self._fallback_ring_smiles(i))
                continue

            layer_mol, atoms_ring = self._prepare_layer_mol_and_ring(mol)

            if not atoms_ring:
                smarts_list.append(self._fallback_ring_smiles(i))
                continue

            alpha_atoms = set()

            for ring_atom_idx in atoms_ring:
                ring_atom = query_mol.GetAtomWithIdx(ring_atom_idx)

                for neighbor in ring_atom.GetNeighbors():
                    ni = neighbor.GetIdx()

                    if ni in atoms_ring:
                        continue
                    if neighbor.GetAtomicNum() == 1:
                        continue

                    alpha_atoms.add(ni)

            atoms_to_use = atoms_ring | alpha_atoms

            if not atoms_to_use:
                smarts_list.append(self._fallback_ring_smiles(i))
                continue

            try:
                smarts_mol = self._force_ring_to_target_bonds_single(
                    mol=layer_mol,
                    atoms_ring=atoms_ring,
                    target_atoms=alpha_atoms
                )

                custom_symbols = [""] * smarts_mol.GetNumAtoms()

                for idx in atoms_to_use:
                    atom = query_mol.GetAtomWithIdx(idx)
                    custom_symbols[idx] = self._alpha_atom_smarts(
                        atom=atom,
                        ring_info=query_ri
                    )

                bonds_to_use = []
                for bond in smarts_mol.GetBonds():
                    b_idx = bond.GetBeginAtomIdx()
                    e_idx = bond.GetEndAtomIdx()
                    if b_idx in atoms_to_use and e_idx in atoms_to_use:
                        if b_idx in alpha_atoms and e_idx in alpha_atoms:
                            continue
                        bonds_to_use.append(bond.GetIdx())

                fragment_smarts = Chem.MolFragmentToSmiles(
                    smarts_mol,
                    atomsToUse=list(atoms_to_use),
                    bondsToUse=bonds_to_use,
                    atomSymbols=custom_symbols,
                    allBondsExplicit=True,
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                )

                smarts_list.append(fragment_smarts)

            except Exception:
                smarts_list.append(self._fallback_ring_smiles(i))

        return smarts_list

    def get_macrocycle_alpha_atoms_smarts_simple(self):
        """
        Hybrid SMARTS pattern for the macrocycle ring plus alpha atoms.

        Rules:
        - macrocycle ring atoms are emitted as ordinary SMILES-like atom tokens;
        - alpha atoms are emitted as detailed SMARTS atom tokens;
        - macrocycle ring internal single/double bond pattern is consistent
          with the SMILES layers;
        - macrocycle-ring-to-alpha-atom bonds are always explicit single bonds.
        """
        smarts_list = []

        for i, mol in enumerate(tqdm(self.mols)):
            query_mol = Chem.Mol(mol)
            Chem.RemoveStereochemistry(query_mol)

            query_ri = query_mol.GetRingInfo()
            if not query_ri.AtomRings():
                smarts_list.append(self._fallback_ring_smiles(i))
                continue

            layer_mol, atoms_ring = self._prepare_layer_mol_and_ring(mol)

            if not atoms_ring:
                smarts_list.append(self._fallback_ring_smiles(i))
                continue

            alpha_atoms = set()

            for ring_atom_idx in atoms_ring:
                ring_atom = query_mol.GetAtomWithIdx(ring_atom_idx)

                for neighbor in ring_atom.GetNeighbors():
                    ni = neighbor.GetIdx()

                    if ni in atoms_ring:
                        continue
                    if neighbor.GetAtomicNum() == 1:
                        continue

                    alpha_atoms.add(ni)

            atoms_to_use = atoms_ring | alpha_atoms

            if not atoms_to_use:
                smarts_list.append(self._fallback_ring_smiles(i))
                continue

            try:
                smarts_mol = self._force_ring_to_target_bonds_single(
                    mol=layer_mol,
                    atoms_ring=atoms_ring,
                    target_atoms=alpha_atoms
                )

                atom_symbols = [""] * smarts_mol.GetNumAtoms()

                for idx in atoms_to_use:
                    if idx in alpha_atoms:
                        atom_symbols[idx] = self._alpha_atom_smarts(
                            atom=query_mol.GetAtomWithIdx(idx),
                            ring_info=query_ri
                        )
                    else:
                        # Ring atoms are kept as normal SMILES atoms from the
                        # shared kekulized layer molecule.
                        atom = smarts_mol.GetAtomWithIdx(idx)
                        atom_symbols[idx] = atom.GetSymbol()

                # ``bondSymbols`` replaces RDKit's own bond tokens instead of
                # only overriding the ones that are set, so every bond needs
                # its regular token here. Otherwise the empty default would
                # silently drop the macrocycle ring double bonds (they would be
                # written as nothing instead of "=").
                bond_symbols = [""] * smarts_mol.GetNumBonds()

                for bond in smarts_mol.GetBonds():
                    begin = bond.GetBeginAtomIdx()
                    end = bond.GetEndAtomIdx()

                    bond_symbols[bond.GetIdx()] = self._layer_bond_symbol(bond)

                    if begin not in atoms_to_use or end not in atoms_to_use:
                        continue

                    begin_is_ring = begin in atoms_ring
                    end_is_ring = end in atoms_ring
                    begin_is_alpha = begin in alpha_atoms
                    end_is_alpha = end in alpha_atoms

                    is_ring_alpha_bond = (
                        begin_is_ring and end_is_alpha
                    ) or (
                        end_is_ring and begin_is_alpha
                    )

                    if is_ring_alpha_bond:
                        # Alpha bond is always shown as a simple single bond.
                        bond_symbols[bond.GetIdx()] = "-"

                bonds_to_use = []
                for bond in smarts_mol.GetBonds():
                    b_idx = bond.GetBeginAtomIdx()
                    e_idx = bond.GetEndAtomIdx()
                    if b_idx in atoms_to_use and e_idx in atoms_to_use:
                        if b_idx in alpha_atoms and e_idx in alpha_atoms:
                            continue
                        bonds_to_use.append(bond.GetIdx())

                hybrid_smarts = Chem.MolFragmentToSmiles(
                    smarts_mol,
                    atomsToUse=list(atoms_to_use),
                    bondsToUse=bonds_to_use,
                    atomSymbols=atom_symbols,
                    bondSymbols=bond_symbols,
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                    allBondsExplicit=False,
                )

                smarts_list.append(hybrid_smarts)

            except Exception:
                smarts_list.append(self._fallback_ring_smiles(i))

        return smarts_list

    def get_macrocycle_substituent_smiles(self):
        """
        Macrocycle Substituent SMILES without stereochemistry.

        Rule:
        - keep the macrocycle ring;
        - define peripheral atoms using the same rule as
          get_macrocycle_peripheral_smiles();
        - any non-ring heavy-atom substituent attached to the macrocycle ring
          that is not peripheral is counted as substituent;
        - preserve the macrocycle ring internal single/double bond pattern
          from the shared kekulized layer molecule.
        """
        substituent_smiles_list = []

        for i, mol in enumerate(tqdm(self.mols)):
            layer_mol, atoms_ring = self._prepare_layer_mol_and_ring(mol)

            if not atoms_ring:
                substituent_smiles_list.append(self._fallback_ring_smiles(i))
                continue

            peripheral_atoms = set()
            substituent_start_atoms = set()

            for ring_atom_idx in atoms_ring:
                ring_atom = layer_mol.GetAtomWithIdx(ring_atom_idx)

                for neighbor in ring_atom.GetNeighbors():
                    ni = neighbor.GetIdx()

                    if ni in atoms_ring:
                        continue
                    if neighbor.GetAtomicNum() == 1:
                        continue

                    if self._is_peripheral_atom(
                        atom=neighbor,
                        ring_atom_idx=ring_atom_idx,
                        atoms_ring=atoms_ring
                    ):
                        peripheral_atoms.add(ni)
                    else:
                        substituent_start_atoms.add(ni)

            def collect_substituent_component(start_idx):
                """
                Collect all heavy atoms outside the macrocycle ring,
                excluding peripheral atoms.
                """
                component = set()
                stack = [start_idx]

                while stack:
                    atom_idx = stack.pop()

                    if atom_idx in component:
                        continue
                    if atom_idx in atoms_ring:
                        continue
                    if atom_idx in peripheral_atoms:
                        continue

                    atom = layer_mol.GetAtomWithIdx(atom_idx)

                    if atom.GetAtomicNum() == 1:
                        continue

                    component.add(atom_idx)

                    for nb in atom.GetNeighbors():
                        nb_idx = nb.GetIdx()

                        if nb_idx in atoms_ring:
                            continue
                        if nb_idx in peripheral_atoms:
                            continue
                        if nb.GetAtomicNum() == 1:
                            continue

                        stack.append(nb_idx)

                return component

            substituent_atoms = set()

            for start_idx in substituent_start_atoms:
                substituent_atoms.update(
                    collect_substituent_component(start_idx)
                )

            atoms_to_use = atoms_ring | substituent_atoms

            try:
                substituent_smiles = Chem.MolFragmentToSmiles(
                    layer_mol,
                    atomsToUse=list(atoms_to_use),
                    isomericSmiles=False,
                    kekuleSmiles=True,
                    canonical=True,
                )

                substituent_smiles_list.append(substituent_smiles)

            except Exception:
                substituent_smiles_list.append(self._fallback_ring_smiles(i))

        return substituent_smiles_list
    
    # ======================================================================
    #                          Attached Groups
    # ======================================================================
#
#    def get_attached_groups(self):
#        """
#        Attached Groups: One SMILES per molecule.
#        Output contains the macrocycle ring and ALL correctly identified AGs.
#        """
#        out = []
#        for mol in tqdm(self.mols):
#            # Step 1: Remove stereochemistry to ensure a flat structure
#            temp_mol = Chem.Mol(mol)
#            Chem.RemoveStereochemistry(temp_mol)
#            
#            # Step 2: Extract macrocycle atoms
#            try:
#                _, mac_atoms = _get_macrocycle_ring_mol_2(temp_mol)
#            except Exception:
#                out.append("")
#                continue
#            
#            if not mac_atoms:
#                out.append("")
#                continue
#                
#            mac_set = set(mac_atoms)
#            
#            # Step 3: Find all alpha atoms (heavy atoms bonded to macrocycle, not in it)
#            alpha_atoms = set()
#            for m_idx in mac_atoms:
#                for nb in temp_mol.GetAtomWithIdx(m_idx).GetNeighbors():
#                    ni = nb.GetIdx()
#                    if ni in mac_set or nb.GetAtomicNum() == 1:
#                        continue
#                    alpha_atoms.add(ni)
#
#            # Step 4: Aggregate all valid AG atoms
#            total_atoms_to_use = set(mac_set)
#            for alpha_idx in sorted(alpha_atoms):
#                ag = self._compute_ag_atoms(temp_mol, alpha_idx, mac_set)
#                if ag:
#                    total_atoms_to_use |= set(ag)
#            
#            # Step 5: Convert the combined fragment to SMILES
#            try:
#                combined_smiles = Chem.MolFragmentToSmiles(
#                    temp_mol,
#                    atomsToUse=list(total_atoms_to_use),
#                    canonical=True,
#                    isomericSmiles=False
#                )
#                out.append(combined_smiles)
#            except Exception:
#                out.append("")
#                
#        return out
#
#    @staticmethod
#    def _compute_ag_atoms(mol, alpha_idx, mac_set):
#        """
#        Calculates atoms for an Attached Group starting from alpha_idx.
#        Implements Rules 1-4.
#        """
#        alpha = mol.GetAtomWithIdx(alpha_idx)
#        
#        # Rule 3: alpha is part of a ring system
#        if alpha.IsInRing():
#            return OnionAnalyzer._ring_system_atoms(mol, alpha_idx, mac_set)
#
#        # Rule 1 / 2 / 4: Build alpha's Unit
#        unit = OnionAnalyzer._build_unit(mol, alpha_idx, mac_set)
#        
#        # Find external heavy-atom neighbours of the Unit (excluding macrocycle)
#        external = set()
#        for u in unit:
#            for nb in mol.GetAtomWithIdx(u).GetNeighbors():
#                ni = nb.GetIdx()
#                if ni in unit or ni in mac_set or nb.GetAtomicNum() == 1:
#                    continue
#                external.add(ni)
#
#        # Rule 1(iii) - Check for non-ring heteroatoms
#        # If any external atom is a non-ring heteroatom, AG is only the Unit.
#        ring_ext = {i for i in external if mol.GetAtomWithIdx(i).IsInRing()}
#        non_ring_ext = external - ring_ext
#        
#        # Checking Rule 1(iii): any non-ring heteroatom in external?
#        has_non_ring_heteroatom = any(
#            mol.GetAtomWithIdx(i).GetAtomicNum() not in (1, 6) 
#            for i in non_ring_ext
#        )
#        
#        if has_non_ring_heteroatom:
#            return set(unit)
#
#        # Rule 1(ii): only connected to rings
#        if ring_ext and not non_ring_ext:
#            ag = set(unit)
#            for ri in ring_ext:
#                ag |= OnionAnalyzer._ring_system_atoms(mol, ri, mac_set)
#            return ag
#        
#        # Rule 1(i): connected to non-ring carbon, or nothing (terminal)
#        return set(unit)
#
#    @staticmethod
#    def _build_unit(mol, start_idx, mac_set):
#        """Build Unit for a non-ring starting atom via Rule A and Rule B."""
#        unit = {start_idx}
#        frontier = {start_idx}
#        while frontier:
#            new_f = set()
#            for idx in frontier:
#                a = mol.GetAtomWithIdx(idx)
#                for bond in a.GetBonds():
#                    if bond.IsInRing(): continue
#                    oi = bond.GetOtherAtomIdx(idx)
#                    if oi in unit or oi in mac_set: continue
#                    o = mol.GetAtomWithIdx(oi)
#                    if o.GetAtomicNum() == 1: continue
#                    bt = bond.GetBondType()
#                    
#                    # Rule A: double/triple bonds
#                    if bt in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
#                        unit.add(oi)
#                        new_f.add(oi)
#                        continue
#                    # Rule B: heteroatom <-> sp3 carbon single bond
#                    if bt == Chem.BondType.SINGLE:
#                        a_het = a.GetAtomicNum() not in (1, 6)
#                        o_het = o.GetAtomicNum() not in (1, 6)
#                        a_sp3c = (a.GetAtomicNum() == 6 and
#                                  a.GetHybridization() == Chem.HybridizationType.SP3 and
#                                  not a.IsInRing())
#                        o_sp3c = (o.GetAtomicNum() == 6 and
#                                  o.GetHybridization() == Chem.HybridizationType.SP3 and
#                                  not o.IsInRing())
#                        if (a_het and o_sp3c) or (a_sp3c and o_het):
#                            unit.add(oi)
#                            new_f.add(oi)
#            frontier = new_f
#        return unit
#
#    @staticmethod
#    def _ring_system_atoms(mol, start_idx, mac_set):
#        """Extract connected ring system atoms."""
#        ri = mol.GetRingInfo()
#        rings = [set(r) for r in ri.AtomRings()]
#        pool = [r for r in rings if r != mac_set]
#        seeds = [r for r in pool if start_idx in r]
#        if not seeds: return {start_idx}
#        atoms, visited = set(), set()
#        queue = list(seeds)
#        while queue:
#            r = queue.pop(0)
#            key = tuple(sorted(r))
#            if key in visited: continue
#            visited.add(key)
#            atoms |= r
#            for other in pool:
#                ok = tuple(sorted(other))
#                if ok in visited: continue
#                if (r & other) - mac_set:
#                    queue.append(other)
#        atoms -= mac_set
#        return atoms
#    
#    def get_macrocycle_ring_smiles_nonstripped(self):
#        """
#        Macrocycle Ring SMILES (Non-stripped)
#        
#        Extract the non-stripped macrocycle ring SMILES for each molecule.
#        """
#        ring_smiles_nonstripped = []
#        for mol in tqdm(self.ring_mol):
#            macrocycle_ring_smiles_nonstripped = Chem.MolToSmiles(mol)
#            ring_smiles_nonstripped.append(macrocycle_ring_smiles_nonstripped)
#        return ring_smiles_nonstripped
#    
#    def get_murcko_scaffold_smiles(self):
#        """
#        Murcko Scaffold SMILES
#        
#        Get Murcko scaffold SMILES for each molecule.
#        The Murcko scaffold is the core structure obtained by removing
#        side chains while retaining all ring systems and linkers.
#        """
#        murcko_scaffold_smiles = []
#        for mol in tqdm(self.mols):
#            # Skip invalid molecules
#            if mol is None:
#                murcko_scaffold_smiles.append(None)
#                continue
#            # Get scaffold directly from RDKit
#            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
#            scaffold_smiles = Chem.MolToSmiles(scaffold)
#            murcko_scaffold_smiles.append(scaffold_smiles)
#        return murcko_scaffold_smiles
#
#    def get_generic_murcko_scaffold_smiles(self):
#        """
#        Generic Murcko Scaffold SMILES
#        
#        Get generic Murcko scaffold SMILES for each molecule.
#        The generic scaffold replaces all atoms with carbon and all
#        bonds with single bonds, representing only the topological skeleton.
#        """
#        generic_murcko_scaffold_smiles = []
#        for mol in tqdm(self.mols):
#            # Skip invalid molecules
#            if mol is None:
#                generic_murcko_scaffold_smiles.append(None)
#                continue
#            # Get scaffold and make it generic
#            scaffold = MurckoScaffold.GetScaffoldForMol(mol)
#            generic_scaffold = MurckoScaffold.MakeScaffoldGeneric(scaffold)
#            generic_scaffold_smiles = Chem.MolToSmiles(generic_scaffold)
#            generic_murcko_scaffold_smiles.append(generic_scaffold_smiles)
#        return generic_murcko_scaffold_smiles
    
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
        alpha_atoms_smiles = self.get_macrocycle_alpha_atoms_smiles()
        alpha_atoms_smarts = self.get_macrocycle_alpha_atoms_smarts()
        alpha_atoms_smarts_simple = self.get_macrocycle_alpha_atoms_smarts_simple()
        substituent_smiles = self.get_macrocycle_substituent_smiles()
        
        onion_df = pd.DataFrame({
            'SMILES': self.smiles,
            'Macrocycle_Ring_SMILES': ring_smiles,
            'Macrocycle_Peripheral_SMILES': peripheral_smiles,
            'Macrocycle_Substituent_SMILES': substituent_smiles,
            'Macrocycle_Alpha_Atoms_SMILES': alpha_atoms_smiles,
            'Macrocycle_Alpha_Atoms_SMARTS': alpha_atoms_smarts,
            'Macrocycle_Alpha_Atoms_SMARTS_Simple': alpha_atoms_smarts_simple,
        })
        
        return onion_df
