# MacrocycleWizard/CreateFig/CreateFig.py

import os
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from tqdm import tqdm
from molvs import standardize_smiles

from ..base import MacrocycleCalculator

# Enable CoordGen as the preferred 2D coordinate generator
rdDepictor.SetPreferCoordGen(True)


class MoleculeVisualizer(MacrocycleCalculator):
    """
    MoleculeVisualizer: Generate visual representations of macrocyclic molecules
    
    This class provides methods to create PNG and SVG images with optional
    macrocycle ring highlighting.
    """
    
    def _standardise(self, smiles):
        """Standardize a SMILES string"""
        try:
            return standardize_smiles(smiles)
        except:
            return smiles
    
    def _create_directory(self, path):
        """Create a directory if it doesn't exist"""
        try:
            if not os.path.exists(path):
                os.makedirs(path)
            return True
        except OSError as e:
            print(f"Error creating directory {path}: {e}")
            return False
    
    def _get_macrocycle_atoms(self, mol):
        """
        Get the atom indices that belong to the macrocycle ring
        
        Parameters:
        -----------
        mol : rdkit.Chem.Mol
            The molecule object
            
        Returns:
        --------
        list : List of atom indices in the macrocycle
        """
        if mol is None:
            return []
        
        try:
            ri = mol.GetRingInfo()
            if not ri.AtomRings():
                return []
            
            # Get the largest ring (macrocycle)
            largest_ring = max(ri.AtomRings(), key=len)
            return list(largest_ring)
        except:
            return []
    
    def _get_macrocycle_bonds(self, mol, ring_atoms):
        """
        Get the bond indices that belong to the macrocycle ring
        
        Parameters:
        -----------
        mol : rdkit.Chem.Mol
            The molecule object
        ring_atoms : list
            List of atom indices in the ring
            
        Returns:
        --------
        list : List of bond indices in the macrocycle
        """
        if not ring_atoms:
            return []
        
        ring_atoms_set = set(ring_atoms)
        ring_bonds = []
        
        for bond in mol.GetBonds():
            begin_idx = bond.GetBeginAtomIdx()
            end_idx = bond.GetEndAtomIdx()
            
            # If both atoms are in the ring, the bond is part of the ring
            if begin_idx in ring_atoms_set and end_idx in ring_atoms_set:
                ring_bonds.append(bond.GetIdx())
        
        return ring_bonds
    
    def generate_png(self, mol_ids=None, output_dir=None, highlight_ring=False, 
                     img_size=(600, 600), legend_font_size=24):
        """
        Generate PNG images for all molecules
        
        Parameters:
        -----------
        mol_ids : list, optional
            List of molecule IDs/names. If None, auto-generated as "Molecule_0", "Molecule_1", etc.
        output_dir : str, optional
            Output directory path. If None, uses "./Overall_images"
        highlight_ring : bool, optional
            Whether to highlight the macrocycle ring (default: False)
        img_size : tuple, optional
            Image size as (width, height) in pixels (default: (600, 600))
        legend_font_size : int, optional
            Font size for molecule legend (default: 24)
        
        Returns:
        --------
        None
        """
        # Set default output directory
        if output_dir is None:
            output_dir = os.path.join(os.getcwd(), "Overall_images")
        
        # Create directory
        if not self._create_directory(output_dir):
            print("Failed to create output directory. Exiting.")
            return
        
        # Generate default IDs if none provided
        if mol_ids is None:
            mol_ids = [f"Molecule_{i}" for i in range(len(self.smiles))]
        
        # Ensure mol_ids has same length as smiles_list
        if len(mol_ids) != len(self.smiles):
            print("Error: Length of mol_ids must match length of smiles_list.")
            return
        
        # Standardize SMILES and create unique molecules dictionary
        unique_mols = {}
        for i, smiles in enumerate(self.smiles):
            std_smiles = self._standardise(smiles)
            if std_smiles and std_smiles not in unique_mols:
                unique_mols[std_smiles] = mol_ids[i]
        
        # Process molecules
        print(f"Generating PNG images for {len(unique_mols)} unique molecules...")
        for smiles, mol_id in tqdm(unique_mols.items(), total=len(unique_mols)):
            if not smiles:
                print(f"Empty SMILES string for {mol_id}")
                continue
            
            try:
                mol = Chem.MolFromSmiles(smiles)
                if mol is None:
                    print(f"Failed to parse SMILES for {mol_id}: {smiles}")
                    continue
                
                # Create PNG
                try:
                    drawer = rdMolDraw2D.MolDraw2DCairo(img_size[0], img_size[1])
                    drawer.drawOptions().clearBackground = False
                    drawer.drawOptions().addStereoAnnotation = False
                    drawer.drawOptions().legendFontSize = legend_font_size
                    
                    # Highlight macrocycle ring if requested
                    if highlight_ring:
                        ring_atoms = self._get_macrocycle_atoms(mol)
                        ring_bonds = self._get_macrocycle_bonds(mol, ring_atoms)
                        
                        # Set highlight colors (light blue for atoms, blue for bonds)
                        atom_colors = {atom_idx: (1.0, 0.8, 0.8) for atom_idx in ring_atoms}
                        bond_colors = {bond_idx: (1.0, 0.3, 0.3) for bond_idx in ring_bonds}
                        
                        
                        drawer.DrawMolecule(
                            mol, 
                            legend=str(mol_id),
                            highlightAtoms=ring_atoms,
                            highlightBonds=ring_bonds,
                            highlightAtomColors=atom_colors,
                            highlightBondColors=bond_colors
                        )
                    else:
                        drawer.DrawMolecule(mol, legend=str(mol_id))
                    
                    drawer.FinishDrawing()
                    img_data = drawer.GetDrawingText()
                    png_path = os.path.join(output_dir, f"{mol_id}.png")
                    
                    with open(png_path, 'wb') as f:
                        f.write(img_data)
                        
                except Exception as e:
                    print(f"Error creating PNG for molecule {mol_id}: {e}")
                    
            except Exception as e:
                print(f"Error processing molecule {mol_id}: {e}")
        
        print(f"Processing completed. PNG images saved to: {output_dir}")
    
    def generate_svg(self, mol_ids=None, output_dir=None, highlight_ring=False,
                     img_size=(600, 600), legend_font_size=24):
        """
        Generate SVG images for all molecules
        
        Parameters:
        -----------
        mol_ids : list, optional
            List of molecule IDs/names. If None, auto-generated as "Molecule_0", "Molecule_1", etc.
        output_dir : str, optional
            Output directory path. If None, uses "./Overall_images"
        highlight_ring : bool, optional
            Whether to highlight the macrocycle ring (default: False)
        img_size : tuple, optional
            Image size as (width, height) in pixels (default: (600, 600))
        legend_font_size : int, optional
            Font size for molecule legend (default: 24)
        
        Returns:
        --------
        None
        """
        # Set default output directory
        if output_dir is None:
            output_dir = os.path.join(os.getcwd(), "Overall_images")
        
        # Create directory
        if not self._create_directory(output_dir):
            print("Failed to create output directory. Exiting.")
            return
        
        # Generate default IDs if none provided
        if mol_ids is None:
            mol_ids = [f"Molecule_{i}" for i in range(len(self.smiles))]
        
        # Ensure mol_ids has same length as smiles_list
        if len(mol_ids) != len(self.smiles):
            print("Error: Length of mol_ids must match length of smiles_list.")
            return
        
        # Standardize SMILES and create unique molecules dictionary
        unique_mols = {}
        for i, smiles in enumerate(self.smiles):
            std_smiles = self._standardise(smiles)
            if std_smiles and std_smiles not in unique_mols:
                unique_mols[std_smiles] = mol_ids[i]
        
        # Process molecules
        print(f"Generating SVG images for {len(unique_mols)} unique molecules...")
        for smiles, mol_id in tqdm(unique_mols.items(), total=len(unique_mols)):
            if not smiles:
                print(f"Empty SMILES string for {mol_id}")
                continue
            
            try:
                mol = Chem.MolFromSmiles(smiles)
                if mol is None:
                    print(f"Failed to parse SMILES for {mol_id}: {smiles}")
                    continue
                
                # Create SVG
                try:
                    drawer = rdMolDraw2D.MolDraw2DSVG(img_size[0], img_size[1])
                    drawer.drawOptions().clearBackground = False
                    drawer.drawOptions().addStereoAnnotation = False
                    drawer.drawOptions().legendFontSize = legend_font_size
                    
                    # Highlight macrocycle ring if requested
                    if highlight_ring:
                        ring_atoms = self._get_macrocycle_atoms(mol)
                        ring_bonds = self._get_macrocycle_bonds(mol, ring_atoms)
                        
                        atom_colors = {atom_idx: (1.0, 0.8, 0.8) for atom_idx in ring_atoms}
                        bond_colors = {bond_idx: (1.0, 0.3, 0.3) for bond_idx in ring_bonds}
                        
                        drawer.DrawMolecule(
                            mol,
                            legend=str(mol_id),
                            highlightAtoms=ring_atoms,
                            highlightBonds=ring_bonds,
                            highlightAtomColors=atom_colors,
                            highlightBondColors=bond_colors
                        )
                    else:
                        drawer.DrawMolecule(mol, legend=str(mol_id))
                    
                    drawer.FinishDrawing()
                    svg_data = drawer.GetDrawingText()
                    svg_path = os.path.join(output_dir, f"{mol_id}.svg")
                    
                    with open(svg_path, 'w') as f:
                        f.write(svg_data)
                        
                except Exception as e:
                    print(f"Error creating SVG for molecule {mol_id}: {e}")
                    
            except Exception as e:
                print(f"Error processing molecule {mol_id}: {e}")
        
        print(f"Processing completed. SVG images saved to: {output_dir}")
    
    def generate_both(self, mol_ids=None, output_dir=None, highlight_ring=False,
                      img_size=(600, 600), legend_font_size=24):
        """
        Generate both PNG and SVG images for all molecules
        
        Parameters:
        -----------
        mol_ids : list, optional
            List of molecule IDs/names. If None, auto-generated as "Molecule_0", "Molecule_1", etc.
        output_dir : str, optional
            Output directory path. If None, uses "./Overall_images"
        highlight_ring : bool, optional
            Whether to highlight the macrocycle ring (default: False)
        img_size : tuple, optional
            Image size as (width, height) in pixels (default: (600, 600))
        legend_font_size : int, optional
            Font size for molecule legend (default: 24)
        
        Returns:
        --------
        None
        """
        print("=" * 60)
        print("Generating PNG images...")
        print("=" * 60)
        self.generate_png(mol_ids, output_dir, highlight_ring, img_size, legend_font_size)
        
        print("\n" + "=" * 60)
        print("Generating SVG images...")
        print("=" * 60)
        self.generate_svg(mol_ids, output_dir, highlight_ring, img_size, legend_font_size)
        
        print("\n" + "=" * 60)
        print("All images generated successfully!")
        print("=" * 60)