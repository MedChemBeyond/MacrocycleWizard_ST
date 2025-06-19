"""
CreatePNG module: Convert molecule SMILES to PNG/SVG images
Allows users to generate visual representations of molecular structures
"""
import os
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from tqdm import tqdm
from molvs import standardize_smiles
from PIL import Image

# Enable CoordGen as the preferred 2D coordinate generator
rdDepictor.SetPreferCoordGen(True)

def standardise(smiles):
    return standardize_smiles(smiles)

def create_directory(path):
    try:
        if not os.path.exists(path):
            os.makedirs(path)
        return True
    except OSError as e:
        print(f"Error creating directory {path}: {e}")
        return False

def process_molecules(smiles_list, mol_ids=None, output_dir=None, output_format="png"):
    """
    Process molecules and generate images in PNG or SVG format
    
    Args:
        smiles_list: List of SMILES strings
        mol_ids: List of molecule IDs (optional)
        output_dir: Output directory path (optional)
        output_format: Output format - "png" or "svg" (default: "png")
    """
    # Validate output format
    if output_format.lower() not in ["png", "svg"]:
        print("Error: output_format must be 'png' or 'svg'")
        return
    
    output_format = output_format.lower()
    
    # If no output directory provided, use default
    if output_dir is None:
        output_dir = os.path.join(os.getcwd(), f"Overall_images_{output_format}")
    
    # Create directory
    if not create_directory(output_dir):
        print("Failed to create output directory. Exiting.")
        return
    
    # Generate default IDs if none provided
    if mol_ids is None:
        mol_ids = [f"Molecule_{i}" for i in range(len(smiles_list))]
    
    # Ensure mol_ids has same length as smiles_list
    if len(mol_ids) != len(smiles_list):
        print("Error: Length of mol_ids must match length of smiles_list.")
        return
    
    # Standardize SMILES
    standardized_smiles = []
    for smiles in smiles_list:
        try:
            std_smiles = standardise(smiles)
            standardized_smiles.append(std_smiles)
        except Exception as e:
            print(f"Error standardizing SMILES {smiles}: {e}")
            standardized_smiles.append(None)
    
    # Create a list of unique (standardized_smiles, mol_id) tuples
    # This preserves the first occurrence of each standardized SMILES
    unique_mols = {}
    for i, std_smiles in enumerate(standardized_smiles):
        if std_smiles and std_smiles not in unique_mols:
            unique_mols[std_smiles] = mol_ids[i]
    
    # Process molecules
    for smiles, mol_id in tqdm(unique_mols.items(), total=len(unique_mols)):
        if not smiles:
            print(f"Empty SMILES string for {mol_id}")
            continue
        
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                print(f"Failed to parse SMILES for {mol_id}: {smiles}")
                continue
            
            # Create and save image based on format
            try:
                if output_format == "png":
                    # Create PNG
                    drawer = rdMolDraw2D.MolDraw2DCairo(600, 600)
                    drawer.drawOptions().clearBackground = False
                    drawer.drawOptions().addStereoAnnotation = False
                    drawer.drawOptions().legendFontSize = 24
                    # Add Molecular Names
                    drawer.DrawMolecule(mol, legend=str(mol_id))
                    drawer.FinishDrawing()
                    img_data = drawer.GetDrawingText()
                    file_path = os.path.join(output_dir, f"{mol_id}.png")
                    with open(file_path, 'wb') as f:
                        f.write(img_data)
                else:  # SVG format
                    # Create SVG
                    drawer = rdMolDraw2D.MolDraw2DSVG(600, 600)
                    drawer.drawOptions().clearBackground = False
                    drawer.drawOptions().addStereoAnnotation = False
                    drawer.drawOptions().legendFontSize = 24
                    # Add Molecular Names
                    drawer.DrawMolecule(mol, legend=str(mol_id))
                    drawer.FinishDrawing()
                    svg_data = drawer.GetDrawingText()
                    file_path = os.path.join(output_dir, f"{mol_id}.svg")
                    with open(file_path, 'w') as f:
                        f.write(svg_data)
                        
            except Exception as e:
                print(f"Error creating {output_format.upper()} for molecule {mol_id}: {e}")
        except Exception as e:
            print(f"Error processing molecule {mol_id}: {e}")
    
    print(f"Processing completed. Images saved to: {output_dir}")