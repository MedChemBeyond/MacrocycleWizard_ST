"""
GroupI.py - Module for calculating Group I molecular descriptors
Contains descriptors related to acid/base properties of molecules
"""

from rdkit import Chem
import pandas as pd
import numpy as np
from .MolGpKa.src import predict_pka  # Assuming this module is available in your environment
import warnings
warnings.filterwarnings('ignore')

class GroupI:
    def __init__(self, smiles_list):
        """Initialize with a list of SMILES strings"""
        self.smiles = smiles_list
        self.mols = [Chem.MolFromSmiles(smi) for smi in self.smiles]
        
    def get_I01_acid_count(self):
        """Calculate number of acidic centers for each molecule"""
        results = []
        for i, (smiles, mol) in enumerate(zip(self.smiles, self.mols)):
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
        for i, (smiles, mol) in enumerate(zip(self.smiles, self.mols)):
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
        for i, (smiles, mol) in enumerate(zip(self.smiles, self.mols)):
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
        for i, (smiles, mol) in enumerate(zip(self.smiles, self.mols)):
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
            print(f"Error in predict: {predict_error}")
            if "Uncharger.uncharge" in str(predict_error):
                try:
                    return predict_pka.predict(mol, uncharged=False)
                except Exception as fallback_error:
                    print(f"Error in fallback: {fallback_error}")
                    raise fallback_error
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
        
    def calculate_all_group_i(self):
        """Calculate all Group I descriptors and return as a DataFrame"""
        results = pd.DataFrame({
            "I01_acid_count": self.get_I01_acid_count(),
            "I02_base_count": self.get_I02_base_count(),
            "I03_most_acidic": self.get_I03_most_acidic(),
            "I04_most_basic": self.get_I04_most_basic()
        })
        return results
    
    
if __name__ == "__main__":
    # Selected test molecules from the provided CSV file
    test_molecules = [
        # Anidulafungin
        "CCCCCOc1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)C(=O)N[C@H]1C[C@@H](O)[C@@H](O)NC(=O)[C@@H]2[C@@H](O)[C@@H](C)CN2C(=O)[C@@H](NC(=O)[C@@H](NC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](NC1=O)[C@@H](C)O)[C@H](O)[C@@H](O)c1ccc(O)cc1)[C@@H](C)O",
        # Argipressin
        "N[C@H]1CSSC[C@H](NC(=O)[C@H](CC(N)=O)NC(=O)[C@H](CCC(N)=O)NC(=O)[C@H](Cc2ccccc2)NC(=O)[C@H](Cc2ccc(O)cc2)NC1=O)C(=O)N1CCC[C@H]1C(=O)N[C@@H](CCCN=C(N)N)C(=O)NCC(N)=O",
        # Bacitracin
        "CCC(C)C(N)C1=NC(CS1)C(=O)NC(CC(C)C)C(=O)NC(CCC(O)=O)C(=O)NC(C(C)CC)C(=O)NC1CCCCNC(=O)C(CC(N)=O)NC(=O)C(CC(O)=O)NC(=O)C(Cc2cnc[nH]2)NC(=O)C(Cc2ccccc2)NC(=O)C(NC(=O)C(CCCN)NC1=O)C(C)CC",
        # Bremelanotide
        "CCCC[C@H](NC(C)=O)C(=O)N[C@H]1CC(=O)NCCCC[C@H](NC(=O)[C@H](Cc2c[nH]c3ccccc23)NC(=O)[C@H](CCCN=C(N)N)NC(=O)[C@@H](Cc2ccccc2)NC(=O)[C@H](Cc2cnc[nH]2)NC1=O)C(O)=O",
        # Vancomycin
        "CN[C@H](CC(C)C)C(=O)N[C@@H]1[C@H](O)c2ccc(Oc3cc4cc(Oc5ccc(cc5Cl)[C@@H](O)[C@@H]5NC(=O)[C@H](NC(=O)[C@@H]4NC(=O)[C@H](CC(N)=O)NC1=O)c1ccc(O)c(c1)-c1c(O)cc(O)cc1[C@H](NC5=O)C(O)=O)c3O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O[C@H]1C[C@](C)(N)[C@H](O)[C@H](C)O1)c(Cl)c2"
    ]
    
    # Create an instance of GroupI with the test molecules
    group_i_calculator = GroupI(test_molecules)
    
    # Test validity status for each molecule
    validity_status = group_i_calculator.get_validity_status()
    
    # Print molecule names and validity status
    molecule_names = ["Anidulafungin", "Argipressin", "Bacitracin", "Bremelanotide", "Vancomycin"]
    print("Molecule Validity Status:")
    for name, status in zip(molecule_names, validity_status):
        print(f"{name}: {'Valid' if status else 'Invalid'}")
    print()
    
    # Calculate and display all Group I descriptors
    results = group_i_calculator.calculate_all_group_i()
    
    # Add molecule names as index
    results.index = molecule_names
    
    print("Group I Molecular Descriptors:")
    print(results)
    
    # Print individual descriptor results
    print("\nAcidic Centers Count:")
    for name, count in zip(molecule_names, group_i_calculator.get_I01_acid_count()):
        print(f"{name}: {count}")
    
    print("\nBasic Centers Count:")
    for name, count in zip(molecule_names, group_i_calculator.get_I02_base_count()):
        print(f"{name}: {count}")
    
    print("\nMost Acidic pKa:")
    for name, pka in zip(molecule_names, group_i_calculator.get_I03_most_acidic()):
        print(f"{name}: {pka}")
    
    print("\nMost Basic pKa:")
    for name, pka in zip(molecule_names, group_i_calculator.get_I04_most_basic()):
        print(f"{name}: {pka}")