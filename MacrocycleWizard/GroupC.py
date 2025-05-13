# Group C: Other MolD for the overall macrocycle 

from tqdm import tqdm
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdmolops, Descriptors, rdMolDescriptors
from PyBioMed.PyMolecule import molproperty

from .base import MacrocycleCalculator

class GroupC(MacrocycleCalculator):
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
    
    def get_C16_Hydrophilic_index(self):
        C16_Hydrophilic_index = []
        for mol in tqdm(self.mols):
            hy = molproperty.CalculateHydrophilicityFactor(mol)
            C16_Hydrophilic_index.append(hy)
        return C16_Hydrophilic_index
    
    def calculate_all_group_c(self):
        """Calculate all Group C descriptors and return as a DataFrame"""
        print("Calculating Group C descriptors...")
        results = pd.DataFrame({
            "C01_heavy_atom_count": self.get_C01_heavy_atom_count(),
            "C02_C_count": self.get_C02_Num_Carbon_Atoms(),
            "C03_N_count": self.get_C03_Num_Nitrogen_Atoms(),
            "C04_O_count": self.get_C04_Num_Oxygen_Atoms(),
            "C05_S_count": self.get_C05_Num_Sulfur_Atoms(),
            "C06_P_count": self.get_C06_Num_Phosphorus_Atoms(),
            "C07_ring_count": self.get_C07_num_of_rings(),
            "C08_aromatic_ring_count": self.get_C08_num_of_aromatic_rings(),
            "C09_charged_atom_count": self.get_C09_Num_Charged_Atoms(),
            "C10_net_charge": self.get_C10_Net_Charge(),
            "C11_fraction_sp3_carbons": self.get_C11_fraction_sp3_carbons(),
            "C12_Ratio_Total_N_to_Os": self.get_C12_Ratio_Total_N_to_O(),
            "C13_Chiral_Centers_Normalised": self.get_C13_Chiral_Centers_Normalised(),
            "C14_Heteroatoms_Normalised": self.get_C14_Heteroatoms_Normalised(),
            "C15_Degree_of_Unsaturation": self.get_C15_Degree_of_Unsaturation(),
            "C16_Hydrophilic_index": self.get_C16_Hydrophilic_index()
        })
        print("Group C calculations complete!")
        return results