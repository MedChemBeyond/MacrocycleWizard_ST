# Group F：Count the functional Group related information
from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
import pandas as pd
from .base import MacrocycleCalculator

class GroupF(MacrocycleCalculator):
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
    
    def calculate_all_group_f(self):
        print("Calculating Group F descriptors...")
        results = pd.DataFrame({
            "F01_Num_Carbonyls": self.get_F01_Num_Carbonyls(),
            "F02_Num_Carboxylates": self.get_F02_Num_Carboxylates(),
            "F03_Num_Alcohols": self.get_F03_Num_Alcohols(),
            "F04_Num_Phenols": self.get_F04_Num_Phenols(),
            "F05_Num_NH2": self.get_F05_Num_NH2(),
            "F06_Num_NO2": self.get_F06_Num_NO2(),
            "F07_Num_CN": self.get_F07_Num_CN(),
            "F08_Cyclopropyl": self.get_F08_Cyclopropyl(),
            "F09_Sulfonyl_Count": self.get_F09_Sulfonyl_Count(),
            "F10_Pyranose_Count": self.get_F10_Pyranose_Count(),
            "F11_PAINS_Count": self.get_F11_PAINS_Count(),
            "F12_Brenk_Count": self.get_F12_Brenk_Count(),
            "F13_NIH_Count": self.get_F13_NIH_Count()

        })
        print("Group F calculations complete!")
        return results

