# Group F：Count the functional Group related information
from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
import pandas as pd
from .base import MacrocycleCalculator



class GroupF(MacrocycleCalculator):
    def get_F01_Num_secondary_or_tertiary_amides(self):
        F01_Num_Secondary_or_Tertiary_Amides = []
        amide_pattern = Chem.MolFromSmarts('[R]N([R])C([R])=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(amide_pattern)
                F01_Num_Secondary_or_Tertiary_Amides.append(len(matches))
            else:
                F01_Num_Secondary_or_Tertiary_Amides.append(0)
        return F01_Num_Secondary_or_Tertiary_Amides

    def get_F02_Num_ethers(self):
        F02_Num_Ethers = []
        ether_pattern = Chem.MolFromSmarts('[R]O[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(ether_pattern)
                F02_Num_Ethers.append(len(matches))
            else:
                F02_Num_Ethers.append(0)
        return F02_Num_Ethers

    def get_F03_Num_tertiary_amines(self):
        F03_Num_Tertiary_Amines = []
        tertiary_amine_pattern = Chem.MolFromSmarts('[R]N([R])[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(tertiary_amine_pattern)
                F03_Num_Tertiary_Amines.append(len(matches))
            else:
                F03_Num_Tertiary_Amines.append(0)
        return F03_Num_Tertiary_Amines

    def get_F04_Num_secondary_amines(self):
        F04_Num_Secondary_Amines = []
        secondary_amine_pattern = Chem.MolFromSmarts('[R]N[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(secondary_amine_pattern)
                F04_Num_Secondary_Amines.append(len(matches))
            else:
                F04_Num_Secondary_Amines.append(0)
        return F04_Num_Secondary_Amines

    def get_F05_Num_aliphatic_alcohols(self):
        F05_Num_Aliphatic_Alcohols = []
        aliphatic_alcohol_pattern = Chem.MolFromSmarts('[OH1][C;!ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aliphatic_alcohol_pattern)
                F05_Num_Aliphatic_Alcohols.append(len(matches))
            else:
                F05_Num_Aliphatic_Alcohols.append(0)
        return F05_Num_Aliphatic_Alcohols

    def get_F06_Num_carboxylic_acids(self):
        F06_Num_Carboxylic_Acids = []
        carboxylic_acid_pattern = Chem.MolFromSmarts('[R]C(O)=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(carboxylic_acid_pattern)
                F06_Num_Carboxylic_Acids.append(len(matches))
            else:
                F06_Num_Carboxylic_Acids.append(0)
        return F06_Num_Carboxylic_Acids

    def get_F07_Num_aromatic_carbonyls(self):
        F07_Num_Aromatic_Carbonyls = []
        aromatic_carbonyl_pattern = Chem.MolFromSmarts('O=[C;ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aromatic_carbonyl_pattern)
                F07_Num_Aromatic_Carbonyls.append(len(matches))
            else:
                F07_Num_Aromatic_Carbonyls.append(0)
        return F07_Num_Aromatic_Carbonyls

    def get_F08_Num_aromatic_hydroxyls(self):
        F08_Num_Aromatic_Hydroxyls = []
        aromatic_hydroxyl_pattern = Chem.MolFromSmarts('[OH1][C;ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aromatic_hydroxyl_pattern)
                F08_Num_Aromatic_Hydroxyls.append(len(matches))
            else:
                F08_Num_Aromatic_Hydroxyls.append(0)
        return F08_Num_Aromatic_Hydroxyls

    def get_F09_Num_sulfonamides(self):
        F09_Num_Sulfonamides = []
        sulfonamide_pattern = Chem.MolFromSmarts('[R]N([R])S([R])(=O)=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(sulfonamide_pattern)
                F09_Num_Sulfonamides.append(len(matches))
            else:
                F09_Num_Sulfonamides.append(0)
        return F09_Num_Sulfonamides

    def get_F10_Num_aromatic_amines(self):
        F10_Num_Aromatic_Amines = []
        aromatic_amine_pattern = Chem.MolFromSmarts('N[C;ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aromatic_amine_pattern)
                F10_Num_Aromatic_Amines.append(len(matches))
            else:
                F10_Num_Aromatic_Amines.append(0)
        return F10_Num_Aromatic_Amines

    def get_F11_Num_aliphatic_amines(self):
        F11_Num_Aliphatic_Amines = []
        aliphatic_amine_pattern = Chem.MolFromSmarts('N[C;!ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aliphatic_amine_pattern)
                F11_Num_Aliphatic_Amines.append(len(matches))
            else:
                F11_Num_Aliphatic_Amines.append(0)
        return F11_Num_Aliphatic_Amines

    def get_F12_Num_esters(self):
        F12_Num_Esters = []
        ester_pattern = Chem.MolFromSmarts('[R]OC([R])=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(ester_pattern)
                F12_Num_Esters.append(len(matches))
            else:
                F12_Num_Esters.append(0)
        return F12_Num_Esters

    def get_F13_Num_alkenes(self):
        F13_Num_Alkenes = []
        alkene_pattern = Chem.MolFromSmarts('C=C')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(alkene_pattern)
                F13_Num_Alkenes.append(len(matches))
            else:
                F13_Num_Alkenes.append(0)
        return F13_Num_Alkenes

    def get_F14_Num_ketones(self):
        F14_Num_Ketones = []
        ketone_pattern = Chem.MolFromSmarts('[R]C([R])=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(ketone_pattern)
                F14_Num_Ketones.append(len(matches))
            else:
                F14_Num_Ketones.append(0)
        return F14_Num_Ketones

    def get_F15_Num_ureas(self):
        F15_Num_Ureas = []
        urea_pattern = Chem.MolFromSmarts('[R]N([R])C(=O)N([R])[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(urea_pattern)
                F15_Num_Ureas.append(len(matches))
            else:
                F15_Num_Ureas.append(0)
        return F15_Num_Ureas

    def get_F16_Num_thioethers(self):
        F16_Num_Thioethers = []
        thioether_pattern = Chem.MolFromSmarts('[R]S[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(thioether_pattern)
                F16_Num_Thioethers.append(len(matches))
            else:
                F16_Num_Thioethers.append(0)
        return F16_Num_Thioethers

    def get_F17_Num_nitriles(self):
        F17_Num_Nitriles = []
        nitrile_pattern = Chem.MolFromSmarts('C#N')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(nitrile_pattern)
                F17_Num_Nitriles.append(len(matches))
            else:
                F17_Num_Nitriles.append(0)
        return F17_Num_Nitriles

    def get_F18_Num_carbamates(self):
        F18_Num_Carbamates = []
        carbamate_pattern = Chem.MolFromSmarts('[R]OC(=O)N([R])[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(carbamate_pattern)
                F18_Num_Carbamates.append(len(matches))
            else:
                F18_Num_Carbamates.append(0)
        return F18_Num_Carbamates

    def get_F19_Num_sulfones(self):
        F19_Num_Sulfones = []
        sulfone_pattern = Chem.MolFromSmarts('[R]S([R])(=O)=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(sulfone_pattern)
                F19_Num_Sulfones.append(len(matches))
            else:
                F19_Num_Sulfones.append(0)
        return F19_Num_Sulfones

    def get_F20_Num_guanidines(self):
        F20_Num_Guanidines = []
        guanidine_pattern = Chem.MolFromSmarts('[R]N=C(N([R])[R])N([R])[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(guanidine_pattern)
                F20_Num_Guanidines.append(len(matches))
            else:
                F20_Num_Guanidines.append(0)
        return F20_Num_Guanidines

    def get_F21_Pyranose_Count(self):
        """
        Calculate the number of six-membered sugar rings (pyran，吡喃环，rings) in a molecule
        It might be useful for macrolide anti-botics.
        It's hard to define the exact structure of sugar so we 2-Hydroxytetrahydropyran instead
        """
        F21_Pyranose_Count = []
        sugar_pattern = Chem.MolFromSmarts('[O;r6]1[#6;r6][#6;r6][#6;r6][#6;r6][#6;r6]1-[O;!r]-[*]')
        for mol in tqdm(self.mols):
            if mol:
                count = len(mol.GetSubstructMatches(sugar_pattern))
                F21_Pyranose_Count.append(count)
            else:
                F21_Pyranose_Count.append(0)
        return F21_Pyranose_Count

    def get_F22_PAINS_Count(self):
        """
        Pan Assay Interference Compounds (or PAINS) are molecules that display non-specific binding,
        leading to unwanted side effects and false-positives in virtual screening.
        Common PAINS motifs include toxoflavin, isothiazolones, hydroxyphenyl hydrazones,
        curcumin, phenolsulfonamides, rhodanines, enones, quinones, and catechols.
        """
        F22_PAINS_Count = []
        params_pains = FilterCatalogParams()
        params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_A)
        catalog_pains = FilterCatalog(params_pains)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_pains.GetMatches(mol)
                F22_PAINS_Count.append(len(matches))
            else:
                F22_PAINS_Count.append(0)
        return F22_PAINS_Count

    def get_F23_Brenk_Count(self):
        """
        The Brenk filter removes molecules containing substructures
        with undesirable pharmacokinetics or toxicity. These include sulfates
        and phosphates that contribute to unfavourable pharmacokinetics, nitro groups which are mutagenic
        and 2-halopyridines and thiols which are both reactive.
        """
        F23_Brenk_Count = []
        params_brenk = FilterCatalogParams()
        params_brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
        catalog_brenk = FilterCatalog(params_brenk)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_brenk.GetMatches(mol)
                F23_Brenk_Count.append(len(matches))
            else:
                F23_Brenk_Count.append(0)
        return F23_Brenk_Count

    def get_F24_NIH_Count(self):
        """
        The NIH filter defined a list of functional groups with undesirable properties.
        These are split into those with reactive functionalities (including Michael acceptors, aldehydes, epoxides, alkyl halides, metals,
        2-halo pyridines, phosphorus nitrogen bonds, α-chloroketones and β-lactams)
        and medicinal chemistry exclusions (including oximes, crown ethers, hydrazines,
        flavanoids, polyphenols, primary halide sulfates and multiple nitro groups).
        """
        F24_NIH_Count = []
        params_nih = FilterCatalogParams()
        params_nih.AddCatalog(FilterCatalogParams.FilterCatalogs.NIH)
        catalog_nih = FilterCatalog(params_nih)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_nih.GetMatches(mol)
                F24_NIH_Count.append(len(matches))
            else:
                F24_NIH_Count.append(0)
        return F24_NIH_Count


    
    def calculate_all_group_f(self):
        print("Calculating Group F descriptors...")
        results = pd.DataFrame({
            "F01_Num_secondary_or_tertiary_amides": self.get_F01_Num_secondary_or_tertiary_amides(),
            "F02_Num_ethers": self.get_F02_Num_ethers(),
            "F03_Num_tertiary_amines": self.get_F03_Num_tertiary_amines(),
            "F04_Num_secondary_amines": self.get_F04_Num_secondary_amines(),
            "F05_Num_aliphatic_alcohols": self.get_F05_Num_aliphatic_alcohols(),
            "F06_Num_carboxylic_acids": self.get_F06_Num_carboxylic_acids(),
            "F07_Num_aromatic_carbonyls": self.get_F07_Num_aromatic_carbonyls(),
            "F08_Num_aromatic_hydroxyls": self.get_F08_Num_aromatic_hydroxyls(),
            "F09_Num_sulfonamides": self.get_F09_Num_sulfonamides(),
            "F10_Num_aromatic_amines": self.get_F10_Num_aromatic_amines(),
            "F11_Num_aliphatic_amines": self.get_F11_Num_aliphatic_amines(),
            "F12_Num_esters": self.get_F12_Num_esters(),
            "F13_Num_alkenes": self.get_F13_Num_alkenes(),
            "F14_Num_ketones": self.get_F14_Num_ketones(),
            "F15_Num_ureas": self.get_F15_Num_ureas(),
            "F16_Num_thioethers": self.get_F16_Num_thioethers(),
            "F17_Num_nitriles": self.get_F17_Num_nitriles(),
            "F18_Num_carbamates": self.get_F18_Num_carbamates(),
            "F19_Num_sulfones": self.get_F19_Num_sulfones(),
            "F20_Num_guanidines": self.get_F20_Num_guanidines(),
            "F21_Pyranose_Count": self.get_F21_Pyranose_Count(),
            "F22_PAINS_Count": self.get_F22_PAINS_Count(),
            "F23_Brenk_Count": self.get_F23_Brenk_Count(),
            "F24_NIH_Count": self.get_F24_NIH_Count()       
        })
        print("Group F calculations complete!")
        return results

