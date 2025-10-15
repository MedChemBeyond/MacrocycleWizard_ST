"""MacrocycleWizard/MolD/general/GroupJ.py"""
"""
Group J：Count the functional Group related information
"""

from tqdm import tqdm
from rdkit import Chem
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

from ..base import MacrocycleCalculator
import pandas as pd

class GroupJ(MacrocycleCalculator):

    def get_J01_PAINS_Count(self):
        """
        Pan Assay Interference Compounds (or PAINS) are molecules that display non-specific binding,
        leading to unwanted side effects and false-positives in virtual screening.
        Common PAINS motifs include toxoflavin, isothiazolones, hydroxyphenyl hydrazones,
        curcumin, phenolsulfonamides, rhodanines, enones, quinones, and catechols.
        """
        J01_PAINS_Count = []
        params_pains = FilterCatalogParams()
        params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_A)
        catalog_pains = FilterCatalog(params_pains)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_pains.GetMatches(mol)
                J01_PAINS_Count.append(len(matches))
            else:
                J01_PAINS_Count.append(0)
        return J01_PAINS_Count

    def get_J02_Brenk_Count(self):
        """
        The Brenk filter removes molecules containing substructures
        with undesirable pharmacokinetics or toxicity. These include sulfates
        and phosphates that contribute to unfavourable pharmacokinetics, nitro groups which are mutagenic
        and 2-halopyridines and thiols which are both reactive.
        """
        J02_Brenk_Count = []
        params_brenk = FilterCatalogParams()
        params_brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
        catalog_brenk = FilterCatalog(params_brenk)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_brenk.GetMatches(mol)
                J02_Brenk_Count.append(len(matches))
            else:
                J02_Brenk_Count.append(0)
        return J02_Brenk_Count

    def get_J03_NIH_Count(self):
        """
        The NIH filter defined a list of functional groups with undesirable properties.
        These are split into those with reactive functionalities (including Michael acceptors, aldehydes, epoxides, alkyl halides, metals,
        2-halo pyridines, phosphorus nitrogen bonds, α-chloroketones and β-lactams)
        and medicinal chemistry exclusions (including oximes, crown ethers, hydrazines,
        flavanoids, polyphenols, primary halide sulfates and multiple nitro groups).
        """
        J03_NIH_Count = []
        params_nih = FilterCatalogParams()
        params_nih.AddCatalog(FilterCatalogParams.FilterCatalogs.NIH)
        catalog_nih = FilterCatalog(params_nih)
        for mol in tqdm(self.mols):
            if mol:
                matches = catalog_nih.GetMatches(mol)
                J03_NIH_Count.append(len(matches))
            else:
                J03_NIH_Count.append(0)
        return J03_NIH_Count


    def get_J04_Num_Alkyl_Groups(self):
        J04_Num_Alkyl_Groups = []
        alkyl_pattern = Chem.MolFromSmarts('[R]C([R])([R])([R])')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(alkyl_pattern)
                J04_Num_Alkyl_Groups.append(len(matches))
            else:
                J04_Num_Alkyl_Groups.append(0)
        return J04_Num_Alkyl_Groups

    def get_J05_Num_ethers(self):
        J05_Num_Ethers = []
        ether_pattern = Chem.MolFromSmarts('[R]O[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(ether_pattern)
                J05_Num_Ethers.append(len(matches))
            else:
                J05_Num_Ethers.append(0)
        return J05_Num_Ethers

    def get_J06_Num_tertiary_amines(self):
        J06_Num_Tertiary_Amines = []
        tertiary_amine_pattern = Chem.MolFromSmarts('[R]N([R])[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(tertiary_amine_pattern)
                J06_Num_Tertiary_Amines.append(len(matches))
            else:
                J06_Num_Tertiary_Amines.append(0)
        return J06_Num_Tertiary_Amines

    def get_J07_Num_secondary_amines(self):
        J07_Num_Secondary_Amines = []
        secondary_amine_pattern = Chem.MolFromSmarts('[R]N[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(secondary_amine_pattern)
                J07_Num_Secondary_Amines.append(len(matches))
            else:
                J07_Num_Secondary_Amines.append(0)
        return J07_Num_Secondary_Amines

    def get_J08_Num_aliphatic_alcohols(self):
        J08_Num_Aliphatic_Alcohols = []
        aliphatic_alcohol_pattern = Chem.MolFromSmarts('[OH1][C;!ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aliphatic_alcohol_pattern)
                J08_Num_Aliphatic_Alcohols.append(len(matches))
            else:
                J08_Num_Aliphatic_Alcohols.append(0)
        return J08_Num_Aliphatic_Alcohols

    def get_J09_Num_carboxylic_acids(self):
        J09_Num_Carboxylic_Acids = []
        carboxylic_acid_pattern = Chem.MolFromSmarts('[R]C(O)=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(carboxylic_acid_pattern)
                J09_Num_Carboxylic_Acids.append(len(matches))
            else:
                J09_Num_Carboxylic_Acids.append(0)
        return J09_Num_Carboxylic_Acids

    def get_J10_Num_aromatic_carbonyls(self):
        J10_Num_Aromatic_Carbonyls = []
        aromatic_carbonyl_pattern = Chem.MolFromSmarts('O=[C;ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aromatic_carbonyl_pattern)
                J10_Num_Aromatic_Carbonyls.append(len(matches))
            else:
                J10_Num_Aromatic_Carbonyls.append(0)
        return J10_Num_Aromatic_Carbonyls

    def get_J11_Num_aromatic_hydroxyls(self):
        J11_Num_Aromatic_Hydroxyls = []
        aromatic_hydroxyl_pattern = Chem.MolFromSmarts('[OH1][C;ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aromatic_hydroxyl_pattern)
                J11_Num_Aromatic_Hydroxyls.append(len(matches))
            else:
                J11_Num_Aromatic_Hydroxyls.append(0)
        return J11_Num_Aromatic_Hydroxyls

    def get_J12_Num_sulfonamides(self):
        J12_Num_Sulfonamides = []
        sulfonamide_pattern = Chem.MolFromSmarts('[R]N([R])S([R])(=O)=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(sulfonamide_pattern)
                J12_Num_Sulfonamides.append(len(matches))
            else:
                J12_Num_Sulfonamides.append(0)
        return J12_Num_Sulfonamides

    def get_J13_Num_aromatic_amines(self):
        J13_Num_Aromatic_Amines = []
        aromatic_amine_pattern = Chem.MolFromSmarts('N[C;ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aromatic_amine_pattern)
                J13_Num_Aromatic_Amines.append(len(matches))
            else:
                J13_Num_Aromatic_Amines.append(0)
        return J13_Num_Aromatic_Amines

    def get_J14_Num_aliphatic_amines(self):
        J14_Num_Aliphatic_Amines = []
        aliphatic_amine_pattern = Chem.MolFromSmarts('N[C;!ar]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(aliphatic_amine_pattern)
                J14_Num_Aliphatic_Amines.append(len(matches))
            else:
                J14_Num_Aliphatic_Amines.append(0)
        return J14_Num_Aliphatic_Amines

    def get_J15_Num_esters(self):
        J15_Num_Esters = []
        ester_pattern = Chem.MolFromSmarts('[R]OC([R])=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(ester_pattern)
                J15_Num_Esters.append(len(matches))
            else:
                J15_Num_Esters.append(0)
        return J15_Num_Esters

    def get_J16_Num_alkenes(self):
        J16_Num_Alkenes = []
        alkene_pattern = Chem.MolFromSmarts('C=C')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(alkene_pattern)
                J16_Num_Alkenes.append(len(matches))
            else:
                J16_Num_Alkenes.append(0)
        return J16_Num_Alkenes

    def get_J17_Num_ketones(self):
        J17_Num_Ketones = []
        ketone_pattern = Chem.MolFromSmarts('[R]C([R])=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(ketone_pattern)
                J17_Num_Ketones.append(len(matches))
            else:
                J17_Num_Ketones.append(0)
        return J17_Num_Ketones

    def get_J18_Num_ureas(self):
        J18_Num_Ureas = []
        urea_pattern = Chem.MolFromSmarts('[R]N([R])C(=O)N([R])[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(urea_pattern)
                J18_Num_Ureas.append(len(matches))
            else:
                J18_Num_Ureas.append(0)
        return J18_Num_Ureas

    def get_J19_Num_thioethers(self):
        J19_Num_Thioethers = []
        thioether_pattern = Chem.MolFromSmarts('[R]S[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(thioether_pattern)
                J19_Num_Thioethers.append(len(matches))
            else:
                J19_Num_Thioethers.append(0)
        return J19_Num_Thioethers

    def get_J20_Num_nitriles(self):
        J20_Num_Nitriles = []
        nitrile_pattern = Chem.MolFromSmarts('C#N')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(nitrile_pattern)
                J20_Num_Nitriles.append(len(matches))
            else:
                J20_Num_Nitriles.append(0)
        return J20_Num_Nitriles

    def get_J21_Num_carbamates(self):
        J21_Num_Carbamates = []
        carbamate_pattern = Chem.MolFromSmarts('[R]OC(=O)N([R])[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(carbamate_pattern)
                J21_Num_Carbamates.append(len(matches))
            else:
                J21_Num_Carbamates.append(0)
        return J21_Num_Carbamates

    def get_J22_Num_sulfones(self):
        J22_Num_Sulfones = []
        sulfone_pattern = Chem.MolFromSmarts('[R]S([R])(=O)=O')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(sulfone_pattern)
                J22_Num_Sulfones.append(len(matches))
            else:
                J22_Num_Sulfones.append(0)
        return J22_Num_Sulfones

    def get_J23_Num_guanidines(self):
        J23_Num_Guanidines = []
        guanidine_pattern = Chem.MolFromSmarts('[R]N=C(N([R])[R])N([R])[R]')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(guanidine_pattern)
                J23_Num_Guanidines.append(len(matches))
            else:
                J23_Num_Guanidines.append(0)
        return J23_Num_Guanidines

    def get_J24_Pyranose_Count(self):
        """
        Calculate the number of six-membered sugar rings (pyran，吡喃环，rings) in a molecule
        It might be useful for macrolide anti-botics.
        It's hard to define the exact structure of sugar so we 2-Hydroxytetrahydropyran instead
        """
        J24_Pyranose_Count = []
        sugar_pattern = Chem.MolFromSmarts('[O;r6]1[#6;r6][#6;r6][#6;r6][#6;r6][#6;r6]1-[O;!r]-[*]')
        for mol in tqdm(self.mols):
            if mol:
                count = len(mol.GetSubstructMatches(sugar_pattern))
                J24_Pyranose_Count.append(count)
            else:
                J24_Pyranose_Count.append(0)
        return J24_Pyranose_Count
    
    def get_J25_Benzene_Count(self):
        J25_Benzene_Count = []
        benzene_pattern = Chem.MolFromSmarts('c1ccccc1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(benzene_pattern)
                J25_Benzene_Count.append(len(matches))
            else:
                J25_Benzene_Count.append(0)
        return J25_Benzene_Count

    def get_J26_Pyridine_Count(self):
        J26_Pyridine_Count = []
        pyridine_pattern = Chem.MolFromSmarts('c1ccncc1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(pyridine_pattern)
                J26_Pyridine_Count.append(len(matches))
            else:
                J26_Pyridine_Count.append(0)
        return J26_Pyridine_Count

    def get_J27_Piperidine_Count(self):
        J27_Piperidine_Count = []
        piperidine_pattern = Chem.MolFromSmarts('[#6]-1-[#6]-[#6]-[#7]-[#6]-[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(piperidine_pattern)
                J27_Piperidine_Count.append(len(matches))
            else:
                J27_Piperidine_Count.append(0)
        return J27_Piperidine_Count

    def get_J28_Piperazine_Count(self):
        J28_Piperazine_Count = []
        piperazine_pattern = Chem.MolFromSmarts('[#6]-1-[#6]-[#7]-[#6]-[#6]-[#7]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(piperazine_pattern)
                J28_Piperazine_Count.append(len(matches))
            else:
                J28_Piperazine_Count.append(0)
        return J28_Piperazine_Count

    def get_J29_Indole_Count(self):
        J29_Indole_Count = []
        indole_pattern = Chem.MolFromSmarts('c1cc2ccccc2n1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(indole_pattern)
                J29_Indole_Count.append(len(matches))
            else:
                J29_Indole_Count.append(0)
        return J29_Indole_Count

    def get_J30_Pyrrolidine_Count(self):
        J30_Pyrrolidine_Count = []
        pyrrolidine_pattern = Chem.MolFromSmarts('[#6]-1-[#6]-[#6]-[#7]-[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(pyrrolidine_pattern)
                J30_Pyrrolidine_Count.append(len(matches))
            else:
                J30_Pyrrolidine_Count.append(0)
        return J30_Pyrrolidine_Count

    def get_J31_Pyridazine_Count(self):
        J31_Pyridazine_Count = []
        pyridazine_pattern = Chem.MolFromSmarts('[#6]-1=[#6]-[#6]=[#7]-[#7]=[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(pyridazine_pattern)
                J31_Pyridazine_Count.append(len(matches))
            else:
                J31_Pyridazine_Count.append(0)
        return J31_Pyridazine_Count

    def get_J32_Imidazole_Count(self):
        J32_Imidazole_Count = []
        imidazole_pattern = Chem.MolFromSmarts('[#7]-1-[#6]=[#6]-[#7]=[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(imidazole_pattern)
                J32_Imidazole_Count.append(len(matches))
            else:
                J32_Imidazole_Count.append(0)
        return J32_Imidazole_Count

    def get_J33_Cyclohexane_Count(self):
        J33_Cyclohexane_Count = []
        cyclohexane_pattern = Chem.MolFromSmarts('[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(cyclohexane_pattern)
                J33_Cyclohexane_Count.append(len(matches))
            else:
                J33_Cyclohexane_Count.append(0)
        return J33_Cyclohexane_Count

    def get_J34_Pyrazole_Count(self):
        J34_Pyrazole_Count = []
        pyrazole_pattern = Chem.MolFromSmarts('[#7]-1-[#6]=[#6]-[#6]=[#7]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(pyrazole_pattern)
                J34_Pyrazole_Count.append(len(matches))
            else:
                J34_Pyrazole_Count.append(0)
        return J34_Pyrazole_Count

    def get_J35_Cyclopropane_Count(self):
        J35_Cyclopropane_Count = []
        cyclopropane_pattern = Chem.MolFromSmarts('[#6]-1-[#6]-[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(cyclopropane_pattern)
                J35_Cyclopropane_Count.append(len(matches))
            else:
                J35_Cyclopropane_Count.append(0)
        return J35_Cyclopropane_Count

    def get_J36_Quinoline_Count(self):
        J36_Quinoline_Count = []
        quinoline_pattern = Chem.MolFromSmarts('[#6]-1=[#6]-[#6]=[#6]-2-[#7]=[#6]-[#6]=[#6]-[#6]-2=[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(quinoline_pattern)
                J36_Quinoline_Count.append(len(matches))
            else:
                J36_Quinoline_Count.append(0)
        return J36_Quinoline_Count

    def get_J37_Thiazole_Count(self):
        J37_Thiazole_Count = []
        thiazole_pattern = Chem.MolFromSmarts('[#16]-1-[#6]=[#6]-[#7]=[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(thiazole_pattern)
                J37_Thiazole_Count.append(len(matches))
            else:
                J37_Thiazole_Count.append(0)
        return J37_Thiazole_Count

    def get_J38_Naphthalene_Count(self):
        J38_Naphthalene_Count = []
        naphthalene_pattern = Chem.MolFromSmarts('[#6]-1=[#6]-[#6]-2=[#6]-[#6]=[#6]-[#6]=[#6]-2-[#6]=[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(naphthalene_pattern)
                J38_Naphthalene_Count.append(len(matches))
            else:
                J38_Naphthalene_Count.append(0)
        return J38_Naphthalene_Count

    def get_J39_Morpholine_Count(self):
        J39_Morpholine_Count = []
        morpholine_pattern = Chem.MolFromSmarts('[#6]-1-[#6]-[#8]-[#6]-[#6]-[#7]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(morpholine_pattern)
                J39_Morpholine_Count.append(len(matches))
            else:
                J39_Morpholine_Count.append(0)
        return J39_Morpholine_Count

    def get_J40_Thiophene_Count(self):
        J40_Thiophene_Count = []
        thiophene_pattern = Chem.MolFromSmarts('[#16]-1-[#6]=[#6]-[#6]=[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(thiophene_pattern)
                J40_Thiophene_Count.append(len(matches))
            else:
                J40_Thiophene_Count.append(0)
        return J40_Thiophene_Count

    def get_J41_Tetrahydropyran_Count(self):
        J41_Tetrahydropyran_Count = []
        tetrahydropyran_pattern = Chem.MolFromSmarts('[#6]-1-[#6]-[#6]-[#8]-[#6]-[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(tetrahydropyran_pattern)
                J41_Tetrahydropyran_Count.append(len(matches))
            else:
                J41_Tetrahydropyran_Count.append(0)
        return J41_Tetrahydropyran_Count

    def get_J42_Benzimidazole_Count(self):
        J42_Benzimidazole_Count = []
        benzimidazole_pattern = Chem.MolFromSmarts('[#7]-1-[#6]=[#7]-[#6]-2=[#6]-[#6]=[#6]-[#6]=[#6]-1-2')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(benzimidazole_pattern)
                J42_Benzimidazole_Count.append(len(matches))
            else:
                J42_Benzimidazole_Count.append(0)
        return J42_Benzimidazole_Count

    def get_J43_Triazole_124_Count(self):
        J43_Triazole_124_Count = []
        triazole_124_pattern = Chem.MolFromSmarts('[#7]-1-[#6]=[#7]-[#6]=[#7]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(triazole_124_pattern)
                J43_Triazole_124_Count.append(len(matches))
            else:
                J43_Triazole_124_Count.append(0)
        return J43_Triazole_124_Count

    def get_J44_Tetrahydrofuran_Count(self):
        J44_Tetrahydrofuran_Count = []
        tetrahydrofuran_pattern = Chem.MolFromSmarts('[#6]-1-[#6]-[#6]-[#8]-[#6]-1')

        for mol in tqdm(self.mols):
            if mol:
                matches = mol.GetSubstructMatches(tetrahydrofuran_pattern)
                J44_Tetrahydrofuran_Count.append(len(matches))
            else:
                J44_Tetrahydrofuran_Count.append(0)
        return J44_Tetrahydrofuran_Count    
    

    def calculate_all_group_j(self):
        """Calculate all Group D descriptors and return as a DataFrame"""
        results = pd.DataFrame({
            "J01_PAINS_Count": self.get_J01_PAINS_Count(),
            "J02_Brenk_Count": self.get_J02_Brenk_Count(),
            "J03_NIH_Count": self.get_J03_NIH_Count(),
            "J04_Num_Alkyl_Groups": self.get_J04_Num_Alkyl_Groups(),
            "J05_Num_Ethers": self.get_J05_Num_ethers(),
            "J06_Num_Tertiary_Amines": self.get_J06_Num_tertiary_amines(),
            "J07_Num_Secondary_Amines": self.get_J07_Num_secondary_amines(),
            "J08_Num_Aliphatic_Alcohols": self.get_J08_Num_aliphatic_alcohols(),
            "J09_Num_Carboxylic_Acids": self.get_J09_Num_carboxylic_acids(),
            "J10_Num_Aromatic_Carbonyls": self.get_J10_Num_aromatic_carbonyls(),
            "J11_Num_Aromatic_Hydroxyls": self.get_J11_Num_aromatic_hydroxyls(),
            "J12_Num_Sulfonamides": self.get_J12_Num_sulfonamides(),
            "J13_Num_Aromatic_Amines": self.get_J13_Num_aromatic_amines(),
            "J14_Num_Aliphatic_Amines": self.get_J14_Num_aliphatic_amines(),
            "J15_Num_Esters": self.get_J15_Num_esters(),
            "J16_Num_Alkenes": self.get_J16_Num_alkenes(),
            "J17_Num_Ketones": self.get_J17_Num_ketones(),
            "J18_Num_Ureas": self.get_J18_Num_ureas(),
            "J19_Num_Thioethers": self.get_J19_Num_thioethers(),
            "J20_Num_Nitriles": self.get_J20_Num_nitriles(),
            "J21_Num_Carbamates": self.get_J21_Num_carbamates(),
            "J22_Num_Sulfones": self.get_J22_Num_sulfones(),
            "J23_Num_Guanidines": self.get_J23_Num_guanidines(),
            "J24_Pyranose_Count": self.get_J24_Pyranose_Count(),
            "J25_Benzene_Count": self.get_J25_Benzene_Count(),
            "J26_Pyridine_Count": self.get_J26_Pyridine_Count(),
            "J27_Piperidine_Count": self.get_J27_Piperidine_Count(),
            "J28_Piperazine_Count": self.get_J28_Piperazine_Count(),
            "J29_Indole_Count": self.get_J29_Indole_Count(),
            "J30_Pyrrolidine_Count": self.get_J30_Pyrrolidine_Count(),
            "J31_Pyridazine_Count": self.get_J31_Pyridazine_Count(),
            "J32_Imidazole_Count": self.get_J32_Imidazole_Count(),
            "J33_Cyclohexane_Count": self.get_J33_Cyclohexane_Count(),
            "J34_Pyrazole_Count": self.get_J34_Pyrazole_Count(),
            "J35_Cyclopropane_Count": self.get_J35_Cyclopropane_Count(),
            "J36_Quinoline_Count": self.get_J36_Quinoline_Count(),
            "J37_Thiazole_Count": self.get_J37_Thiazole_Count(),
            "J38_Naphthalene_Count": self.get_J38_Naphthalene_Count(),
            "J39_Morpholine_Count": self.get_J39_Morpholine_Count(),
            "J40_Thiophene_Count": self.get_J40_Thiophene_Count(),
            "J41_Tetrahydropyran_Count": self.get_J41_Tetrahydropyran_Count(),
            "J42_Benzimidazole_Count": self.get_J42_Benzimidazole_Count(),
            "J43_Triazole_124_Count": self.get_J43_Triazole_124_Count(),
            "J44_Tetrahydrofuran_Count": self.get_J44_Tetrahydrofuran_Count(),
        })
        return results