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
    @staticmethod
    def _mol_from_smarts(smarts):
        """
        Compile SMARTS and fail explicitly if the SMARTS is invalid.
        This avoids silent zero-count descriptors caused by invalid patterns.
        """
        pattern = Chem.MolFromSmarts(smarts)
        if pattern is None:
            raise ValueError(f"Invalid SMARTS pattern: {smarts}")
        return pattern

    @staticmethod
    def _count_unique_substruct_matches(mol, pattern):
        """
        Count unique substructure matches by atom set.

        RDKit GetSubstructMatches can return symmetry-related matches for the
        same chemical feature. Using frozenset(match) reduces duplicate counts.
        """
        if mol is None:
            return 0

        matches = mol.GetSubstructMatches(pattern, uniquify=True)
        unique_matches = {frozenset(match) for match in matches}
        return len(unique_matches)

    def get_J01_PAINS_Count(self):
        """
        Pan Assay Interference Compounds (PAINS) are molecules that display
        non-specific binding, leading to unwanted side effects and false
        positives in virtual screening.

        """
        J01_PAINS_Count = []

        params_pains = FilterCatalogParams()
        params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
        #params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_B)
        #params_pains.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_C)
        catalog_pains = FilterCatalog(params_pains)

        for mol in tqdm(self.mols):
            if mol is not None:
                matches = catalog_pains.GetMatches(mol)
                J01_PAINS_Count.append(len(matches))
            else:
                J01_PAINS_Count.append(0)

        return J01_PAINS_Count

    def get_J02_Brenk_Count(self):
        """
        The Brenk filter removes molecules containing substructures with
        undesirable pharmacokinetics or toxicity. These include sulfates and
        phosphates that contribute to unfavourable pharmacokinetics, nitro
        groups which are mutagenic, and 2-halopyridines and thiols which are
        reactive.
        """
        J02_Brenk_Count = []

        params_brenk = FilterCatalogParams()
        params_brenk.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
        catalog_brenk = FilterCatalog(params_brenk)

        for mol in tqdm(self.mols):
            if mol is not None:
                matches = catalog_brenk.GetMatches(mol)
                J02_Brenk_Count.append(len(matches))
            else:
                J02_Brenk_Count.append(0)

        return J02_Brenk_Count

    def get_J03_NIH_Count(self):
        """
        The NIH filter defines a list of functional groups with undesirable
        properties. These are split into reactive functionalities and medicinal
        chemistry exclusions.
        """
        J03_NIH_Count = []

        params_nih = FilterCatalogParams()
        params_nih.AddCatalog(FilterCatalogParams.FilterCatalogs.NIH)
        catalog_nih = FilterCatalog(params_nih)

        for mol in tqdm(self.mols):
            if mol is not None:
                matches = catalog_nih.GetMatches(mol)
                J03_NIH_Count.append(len(matches))
            else:
                J03_NIH_Count.append(0)

        return J03_NIH_Count

    def get_J04_Alkyl_Group_Count(self):
        """
        Count saturated non-aromatic carbon atoms as an alkyl-carbon proxy.

        Note:
        Strictly speaking, "alkyl group" is substituent-context dependent.
        This descriptor counts alkyl-like sp3 carbon atoms rather than trying
        to infer substituent boundaries.
        """
        J04_Alkyl_Group_Count = []
        alkyl_pattern = self._mol_from_smarts('[CX4;!a]')

        for mol in tqdm(self.mols):
            J04_Alkyl_Group_Count.append(
                self._count_unique_substruct_matches(mol, alkyl_pattern)
            )

        return J04_Alkyl_Group_Count

    def get_J05_Ether_Count(self):
        """
        Count ethers: carbon-O-carbon single-bond motifs.

        Ester, carbonate, and carbamate O atoms are excluded by preventing the
        oxygen from being directly attached to a carbonyl carbon.
        """
        J05_Ether_Count = []
        ether_pattern = self._mol_from_smarts(
            '[#6][OX2;!$([OX2][CX3]=[OX1])][#6]'
        )

        for mol in tqdm(self.mols):
            J05_Ether_Count.append(
                self._count_unique_substruct_matches(mol, ether_pattern)
            )

        return J05_Ether_Count

    def get_J06_Tertiary_Amine_Count(self):
        """
        Count tertiary amines.

        Excludes amides and sulfonamides by recursive SMARTS constraints.
        """
        J06_Tertiary_Amine_Count = []
        tertiary_amine_pattern = self._mol_from_smarts(
            '[NX3;H0;!$([NX3][CX3](=O));!$([NX3][SX4](=O)(=O))]([#6])([#6])[#6]'
        )

        for mol in tqdm(self.mols):
            J06_Tertiary_Amine_Count.append(
                self._count_unique_substruct_matches(mol, tertiary_amine_pattern)
            )

        return J06_Tertiary_Amine_Count

    def get_J07_Secondary_Amine_Count(self):
        """
        Count secondary amines.

        Excludes amides and sulfonamides by recursive SMARTS constraints.
        """
        J07_Secondary_Amine_Count = []
        secondary_amine_pattern = self._mol_from_smarts(
            '[NX3;H1;!$([NX3][CX3](=O));!$([NX3][SX4](=O)(=O))]([#6])[#6]'
        )

        for mol in tqdm(self.mols):
            J07_Secondary_Amine_Count.append(
                self._count_unique_substruct_matches(mol, secondary_amine_pattern)
            )

        return J07_Secondary_Amine_Count

    def get_J08_Aliphatic_Alcohol_Count(self):
        J08_Aliphatic_Alcohol_Count = []
        aliphatic_alcohol_pattern = self._mol_from_smarts('[OX2H][CX4;!a]')

        for mol in tqdm(self.mols):
            J08_Aliphatic_Alcohol_Count.append(
                self._count_unique_substruct_matches(mol, aliphatic_alcohol_pattern)
            )

        return J08_Aliphatic_Alcohol_Count

    def get_J09_Carboxylic_Acid_Count(self):
        """
        Count carboxylic acids and carboxylates.
        """
        J09_Carboxylic_Acid_Count = []
        carboxylic_acid_pattern = self._mol_from_smarts('[CX3](=O)[O;H1,-1]')

        for mol in tqdm(self.mols):
            J09_Carboxylic_Acid_Count.append(
                self._count_unique_substruct_matches(mol, carboxylic_acid_pattern)
            )

        return J09_Carboxylic_Acid_Count

    def get_J10_Aromatic_Carbonyl_Count(self):
        """
        Count carbonyl groups directly attached to an aromatic carbon.
        """
        J10_Aromatic_Carbonyl_Count = []
        aromatic_carbonyl_pattern = self._mol_from_smarts('[CX3](=O)[c]')

        for mol in tqdm(self.mols):
            J10_Aromatic_Carbonyl_Count.append(
                self._count_unique_substruct_matches(mol, aromatic_carbonyl_pattern)
            )

        return J10_Aromatic_Carbonyl_Count

    def get_J11_Aromatic_Hydroxyl_Count(self):
        """
        Count phenolic or aromatic hydroxyl groups.
        """
        J11_Aromatic_Hydroxyl_Count = []
        aromatic_hydroxyl_pattern = self._mol_from_smarts('[OX2H][c]')

        for mol in tqdm(self.mols):
            J11_Aromatic_Hydroxyl_Count.append(
                self._count_unique_substruct_matches(mol, aromatic_hydroxyl_pattern)
            )

        return J11_Aromatic_Hydroxyl_Count

    def get_J12_Sulfonamide_Count(self):
        J12_Sulfonamide_Count = []
        sulfonamide_pattern = self._mol_from_smarts('[#6][SX4](=O)(=O)[NX3]')

        for mol in tqdm(self.mols):
            J12_Sulfonamide_Count.append(
                self._count_unique_substruct_matches(mol, sulfonamide_pattern)
            )

        return J12_Sulfonamide_Count

    def get_J13_Aromatic_Amine_Count(self):
        """
        Count amine nitrogen atoms directly attached to aromatic carbon atoms.

        Excludes amides and sulfonamides.
        """
        J13_Aromatic_Amine_Count = []
        aromatic_amine_pattern = self._mol_from_smarts(
            '[NX3;!$([NX3][CX3](=O));!$([NX3][SX4](=O)(=O));$([NX3][c])]'
        )

        for mol in tqdm(self.mols):
            J13_Aromatic_Amine_Count.append(
                self._count_unique_substruct_matches(mol, aromatic_amine_pattern)
            )

        return J13_Aromatic_Amine_Count

    def get_J14_Aliphatic_Amine_Count(self):
        """
        Count amine nitrogen atoms directly attached to non-aromatic carbon atoms.

        Excludes amides and sulfonamides.
        """
        J14_Aliphatic_Amine_Count = []
        aliphatic_amine_pattern = self._mol_from_smarts(
            '[NX3;!$([NX3][CX3](=O));!$([NX3][SX4](=O)(=O));$([NX3][C;!a])]'
        )

        for mol in tqdm(self.mols):
            J14_Aliphatic_Amine_Count.append(
                self._count_unique_substruct_matches(mol, aliphatic_amine_pattern)
            )

        return J14_Aliphatic_Amine_Count

    def get_J15_Ester_Count(self):
        J15_Ester_Count = []
        ester_pattern = self._mol_from_smarts('[#6][CX3](=O)[OX2][#6]')

        for mol in tqdm(self.mols):
            J15_Ester_Count.append(
                self._count_unique_substruct_matches(mol, ester_pattern)
            )

        return J15_Ester_Count

    def get_J16_Alkene_Count(self):
        J16_Alkene_Count = []
        alkene_pattern = self._mol_from_smarts('[C;!a]=[C;!a]')

        for mol in tqdm(self.mols):
            J16_Alkene_Count.append(
                self._count_unique_substruct_matches(mol, alkene_pattern)
            )

        return J16_Alkene_Count

    def get_J17_Ketone_Count(self):
        J17_Ketone_Count = []
        ketone_pattern = self._mol_from_smarts('[#6][CX3](=O)[#6]')

        for mol in tqdm(self.mols):
            J17_Ketone_Count.append(
                self._count_unique_substruct_matches(mol, ketone_pattern)
            )

        return J17_Ketone_Count

    def get_J18_Urea_Count(self):
        J18_Urea_Count = []
        urea_pattern = self._mol_from_smarts('[NX3][CX3](=O)[NX3]')

        for mol in tqdm(self.mols):
            J18_Urea_Count.append(
                self._count_unique_substruct_matches(mol, urea_pattern)
            )

        return J18_Urea_Count

    def get_J19_Thioether_Count(self):
        J19_Thioether_Count = []
        thioether_pattern = self._mol_from_smarts('[#6][SX2][#6]')

        for mol in tqdm(self.mols):
            J19_Thioether_Count.append(
                self._count_unique_substruct_matches(mol, thioether_pattern)
            )

        return J19_Thioether_Count

    def get_J20_Nitrile_Count(self):
        J20_Nitrile_Count = []
        nitrile_pattern = self._mol_from_smarts('[CX2]#[NX1]')

        for mol in tqdm(self.mols):
            J20_Nitrile_Count.append(
                self._count_unique_substruct_matches(mol, nitrile_pattern)
            )

        return J20_Nitrile_Count

    def get_J21_Carbamate_Count(self):
        J21_Carbamate_Count = []
        carbamate_pattern = self._mol_from_smarts('[#6][OX2][CX3](=O)[NX3]')

        for mol in tqdm(self.mols):
            J21_Carbamate_Count.append(
                self._count_unique_substruct_matches(mol, carbamate_pattern)
            )

        return J21_Carbamate_Count

    def get_J22_Sulfone_Count(self):
        J22_Sulfone_Count = []
        sulfone_pattern = self._mol_from_smarts('[#6][SX4](=O)(=O)[#6]')

        for mol in tqdm(self.mols):
            J22_Sulfone_Count.append(
                self._count_unique_substruct_matches(mol, sulfone_pattern)
            )

        return J22_Sulfone_Count

    def get_J23_Guanidine_Count(self):
        """
        Count guanidine-like cores.

        This pattern covers neutral and common protonated C(=N)(N)N forms.
        """
        J23_Guanidine_Count = []
        guanidine_pattern = self._mol_from_smarts(
            '[CX3](=[NX2,NX3+])([NX3,NX2])[NX3,NX2]'
        )

        for mol in tqdm(self.mols):
            J23_Guanidine_Count.append(
                self._count_unique_substruct_matches(mol, guanidine_pattern)
            )

        return J23_Guanidine_Count

    def get_J24_Pyranose_Count(self):
        """
        Count pyranose-like six-membered oxygen-containing saturated rings.

        This is still an approximation. It detects tetrahydropyran-like rings
        with at least one exocyclic oxygen substituent, which is often useful
        for macrolide sugar motifs.
        """
        J24_Pyranose_Count = []
        sugar_pattern = self._mol_from_smarts(
            '[O;r6]1[#6;r6]([O;!r])[#6;r6][#6;r6][#6;r6][#6;r6]1'
        )

        for mol in tqdm(self.mols):
            J24_Pyranose_Count.append(
                self._count_unique_substruct_matches(mol, sugar_pattern)
            )

        return J24_Pyranose_Count

    def get_J25_Benzene_Count(self):
        J25_Benzene_Count = []
        benzene_pattern = self._mol_from_smarts('c1ccccc1')

        for mol in tqdm(self.mols):
            J25_Benzene_Count.append(
                self._count_unique_substruct_matches(mol, benzene_pattern)
            )

        return J25_Benzene_Count

    def get_J26_Pyridine_Count(self):
        J26_Pyridine_Count = []
        pyridine_pattern = self._mol_from_smarts('n1ccccc1')

        for mol in tqdm(self.mols):
            J26_Pyridine_Count.append(
                self._count_unique_substruct_matches(mol, pyridine_pattern)
            )

        return J26_Pyridine_Count

    def get_J27_Piperidine_Count(self):
        J27_Piperidine_Count = []
        piperidine_pattern = self._mol_from_smarts(
            '[NX3;R]1[#6X4][#6X4][#6X4][#6X4][#6X4]1'
        )

        for mol in tqdm(self.mols):
            J27_Piperidine_Count.append(
                self._count_unique_substruct_matches(mol, piperidine_pattern)
            )

        return J27_Piperidine_Count

    def get_J28_Piperazine_Count(self):
        J28_Piperazine_Count = []
        piperazine_pattern = self._mol_from_smarts(
            '[NX3;R]1[#6X4][#6X4][NX3;R][#6X4][#6X4]1'
        )

        for mol in tqdm(self.mols):
            J28_Piperazine_Count.append(
                self._count_unique_substruct_matches(mol, piperazine_pattern)
            )

        return J28_Piperazine_Count

    def get_J29_Indole_Count(self):
        J29_Indole_Count = []
        indole_pattern = self._mol_from_smarts('c1ccc2nccc2c1')

        for mol in tqdm(self.mols):
            J29_Indole_Count.append(
                self._count_unique_substruct_matches(mol, indole_pattern)
            )

        return J29_Indole_Count

    def get_J30_Pyrrolidine_Count(self):
        J30_Pyrrolidine_Count = []
        pyrrolidine_pattern = self._mol_from_smarts(
            '[NX3;R]1[#6X4][#6X4][#6X4][#6X4]1'
        )

        for mol in tqdm(self.mols):
            J30_Pyrrolidine_Count.append(
                self._count_unique_substruct_matches(mol, pyrrolidine_pattern)
            )

        return J30_Pyrrolidine_Count

    def get_J31_Pyridazine_Count(self):
        J31_Pyridazine_Count = []
        pyridazine_pattern = self._mol_from_smarts('c1ccnnc1')

        for mol in tqdm(self.mols):
            J31_Pyridazine_Count.append(
                self._count_unique_substruct_matches(mol, pyridazine_pattern)
            )

        return J31_Pyridazine_Count

    def get_J32_Imidazole_Count(self):
        J32_Imidazole_Count = []
        imidazole_pattern = self._mol_from_smarts('c1ncc[nH,nX3]1')

        for mol in tqdm(self.mols):
            J32_Imidazole_Count.append(
                self._count_unique_substruct_matches(mol, imidazole_pattern)
            )

        return J32_Imidazole_Count

    def get_J33_Cyclohexane_Count(self):
        J33_Cyclohexane_Count = []
        cyclohexane_pattern = self._mol_from_smarts(
            '[#6X4]1[#6X4][#6X4][#6X4][#6X4][#6X4]1'
        )

        for mol in tqdm(self.mols):
            J33_Cyclohexane_Count.append(
                self._count_unique_substruct_matches(mol, cyclohexane_pattern)
            )

        return J33_Cyclohexane_Count

    def get_J34_Pyrazole_Count(self):
        J34_Pyrazole_Count = []
        pyrazole_pattern = self._mol_from_smarts('c1cc[nH,nX3]n1')

        for mol in tqdm(self.mols):
            J34_Pyrazole_Count.append(
                self._count_unique_substruct_matches(mol, pyrazole_pattern)
            )

        return J34_Pyrazole_Count

    def get_J35_Cyclopropane_Count(self):
        J35_Cyclopropane_Count = []
        cyclopropane_pattern = self._mol_from_smarts('[#6X4]1[#6X4][#6X4]1')

        for mol in tqdm(self.mols):
            J35_Cyclopropane_Count.append(
                self._count_unique_substruct_matches(mol, cyclopropane_pattern)
            )

        return J35_Cyclopropane_Count

    def get_J36_Quinoline_Count(self):
        J36_Quinoline_Count = []
        quinoline_pattern = self._mol_from_smarts('c1ccc2ncccc2c1')

        for mol in tqdm(self.mols):
            J36_Quinoline_Count.append(
                self._count_unique_substruct_matches(mol, quinoline_pattern)
            )

        return J36_Quinoline_Count

    def get_J37_Thiazole_Count(self):
        J37_Thiazole_Count = []
        thiazole_pattern = self._mol_from_smarts('c1scnc1')

        for mol in tqdm(self.mols):
            J37_Thiazole_Count.append(
                self._count_unique_substruct_matches(mol, thiazole_pattern)
            )

        return J37_Thiazole_Count

    def get_J38_Naphthalene_Count(self):
        J38_Naphthalene_Count = []
        naphthalene_pattern = self._mol_from_smarts('c1ccc2ccccc2c1')

        for mol in tqdm(self.mols):
            J38_Naphthalene_Count.append(
                self._count_unique_substruct_matches(mol, naphthalene_pattern)
            )

        return J38_Naphthalene_Count

    def get_J39_Morpholine_Count(self):
        J39_Morpholine_Count = []
        morpholine_pattern = self._mol_from_smarts(
            '[NX3;R]1[#6X4][#6X4][OX2;R][#6X4][#6X4]1'
        )

        for mol in tqdm(self.mols):
            J39_Morpholine_Count.append(
                self._count_unique_substruct_matches(mol, morpholine_pattern)
            )

        return J39_Morpholine_Count

    def get_J40_Thiophene_Count(self):
        J40_Thiophene_Count = []
        thiophene_pattern = self._mol_from_smarts('c1ccsc1')

        for mol in tqdm(self.mols):
            J40_Thiophene_Count.append(
                self._count_unique_substruct_matches(mol, thiophene_pattern)
            )

        return J40_Thiophene_Count

    def get_J41_Tetrahydropyran_Count(self):
        J41_Tetrahydropyran_Count = []
        tetrahydropyran_pattern = self._mol_from_smarts(
            '[OX2;R]1[#6X4][#6X4][#6X4][#6X4][#6X4]1'
        )

        for mol in tqdm(self.mols):
            J41_Tetrahydropyran_Count.append(
                self._count_unique_substruct_matches(mol, tetrahydropyran_pattern)
            )

        return J41_Tetrahydropyran_Count

    def get_J42_Benzimidazole_Count(self):
        J42_Benzimidazole_Count = []
        benzimidazole_pattern = self._mol_from_smarts(
            'c1ccc2[nH,nX3]cnc2c1'
        )

        for mol in tqdm(self.mols):
            J42_Benzimidazole_Count.append(
                self._count_unique_substruct_matches(mol, benzimidazole_pattern)
            )

        return J42_Benzimidazole_Count

    def get_J43_Triazole_124_Count(self):
        J43_Triazole_124_Count = []
        triazole_124_pattern = self._mol_from_smarts('n1cnnc1')

        for mol in tqdm(self.mols):
            J43_Triazole_124_Count.append(
                self._count_unique_substruct_matches(mol, triazole_124_pattern)
            )

        return J43_Triazole_124_Count

    def get_J44_Tetrahydrofuran_Count(self):
        J44_Tetrahydrofuran_Count = []
        tetrahydrofuran_pattern = self._mol_from_smarts(
            '[OX2;R]1[#6X4][#6X4][#6X4][#6X4]1'
        )

        for mol in tqdm(self.mols):
            J44_Tetrahydrofuran_Count.append(
                self._count_unique_substruct_matches(mol, tetrahydrofuran_pattern)
            )

        return J44_Tetrahydrofuran_Count
    

    def calculate_all_group_j(self):
        """Calculate all Group J descriptors and return as a DataFrame"""
        results = pd.DataFrame({
          "J01_PAINS_Count": self.get_J01_PAINS_Count(),
          "J02_Brenk_Count": self.get_J02_Brenk_Count(),
          "J03_NIH_Count": self.get_J03_NIH_Count(),
          "J04_Alkyl_Group_Count": self.get_J04_Alkyl_Group_Count(),
          "J05_Ether_Count": self.get_J05_Ether_Count(),
          "J06_Tertiary_Amine_Count": self.get_J06_Tertiary_Amine_Count(),
          "J07_Secondary_Amine_Count": self.get_J07_Secondary_Amine_Count(),
          "J08_Aliphatic_Alcohol_Count": self.get_J08_Aliphatic_Alcohol_Count(),
          "J09_Carboxylic_Acid_Count": self.get_J09_Carboxylic_Acid_Count(),
          "J10_Aromatic_Carbonyl_Count": self.get_J10_Aromatic_Carbonyl_Count(),
          "J11_Aromatic_Hydroxyl_Count": self.get_J11_Aromatic_Hydroxyl_Count(),
          "J12_Sulfonamide_Count": self.get_J12_Sulfonamide_Count(),
          "J13_Aromatic_Amine_Count": self.get_J13_Aromatic_Amine_Count(),
          "J14_Aliphatic_Amine_Count": self.get_J14_Aliphatic_Amine_Count(),
          "J15_Ester_Count": self.get_J15_Ester_Count(),
          "J16_Alkene_Count": self.get_J16_Alkene_Count(),
          "J17_Ketone_Count": self.get_J17_Ketone_Count(),
          "J18_Urea_Count": self.get_J18_Urea_Count(),
          "J19_Thioether_Count": self.get_J19_Thioether_Count(),
          "J20_Nitrile_Count": self.get_J20_Nitrile_Count(),
          "J21_Carbamate_Count": self.get_J21_Carbamate_Count(),
          "J22_Sulfone_Count": self.get_J22_Sulfone_Count(),
          "J23_Guanidine_Count": self.get_J23_Guanidine_Count(),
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
          "J44_Tetrahydrofuran_Count": self.get_J44_Tetrahydrofuran_Count()
          })
        return results