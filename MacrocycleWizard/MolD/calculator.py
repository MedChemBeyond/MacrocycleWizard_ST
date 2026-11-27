"""Calculator.py"""
import pandas as pd
from tqdm import tqdm

# 使用相对导入
from .basic.GroupA import GroupA
from .specific.GroupB import GroupB
from .specific.GroupC import GroupC
from .specific.GroupD import GroupD
from .specific.GroupE import GroupE
from .specific.GroupF import GroupF
from .specific.GroupG import GroupG
from .general.GroupH import GroupH
from .general.GroupI import GroupI
from .general.GroupJ import GroupJ
from .general.GroupK import GroupK



class MolCalculator:
    def __init__(self, smiles_list):
        self.groupa = GroupA(smiles_list)
        self.groupb = GroupB(smiles_list)
        self.groupc = GroupC(smiles_list)
        self.groupd = GroupD(smiles_list)
        self.groupe = GroupE(smiles_list)
        self.groupf = GroupF(smiles_list)  
        self.groupg = GroupG(smiles_list)
        self.grouph = GroupH(smiles_list)
        self.groupi = GroupI(smiles_list)
        self.groupj = GroupJ(smiles_list)
        self.groupk = GroupK(smiles_list)

    def calculate_all(self):
        result_df = pd.DataFrame({
        
          "A01_Molecular_Weight": self.groupa.get_A01_Molecular_Weight(),
          "A02_cLogP": self.groupa.get_A02_cLogP(),
          "A03_Hydrogen_Bond_Donor_Count": self.groupa.get_A03_Hydrogen_Bond_Donor_Count(),
          "A04_Hydrogen_Bond_Acceptor_Count": self.groupa.get_A04_Hydrogen_Bond_Acceptor_Count(),
          "A05_TPSA": self.groupa.get_A05_TPSA(),
          "A06_Rotatable_Bond_Count": self.groupa.get_A06_Rotatable_Bond_Count(),
          "A07_Macrocycle_Ring_Size": self.groupa.get_A07_Macrocycle_Ring_Size(),
          "A08_Kier_Index": self.groupa.get_A08_Kier_Index(),

          "B01_Normalised_Ring_Ratio": self.groupb.get_B01_Normalised_Ring_Ratio(),
          "B02_Macrocycle_Fsp3_Ratio": self.groupb.get_B02_Macrocycle_Fsp3_Ratio(),
          "B03_Ring_Chiral_Centre_Normalised": self.groupb.get_B03_Ring_Chiral_Centre_Normalised(),
          "B04_Ring_Complexity_Carbon": self.groupb.get_B04_Ring_Complexity_Carbon(),
          "B05_Ring_Complexity_Heteroatom": self.groupb.get_B05_Ring_Complexity_Heteroatom(),
          "B06_Macrocycle_Amide_Ratio": self.groupb.get_B06_Macrocycle_Amide_Ratio(),
          "B07_Other_Macrocycle_Count": self.groupb.get_B07_Other_Macrocycle_Count(),
          "B08_Macrocycle_Exocyclic_Atom_Count": self.groupb.get_B08_Macrocycle_Exocyclic_Atom_Count(),

          "C01_Ring_Heteroatom_Ratio": self.groupc.get_C01_Ring_Heteroatom_Ratio(),
          "C02_Ring_Oxygen_Ratio": self.groupc.get_C02_Ring_Oxygen_Ratio(),
          "C03_Ring_Nitrogen_Ratio": self.groupc.get_C03_Ring_Nitrogen_Ratio(),
          "C04_Ring_Sulfur_Ratio": self.groupc.get_C04_Ring_Sulfur_Ratio(),
          "C05_Ring_Nitrogen_to_Oxygen_Ratio": self.groupc.get_C05_Ring_Nitrogen_to_Oxygen_Ratio(),
          "C06_Free_Amide_Count": self.groupc.get_C06_Free_Amide_Count(),
          "C07_Substituent_Amide_Count": self.groupc.get_C07_Substituent_Amide_Count(),
          "C08_Overall_Amide_Count": self.groupc.get_C08_Overall_Amide_Count(),
          "C09_Macrocycle_Free_Amide_Ratio": self.groupc.get_C09_Macrocycle_Free_Amide_Ratio(),



          "D01_Substituent_Fsp3_Ratio": self.groupd.get_D01_Substituent_Fsp3_Ratio(),
          "D02_Substituent_Flexibility_Ratio": self.groupd.get_D02_Substituent_Flexibility_Ratio(),
          "D03_Fragment_Rigid_Bond": self.groupd.get_D03_Fragment_Rigid_Bond(),
          "D04_Large_Substituent_Count": self.groupd.get_D04_Large_Substituent_Count(),
          "D05_Small_Substituent_Count": self.groupd.get_D05_Small_Substituent_Count(),
          "D06_Normalised_Substituent_Heavy_Atom": self.groupd.get_D06_Normalised_Substituent_Heavy_Atom(),
          "D07_Normalised_Substituent_to_Macrocycle_Ring_Size": self.groupd.get_D07_Normalised_Substituent_to_Macrocycle_Ring_Size(),
          "D08_Normalised_Peripheral_to_Macrocycle_Ring_Size": self.groupd.get_D08_Normalised_Peripheral_to_Macrocycle_Ring_Size(),
          "D09_Max_Substituent_Size": self.groupd.get_D09_Max_Substituent_Size(),
          "D10_Min_Substituent_Size": self.groupd.get_D10_Min_Substituent_Size(),
          "D11_Mean_Substituent_Size": self.groupd.get_D11_Mean_Substituent_Size(),
          "D12_Substituent_Size_Standard_Deviation": self.groupd.get_D12_Substituent_Size_Standard_Deviation(),
          "D13_Substituent_Size_Coefficient_of_Variation": self.groupd.get_D13_Substituent_Size_Coefficient_of_Variation(),
          "D14_Max_Pair_Spacing": self.groupd.get_D14_Max_Pair_Spacing(),
          "D15_Min_Pair_Spacing": self.groupd.get_D15_Min_Pair_Spacing(),
          "D16_Mean_Pair_Spacing": self.groupd.get_D16_Mean_Pair_Spacing(),
          "D17_Pair_Spacing_Standard_Deviation": self.groupd.get_D17_Pair_Spacing_Standard_Deviation(),
          "D18_Pair_Spacing_Coefficient_of_Variation": self.groupd.get_D18_Pair_Spacing_Coefficient_of_Variation(),


          "E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio": self.groupe.get_E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio(),
          "E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio": self.groupe.get_E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio(),
          "E03_Substituent_N_to_O_Ratio": self.groupe.get_E03_Substituent_N_to_O_Ratio(),
          "E04_Peripheral_N_to_O_Ratio": self.groupe.get_E04_Peripheral_N_to_O_Ratio(),
          "E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio": self.groupe.get_E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio(),
          "E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio": self.groupe.get_E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio(),
          "E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio": self.groupe.get_E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio(),
          "E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio": self.groupe.get_E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio(),
          "E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio": self.groupe.get_E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio(),
          "E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio": self.groupe.get_E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio(),
          "E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio": self.groupe.get_E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio(),
          "E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio": self.groupe.get_E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio(),
          "E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio": self.groupe.get_E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio(),
          "E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio": self.groupe.get_E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio(),
          "E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio": self.groupe.get_E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio(),
          "E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio": self.groupe.get_E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio(),



          "F01_Spiro_Atom_in_Macrocycle_Ring_Ratio": self.groupf.get_F01_Spiro_Atom_in_Macrocycle_Ring_Ratio(),
          "F02_Fused_Bond_in_Macrocycle_Ring_Ratio": self.groupf.get_F02_Fused_Bond_in_Macrocycle_Ring_Ratio(),
          "F03_Bridgehead_Atom_in_Macrocycle_Ring_Ratio": self.groupf.get_F03_Bridgehead_Atom_in_Macrocycle_Ring_Ratio(),
          "F04_Bridge_Ring_in_Macrocycle_Ring_Ratio": self.groupf.get_F04_Bridge_Ring_in_Macrocycle_Ring_Ratio(),
          "F05_Bridge_Atom_in_Macrocycle_Ring_Ratio": self.groupf.get_F05_Bridge_Atom_in_Macrocycle_Ring_Ratio(),
          "F06_Restricted_Bond_in_Macrocycle_Ring_Ratio": self.groupf.get_F06_Restricted_Bond_in_Macrocycle_Ring_Ratio(),

          "G01_Weiner_Ring": self.groupg.get_G01_Weiner_Ring(),
          "G02_Harary_Ring": self.groupg.get_G02_Harary_Ring(),
          "G03_Balaban_Ring": self.groupg.get_G03_Balaban_Ring(),
          "G04_BertzCT_Ring": self.groupg.get_G04_BertzCT_Ring(),
          "G05_Xu_Ring": self.groupg.get_G05_Xu_Ring(), 

          "H01_Heavy_Atom_Count": self.grouph.get_H01_Heavy_Atom_Count(),
          "H02_Carbon_Atom_Count": self.grouph.get_H02_Carbon_Atom_Count(),
          "H03_Exocyclic_Atom_Count": self.grouph.get_H03_Exocyclic_Atom_Count(),
          "H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count": self.grouph.get_H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count(),
          "H05_Atom_in_Conjugated_Ring_Count": self.grouph.get_H05_Atom_in_Conjugated_Ring_Count(),
          "H06_Bond_Count": self.grouph.get_H06_Bond_Count(),
          "H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count": self.grouph.get_H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count(),
          "H08_Ring_Count": self.grouph.get_H08_Ring_Count(),
          "H09_Aromatic_Ring_Count": self.grouph.get_H09_Aromatic_Ring_Count(),
          "H10_Hetero_Ring_Count": self.grouph.get_H10_Hetero_Ring_Count(),
          "H11_Simple_Ring_Count": self.grouph.get_H11_Simple_Ring_Count(),
          "H12_Ring_System_Count": self.grouph.get_H12_Ring_System_Count(),
          "H13_Charged_Atom_Count": self.grouph.get_H13_Charged_Atom_Count(),
          "H14_Net_Charge": self.grouph.get_H14_Net_Charge(),
          "H15_Carbon_SP3_Hybridisation_Ratio": self.grouph.get_H15_Carbon_SP3_Hybridisation_Ratio(),
          "H16_Chiral_Centre_to_Heavy_Atom_Ratio": self.grouph.get_H16_Chiral_Centre_to_Heavy_Atom_Ratio(),
          "H17_Degree_of_Unsaturation_Index": self.grouph.get_H17_Degree_of_Unsaturation_Index(),
          "H18_Hydrophilic_Index": self.grouph.get_H18_Hydrophilic_Index(),
        


          "I01_Heteroatom_to_Heavy_Atom_Ratio": self.groupi.get_I01_Heteroatom_to_Heavy_Atom_Ratio(),
          "I02_Total_N_to_O_Ratio": self.groupi.get_I02_Total_N_to_O_Ratio(),
          "I03_Total_Oxygen_to_Heavy_Atom_Ratio": self.groupi.get_I03_Total_Oxygen_to_Heavy_Atom_Ratio(),
          "I04_Total_Nitrogen_to_Heavy_Atom_Ratio": self.groupi.get_I04_Total_Nitrogen_to_Heavy_Atom_Ratio(),
          "I05_Total_Sulfur_to_Heavy_Atom_Ratio": self.groupi.get_I05_Total_Sulfur_to_Heavy_Atom_Ratio(),
          "I06_Total_Phosphorus_to_Heavy_Atom_Ratio": self.groupi.get_I06_Total_Phosphorus_to_Heavy_Atom_Ratio(),
          "I07_Other_Heteroatom_to_Heavy_Atom_Ratio": self.groupi.get_I07_Other_Heteroatom_to_Heavy_Atom_Ratio(),
          "I08_Heteroatom_with_More_than_Two_Connections_Count": self.groupi.get_I08_Heteroatom_with_More_than_Two_Connections_Count(),
          "I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count": self.groupi.get_I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count(),
          "I10_Bond_Connecting_Two_Heteroatoms_Count": self.groupi.get_I10_Bond_Connecting_Two_Heteroatoms_Count(),
          "I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count": self.groupi.get_I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count(),


          "J01_PAINS_Count": self.groupj.get_J01_PAINS_Count(),
          "J02_Brenk_Count": self.groupj.get_J02_Brenk_Count(),
          "J03_NIH_Count": self.groupj.get_J03_NIH_Count(),
          "J04_Alkyl_Group_Count": self.groupj.get_J04_Alkyl_Group_Count(),
          "J05_Ether_Count": self.groupj.get_J05_Ether_Count(),
          "J06_Tertiary_Amine_Count": self.groupj.get_J06_Tertiary_Amine_Count(),
          "J07_Secondary_Amine_Count": self.groupj.get_J07_Secondary_Amine_Count(),
          "J08_Aliphatic_Alcohol_Count": self.groupj.get_J08_Aliphatic_Alcohol_Count(),
          "J09_Carboxylic_Acid_Count": self.groupj.get_J09_Carboxylic_Acid_Count(),
          "J10_Aromatic_Carbonyl_Count": self.groupj.get_J10_Aromatic_Carbonyl_Count(),
          "J11_Aromatic_Hydroxyl_Count": self.groupj.get_J11_Aromatic_Hydroxyl_Count(),
          "J12_Sulfonamide_Count": self.groupj.get_J12_Sulfonamide_Count(),
          "J13_Aromatic_Amine_Count": self.groupj.get_J13_Aromatic_Amine_Count(),
          "J14_Aliphatic_Amine_Count": self.groupj.get_J14_Aliphatic_Amine_Count(),
          "J15_Ester_Count": self.groupj.get_J15_Ester_Count(),
          "J16_Alkene_Count": self.groupj.get_J16_Alkene_Count(),
          "J17_Ketone_Count": self.groupj.get_J17_Ketone_Count(),
          "J18_Urea_Count": self.groupj.get_J18_Urea_Count(),
          "J19_Thioether_Count": self.groupj.get_J19_Thioether_Count(),
          "J20_Nitrile_Count": self.groupj.get_J20_Nitrile_Count(),
          "J21_Carbamate_Count": self.groupj.get_J21_Carbamate_Count(),
          "J22_Sulfone_Count": self.groupj.get_J22_Sulfone_Count(),
          "J23_Guanidine_Count": self.groupj.get_J23_Guanidine_Count(),
          "J24_Pyranose_Count": self.groupj.get_J24_Pyranose_Count(),
          "J25_Benzene_Count": self.groupj.get_J25_Benzene_Count(),
          "J26_Pyridine_Count": self.groupj.get_J26_Pyridine_Count(),
          "J27_Piperidine_Count": self.groupj.get_J27_Piperidine_Count(),
          "J28_Piperazine_Count": self.groupj.get_J28_Piperazine_Count(),
          "J29_Indole_Count": self.groupj.get_J29_Indole_Count(),
          "J30_Pyrrolidine_Count": self.groupj.get_J30_Pyrrolidine_Count(),
          "J31_Pyridazine_Count": self.groupj.get_J31_Pyridazine_Count(),
          "J32_Imidazole_Count": self.groupj.get_J32_Imidazole_Count(),
          "J33_Cyclohexane_Count": self.groupj.get_J33_Cyclohexane_Count(),
          "J34_Pyrazole_Count": self.groupj.get_J34_Pyrazole_Count(),
          "J35_Cyclopropane_Count": self.groupj.get_J35_Cyclopropane_Count(),
          "J36_Quinoline_Count": self.groupj.get_J36_Quinoline_Count(),
          "J37_Thiazole_Count": self.groupj.get_J37_Thiazole_Count(),
          "J38_Naphthalene_Count": self.groupj.get_J38_Naphthalene_Count(),
          "J39_Morpholine_Count": self.groupj.get_J39_Morpholine_Count(),
          "J40_Thiophene_Count": self.groupj.get_J40_Thiophene_Count(),
          "J41_Tetrahydropyran_Count": self.groupj.get_J41_Tetrahydropyran_Count(),
          "J42_Benzimidazole_Count": self.groupj.get_J42_Benzimidazole_Count(),
          "J43_Triazole_124_Count": self.groupj.get_J43_Triazole_124_Count(),
          "J44_Tetrahydrofuran_Count": self.groupj.get_J44_Tetrahydrofuran_Count(),
          
          "K01_Weiner": self.groupk.get_K01_Weiner(),
          "K02_Harary": self.groupk.get_K02_Harary(),
          "K03_Balaban": self.groupk.get_K03_Balaban(),
          "K04_BertzCT": self.groupk.get_K04_BertzCT(),
          "K05_Xu": self.groupk.get_K05_Xu(),
          "K06_Petitjean": self.groupk.get_K06_Petitjean(),
          "K07_Zagreb1": self.groupk.get_K07_Zagreb1(),
          "K08_Zagreb2": self.groupk.get_K08_Zagreb2(),

        }

        )
        return result_df
    
