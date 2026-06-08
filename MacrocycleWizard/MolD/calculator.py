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
          "A01_Molecular_Weight": self.groupa.get_A01_molecular_weight(),
          "A02_cLogP": self.groupa.get_A02_cLogP(),
          "A03_Num_H_Donors": self.groupa.get_A03_Num_H_donors(),
          "A04_Num_H_Acceptors": self.groupa.get_A04_Num_H_Acceptors(),
          "A05_TPSA": self.groupa.get_A05_TPSA(),
          "A06_Num_Rotatable_Bonds": self.groupa.get_A06_Num_Rotatable_Bonds(),
          "A07_Macrocycle_Ring_Size": self.groupa.get_A07_macrocycle_ring_size(),
          "A08_Kier_Index": self.groupa.get_A08_Kier_index(),

          "B01_Normalised_Ring_Size": self.groupb.get_B01_Normalised_Ring_Size(),
          "B02_Macrocycle_Fsp3": self.groupb.get_B02_Macrocycle_Fsp3(),
          "B03_Ring_Chiral_Centers_Normalised": self.groupb.get_B03_Ring_Chiral_Centers_Normalised(),
          "B04_rComplxC": self.groupb.get_B04_rComplxC(),
          "B05_rComplxHet": self.groupb.get_B05_rComplxHet(),
          "B06_Macrocycle_Amide_Ratio": self.groupb.get_B06_macrocycle_amide_ratio(),
          "B07_Num_Other_Macrocycle": self.groupb.get_B07_Num_Other_Macrocycle(),
          "B08_Num_Exocyclic_Atom": self.groupb.get_B08_Num_Macrocycle_Exocyclic_Atom(),

          "C01_Ring_Hetero_Normalised": self.groupc.get_C01_Ring_Hetero_Normalised(),
          "C02_Ring_Oxygens_Normalised": self.groupc.get_C02_Ring_Oxygens_Normalised(),
          "C03_Ring_Nitrogens_Normalised": self.groupc.get_C03_Ring_Nitrogens_Normalised(),
          "C04_Ring_Sulfurs_Normalised": self.groupc.get_C04_Ring_Sulfurs_Normalised(),
          "C05_Ring_Nitrogens_over_Oxygens": self.groupc.get_C05_Ring_Nitrogens_over_Oxygens(),
          "C06_Free_Amide_Count": self.groupc.get_C06_free_amide_count(),
          "C07_Sub_Amide_Count": self.groupc.get_C07_sub_amide_count(),
          "C08_Overall_Amide_Count": self.groupc.get_C08_overall_amide_count(),
          "C09_Macrocycle_Free_Amide_Ratio": self.groupc.get_C09_macrocycle_free_amide_ratio(),

          "D01_Substituent_Fsp3": self.groupd.get_D01_Substituent_Fsp3(),
          "D02_Sub_Flexibility_Fraction": self.groupd.get_D02_Sub_Flexibility_Fraction(),
          "D03_Frag_RigidB": self.groupd.get_D03_Frag_RigidB(),
          "D04_Num_Large_Substituents": self.groupd.get_D04_Num_Large_Substituents(),
          "D05_Num_Small_Substituents": self.groupd.get_D05_Num_Small_Substituents(),
          "D06_Normalised_Sub_HA": self.groupd.get_D06_Normalised_Sub_HA(),
          "D07_Normalised_Num_Sub_MRS": self.groupd.get_D07_Normalised_Num_Sub_MRS(),
          "D08_Normalised_Num_Periph_MRS": self.groupd.get_D08_Normalised_Num_Periph_MRS(),
          "D09_Max_Substituent_Size": self.groupd.get_D09_Max_Substituent_Size(),
          "D10_Min_Substituent_Size": self.groupd.get_D10_Min_Substituent_Size(),
          "D11_Mean_Substituent_Size": self.groupd.get_D11_Mean_Substituent_Size(),
          "D12_Substituent_Size_StdDev": self.groupd.get_D12_Substituent_Size_StdDev(),
          "D13_Substituent_Size_CV": self.groupd.get_D13_Substituent_Size_CV(),
          "D09_Max_Substituent_Size": self.groupd.get_D09_Max_Substituent_Size(),
          "D10_Min_Substituent_Size": self.groupd.get_D10_Min_Substituent_Size(),
          "D11_Mean_Substituent_Size": self.groupd.get_D11_Mean_Substituent_Size(),
          "D12_Substituent_Size_StdDev": self.groupd.get_D12_Substituent_Size_StdDev(),
          "D13_Substituent_Size_CV": self.groupd.get_D13_Substituent_Size_CV(),
          "D14_Max_Pair_Spacing": self.groupd.get_D14_Max_Pair_Spacing(),
          "D15_Min_Pair_Spacing": self.groupd.get_D15_Min_Pair_Spacing(),
          "D16_Mean_Pair_Spacing": self.groupd.get_D16_Mean_Pair_Spacing(),
          "D17_Pair_Spacing_StdDev": self.groupd.get_D17_Pair_Spacing_Standard_Deviation(),
          "D18_Pair_Spacing_CV": self.groupd.get_D18_Pair_Spacing_Coefficient_of_Variation(),

          "E01_SubHetero_over_SubHA": self.groupe.get_E01_SubHetero_over_SubHA(),
          "E02_PeriphHetero_over_PeriphHA": self.groupe.get_E02_PeriphHetero_over_PeriphHA(),
          "E03_Ratio_Sub_N_to_O": self.groupe.get_E03_Ratio_Sub_N_to_O(),
          "E04_Ratio_Periph_N_to_O": self.groupe.get_E04_Ratio_Periph_N_to_O(),
          "E05_SubO_over_SubHA": self.groupe.get_E05_SubO_over_SubHA(),
          "E06_PeriphO_over_PeriphHA": self.groupe.get_E06_PeriphO_over_PeriphHA(),
          "E07_SubN_over_SubHA": self.groupe.get_E07_SubN_over_SubHA(),
          "E08_PeriphN_over_PeriphHA": self.groupe.get_E08_PeriphN_over_PeriphHA(),
          "E09_SubP_over_SubHA": self.groupe.get_E09_SubP_over_SubHA(),
          "E10_PeriphP_over_PeriphHA": self.groupe.get_E10_PeriphP_over_PeriphHA(),
          "E11_SubS_over_SubHA": self.groupe.get_E11_SubS_over_SubHA(),
          "E12_PeriphS_over_PeriphHA": self.groupe.get_E12_PeriphS_over_PeriphHA(),
          "E13_SubF_over_SubHA": self.groupe.get_E13_SubF_over_SubHA(),
          "E14_PeriphF_over_PeriphHA": self.groupe.get_E14_PeriphF_over_PeriphHA(),
          "E15_SubCl_over_SubHA": self.groupe.get_E15_SubCl_over_SubHA(),
          "E16_PeriphCl_over_PeriphHA": self.groupe.get_E16_PeriphCl_over_PeriphHA(),

          "F01_Spiro_atom_Normalised": self.groupf.get_F01_Spiro_atom_Normalised(),
          "F02_Fused_bond_Normalised": self.groupf.get_F02_Fused_bond_Normalised(),
          "F03_Bridgehead_atoms_Normalised": self.groupf.get_F03_Bridgehead_atoms_Normalised(),
          "F04_Bridge_Rings_Normalised": self.groupf.get_F04_Bridge_Rings_Normalised(),
          "F05_Bridge_Atoms_Normalised": self.groupf.get_F05_Bridge_Atoms_Normalised(),
          "F06_Restricted_Fraction": self.groupf.get_F06_Restricted_Fraction(),

          "G01_Weiner_Ring": self.groupg.get_G01_Weiner_Ring(),
          "G02_Harary_Ring": self.groupg.get_G02_Harary_Ring(),
          "G03_Balaban_Ring": self.groupg.get_G03_Balaban_Ring(),
          "G04_BertzCT_Ring": self.groupg.get_G04_BertzCT_Ring(),
          "G05_Xu_Ring": self.groupg.get_G05_Xu_Ring(), 

          "H01_heavy_atom_count": self.grouph.get_H01_heavy_atom_count(),
          "H02_Num_Carbon_Atoms": self.grouph.get_H02_Num_Carbon_Atoms(),
          "H03_Num_Exocyclic_Atoms": self.grouph.get_H03_Num_Exocyclic_Atoms(),
          "H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections": self.grouph.get_H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections(),
          "H05_Num_atoms_in_conjugated_rings": self.grouph.get_H05_Num_atoms_in_conjugated_rings(),
          "H06_Num_bonds": self.grouph.get_H06_Num_bonds(),
          "H07_Num_bonds_with_at_least_three_connections_on_both_atoms": self.grouph.get_H07_Num_bonds_with_at_least_three_connections_on_both_atoms(),
          "H08_num_of_rings": self.grouph.get_H08_num_of_rings(),
          "H09_num_of_aromatic_rings": self.grouph.get_H09_num_of_aromatic_rings(),
          "H10_Num_of_Hetero_Rings": self.grouph.get_H10_Num_of_Hetero_Rings(),
          "H11_Num_Simple_Rings": self.grouph.get_H11_Num_Simple_Rings(),
          "H12_Num_Ring_Systems": self.grouph.get_H12_Num_Ring_Systems(),
          "H13_Num_Charged_Atoms": self.grouph.get_H13_Num_Charged_Atoms(),
          "H14_Net_Charge": self.grouph.get_H14_Net_Charge(),
          "H15_fraction_sp3_carbons": self.grouph.get_H15_fraction_sp3_carbons(),
          "H16_Chiral_Centers_Normalised": self.grouph.get_H16_Chiral_Centers_Normalised(),
          "H17_Degree_of_Unsaturation": self.grouph.get_H17_Degree_of_Unsaturation(),
          "H18_Hydrophilic_index": self.grouph.get_H18_Hydrophilic_index(), 

          "I01_Heteroatoms_Normalised": self.groupi.get_I01_Heteroatoms_Normalised(),
          "I02_Ratio_Total_N_to_O": self.groupi.get_I02_Ratio_Total_N_to_O(),
          "I03_Total_Oxygens_Normalised": self.groupi.get_I03_Total_Oxygens_Normalised(),
          "I04_Total_Nitrogens_Normalised": self.groupi.get_I04_Total_Nitrogens_Normalised(),
          "I05_Total_Sulfurs_Normalised": self.groupi.get_I05_Total_Sulfurs_Normalised(),
          "I06_Total_Phosphorus_Normalised": self.groupi.get_I06_Total_Phosphorus_Normalised(),
          "I07_Num_Other_Heteroatom_Normalised": self.groupi.get_I07_Num_Other_Heteroatom_Normalised(),
          "I08_Num_heteroatoms_with_more_than_two_connections": self.groupi.get_I08_Num_heteroatoms_with_more_than_two_connections(),
          "I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms": self.groupi.get_I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms(),
          "I10_Num_bonds_connecting_two_heteroatoms": self.groupi.get_I10_Num_bonds_connecting_two_heteroatoms(),
          "I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom": self.groupi.get_I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom(),

          "J01_PAINS_Count": self.groupj.get_J01_PAINS_Count(),
          "J02_Brenk_Count": self.groupj.get_J02_Brenk_Count(),
          "J03_NIH_Count": self.groupj.get_J03_NIH_Count(),
          "J04_Num_Alkyl_Groups": self.groupj.get_J04_Num_Alkyl_Groups(),
          "J05_Num_ethers": self.groupj.get_J05_Num_ethers(),
          "J06_Num_tertiary_amines": self.groupj.get_J06_Num_tertiary_amines(),
          "J07_Num_secondary_amines": self.groupj.get_J07_Num_secondary_amines(),
          "J08_Num_aliphatic_alcohols": self.groupj.get_J08_Num_aliphatic_alcohols(),
          "J09_Num_carboxylic_acids": self.groupj.get_J09_Num_carboxylic_acids(),
          "J10_Num_aromatic_carbonyls": self.groupj.get_J10_Num_aromatic_carbonyls(),
          "J11_Num_aromatic_hydroxyls": self.groupj.get_J11_Num_aromatic_hydroxyls(),
          "J12_Num_sulfonamides": self.groupj.get_J12_Num_sulfonamides(),
          "J13_Num_aromatic_amines": self.groupj.get_J13_Num_aromatic_amines(),
          "J14_Num_aliphatic_amines": self.groupj.get_J14_Num_aliphatic_amines(),
          "J15_Num_esters": self.groupj.get_J15_Num_esters(),
          "J16_Num_alkenes": self.groupj.get_J16_Num_alkenes(),
          "J17_Num_ketones": self.groupj.get_J17_Num_ketones(),
          "J18_Num_ureas": self.groupj.get_J18_Num_ureas(),
          "J19_Num_thioethers": self.groupj.get_J19_Num_thioethers(),
          "J20_Num_nitriles": self.groupj.get_J20_Num_nitriles(),
          "J21_Num_carbamates": self.groupj.get_J21_Num_carbamates(),
          "J22_Num_sulfones": self.groupj.get_J22_Num_sulfones(),
          "J23_Num_guanidines": self.groupj.get_J23_Num_guanidines(),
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
    
