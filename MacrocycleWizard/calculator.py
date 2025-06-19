import pandas as pd
from tqdm import tqdm

# 使用相对导入
from .GroupA import GroupA
from .GroupB import GroupB
from .GroupC import GroupC
from .GroupD import GroupD
from .GroupE import GroupE
from .GroupF import GroupF
from .GroupG import GroupG
from .GroupH import GroupH
from .GroupI import GroupI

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
    def calculate_all(self):
        A01_molecular_weights = self.groupa.get_A01_molecular_weight()
        A02_cLogP = self.groupa.get_A02_cLogP()
        A03_Num_H_donors = self.groupa.get_A03_Num_H_donors()
        A04_Num_H_Acceptors = self.groupa.get_A04_Num_H_Acceptors()
        A05_TPSA = self.groupa.get_A05_TPSA()
        A06_Num_Rotatable_Bonds = self.groupa.get_A06_Num_Rotatable_Bonds()
        A07_ring_sizes = self.groupa.get_A07_macrocycle_ring_size()
        A08_Kier_index = self.groupa.get_A08_Kier_index()
        print("Hooray! 🎉 Group A MolD calculation succeed!!")
        
    ##
        B01_free_amide_counts = self.groupb.get_B01_free_amide_count()
        B02_sub_amide_counts = self.groupb.get_B02_sub_amide_count()
        B03_overall_amide_counts = self.groupb.get_B03_overall_amide_count()
        B04_macrocycle_free_amide_ratios = self.groupb.get_B04_macrocycle_free_amide_ratio()
        B05_macrocycle_amide_ratios = self.groupb.get_B05_macrocycle_amide_ratio()
        B06_Ring_Chiral_Centers_Normalised = self.groupb.get_B06_Ring_Chiral_Centers_Normalised()
        B07_Normalised_Ring_Sizes = self.groupb.get_B07_Normalised_Ring_Size()
        B08_Ring_Heteros_Normalised = self.groupb.get_B08_Ring_Hetero_Normalised()
        B09_Macrocycle_Fsp3 = self.groupb.get_B09_Macrocycle_Fsp3()
        B10_rComplxC = self.groupb.get_B10_rComplxC()
        print("Hooray! 🎉 Group B MolD calculation succeed!!")
    ##
        C01_heavy_atom_counts = self.groupc.get_C01_heavy_atom_count()
        C02_Num_Carbon_Atoms = self.groupc.get_C02_Num_Carbon_Atoms()
        C03_Num_Nitrogen_Atoms = self.groupc.get_C03_Num_Nitrogen_Atoms()
        C04_Num_Oxygen_Atoms = self.groupc.get_C04_Num_Oxygen_Atoms()
        C05_Num_Sulfur_Atoms = self.groupc.get_C05_Num_Sulfur_Atoms()
        C06_Num_Phosphorus_Atoms = self.groupc.get_C06_Num_Phosphorus_Atoms()
        C07_num_rings = self.groupc.get_C07_num_of_rings()
        C08_num_aromatic_rings = self.groupc.get_C08_num_of_aromatic_rings()
        C09_Num_Charged_Atoms = self.groupc.get_C09_Num_Charged_Atoms()
        C10_Net_Charge = self.groupc.get_C10_Net_Charge()
        C11_fraction_sp3_carbons = self.groupc.get_C11_fraction_sp3_carbons()
        C12_Ratio_Total_N_to_Os = self.groupc.get_C12_Ratio_Total_N_to_O()
        C13_Chiral_Centers_Normalised = self.groupc.get_C13_Chiral_Centers_Normalised()
        C14_Heteroatoms_Normalised = self.groupc.get_C14_Heteroatoms_Normalised()
        C15_Degree_of_Unsaturation = self.groupc.get_C15_Degree_of_Unsaturation()
        C16_Hydrophilic_index = self.groupc.get_C16_Hydrophilic_index()
        print("Hooray! 🎉 Group C MolD calculation succeed!!")
    ##
        D01_Num_Large_Substituents = self.groupd.get_D01_Num_Large_Substituents()
        D02_Num_Small_Substituents = self.groupd.get_D02_Num_Small_Substituents()
        D03_Normalised_Sub_HAs = self.groupd.get_D03_Normalised_Sub_HA()
        D04_Normalised_Num_Sub_MRSs = self.groupd.get_D04_Normalised_Num_Sub_MRS()
        D05_Normalised_Num_Periph_MRSs = self.groupd.get_D05_Normalised_Num_Periph_MRS()
        D06_Ratio_Sub_N_to_Os = self.groupd.get_D06_Ratio_Sub_N_to_O()
        D07_Ratio_Periph_N_to_Os = self.groupd.get_D07_Ratio_Periph_N_to_O()
        D08_Substituent_Fsp3 = self.groupd.get_D08_Substituent_Fsp3()
        D09_Max_Substituent_Size = self.groupd.get_D09_Max_Substituent_Size()
        D10_Min_Substituent_Size = self.groupd.get_D10_Min_Substituent_Size()
        D11_Mean_Substituent_Size = self.groupd.get_D11_Mean_Substituent_Size()
        D12_Substituent_Size_StdDev = self.groupd.get_D12_Substituent_Size_StdDev()
        D13_Substituent_Size_CV = self.groupd.get_D13_Substituent_Size_CV() 
        D14_Sub_Flexibility_Fraction = self.groupd.get_D14_Sub_Flexibility_Fraction()
        D15_Sub_RigidB = self.groupd.get_D15_Sub_RigidB()
        D16_Max_Gap_Size = self.groupd.get_D16_Max_Gap_Size()
        D17_Min_Gap_Size = self.groupd.get_D17_Min_Gap_Size()
        D18_Mean_Gap_Size = self.groupd.get_D18_Mean_Gap_Size()
        D19_Gap_Size_StdDev = self.groupd.get_D19_Gap_Size_StdDev()
        D20_Gap_Size_CV = self.groupd.get_D20_Gap_Size_CV()
        print("Hooray! 🎉 Group D MolD calculation succeed!!")
     #
    ##
        E01_Ring_Oxygens_Normalised = self.groupe.get_E01_Ring_Oxygens_Normalised()
        E02_Total_Oxygens_Normalised = self.groupe.get_E02_Total_Oxygens_Normalised()
        E03_Ring_Nitrogens_Normalised = self.groupe.get_E03_Ring_Nitrogens_Normalised()
        E04_Total_Nitrogens_Normalised = self.groupe.get_E04_Total_Nitrogens_Normalised()
        E05_Ring_Sulfurs_Normalised = self.groupe.get_E05_Ring_Sulfurs_Normalised()
        E06_Total_Sulfurs_Normalised = self.groupe.get_E06_Total_Sulfurs_Normalised()
        E07_Ring_Phosphorus_Normalised = self.groupe.get_E07_Ring_Phosphorus_Normalised()
        E08_Total_Phosphorus_Normalised = self.groupe.get_E08_Total_Phosphorus_Normalised()
        E09_Ring_Selenium_Normalised = self.groupe.get_E09_Ring_Selenium_Normalised()
        E10_Total_Selenium_Normalised = self.groupe.get_E10_Total_Selenium_Normalised()
        E11_Ring_Nitrogens_over_Oxygens = self.groupe.get_E11_Ring_Nitrogens_over_Oxygens()
        E12_SubO_over_SubHA = self.groupe.get_E12_SubO_over_SubHA()
        E13_PeriphO_over_PeriphHA = self.groupe.get_E13_PeriphO_over_PeriphHA()
        E14_SubF_over_SubHA = self.groupe.get_E14_SubF_over_SubHA()
        E15_PeriphF_over_PeriphHA = self.groupe.get_E15_PeriphF_over_PeriphHA()
        E16_SubCl_over_SubHA = self.groupe.get_E16_SubCl_over_SubHA()
        E17_PeriphCl_over_PeriphHA = self.groupe.get_E17_PeriphCl_over_PeriphHA()
        E18_SubBr_over_SubHA = self.groupe.get_E18_SubBr_over_SubHA()
        E19_PeriphBr_over_PeriphHA = self.groupe.get_E19_PeriphBr_over_PeriphHA()
        E20_SubN_over_SubHA = self.groupe.get_E20_SubN_over_SubHA()
        E21_PeriphN_over_PeriphHA = self.groupe.get_E21_PeriphN_over_PeriphHA()
        E22_SubP_over_SubHA = self.groupe.get_E22_SubP_over_SubHA()
        E23_PeriphP_over_PeriphHA = self.groupe.get_E23_PeriphP_over_PeriphHA()
        E24_SubSe_over_SubHA = self.groupe.get_E24_SubSe_over_SubHA()
        E25_PeriphSe_over_PeriphHA = self.groupe.get_E25_PeriphSe_over_PeriphHA()
        E26_SubHetero_over_SubHA = self.groupe.get_E26_SubHetero_over_SubHA()
        E27_PeriphHetero_over_PeriphHA = self.groupe.get_E27_PeriphHetero_over_PeriphHA()
        E28_rComplxHet = self.groupe.get_E28_rComplxHet()
        print("Hooray! 🎉 Group E MolD calculation succeed!!")
    # Group F
        F01_Num_Secondary_or_Tertiary_Amides = self.groupf.get_F01_Num_secondary_or_tertiary_amides()
        F02_Num_Ethers = self.groupf.get_F02_Num_ethers()
        F03_Num_Tertiary_Amines = self.groupf.get_F03_Num_tertiary_amines()
        F04_Num_Secondary_Amines = self.groupf.get_F04_Num_secondary_amines()
        F05_Num_Aliphatic_Alcohols = self.groupf.get_F05_Num_aliphatic_alcohols()
        F06_Num_Carboxylic_Acids = self.groupf.get_F06_Num_carboxylic_acids()
        F07_Num_Aromatic_Carbonyls = self.groupf.get_F07_Num_aromatic_carbonyls()
        F08_Num_Aromatic_Hydroxyls = self.groupf.get_F08_Num_aromatic_hydroxyls()
        F09_Num_Sulfonamides = self.groupf.get_F09_Num_sulfonamides()
        F10_Num_Aromatic_Amines = self.groupf.get_F10_Num_aromatic_amines()
        F11_Num_Aliphatic_Amines = self.groupf.get_F11_Num_aliphatic_amines()
        F12_Num_Esters = self.groupf.get_F12_Num_esters()
        F13_Num_Alkenes = self.groupf.get_F13_Num_alkenes()
        F14_Num_Ketones = self.groupf.get_F14_Num_ketones()
        F15_Num_Ureas = self.groupf.get_F15_Num_ureas()
        F16_Num_Thioethers = self.groupf.get_F16_Num_thioethers()
        F17_Num_Nitriles = self.groupf.get_F17_Num_nitriles()
        F18_Num_Carbamates = self.groupf.get_F18_Num_carbamates()
        F19_Num_Sulfones = self.groupf.get_F19_Num_sulfones()
        F20_Num_Guanidines = self.groupf.get_F20_Num_guanidines()
        F21_Pyranose_Count = self.groupf.get_F21_Pyranose_Count()
        F22_PAINS_Count = self.groupf.get_F22_PAINS_Count()
        F23_Brenk_Count = self.groupf.get_F23_Brenk_Count()
        F24_NIH_Count = self.groupf.get_F24_NIH_Count()
        print("Hooray! 🎉 Group F MolD calculation succeed!!")

        print("Group G MolD calculation started! This process might take a little longer time...🍵")
        G01_Spiro_atom_Normalised = self.groupg.get_G01_Spiro_atom_Normalised()
        G02_Fused_bond_Normalised = self.groupg.get_G02_Fused_bond_Normalised()
        G03_Bridgehead_atoms_Normalised = self.groupg.get_G03_Bridgehead_atoms_Normalised()
        G04_Bridge_Rings_Normalised = self.groupg.get_G04_Bridge_Rings_Normalised()     
        G05_Bridge_Atoms_Normalised = self.groupg.get_G05_Bridge_Atoms_Normalised()
        G06_Restricted_Fraction = self.groupg.get_G06_Restricted_Fraction()
        print("Hooray! 🎉 Group G MolD calculation succeed!!")

        H01_Balaban_J_Index = self.grouph.get_H01_Balaban_J_Index()
        H02_BertzCT = self.grouph.get_H02_BertzCT()
        H03_Petitjean_Index = self.grouph.get_H03_Petitjean_Index()
        H04_Gutman_Index = self.grouph.get_H04_Gutman_Index()
        H05_Radius, H05_Diameter = self.grouph.get_H05_Radius_and_Diameter()
        H06_Graph_Distance = self.grouph.get_H06_Graph_Distance_Index()
        H07_Xu_Index = self.grouph.get_H07_Xu_Index()
        H08_Harary_Number = self.grouph.get_H08_Harary_Number()
        H09_Chi0 = self.grouph.get_H09_Chi0()
        H10_Chi4pc = self.grouph.get_H10_Chi4pc()
        H11_Chiv3c = self.grouph.get_H11_Chiv3c()
        H12_DeltaChi0 = self.grouph.get_H12_DeltaChi0()
        H13_Chi6p = self.grouph.get_H13_Chi6p()
        H14_Balaban_J_Index_Ring = self.grouph.get_H14_Balaban_J_Index_Ring()
        H15_BertzCT_Ring = self.grouph.get_H15_BertzCT_Ring()
        H16_Gutman_Index_Ring = self.grouph.get_H16_Gutman_Index_Ring()
        H17_Radius_Ring, H17_Diameter_Ring = self.grouph.get_H17_Radius_and_Diameter_Ring()
        H18_Graph_Distance_Ring = self.grouph.get_H18_Graph_Distance_Index_Ring()
        H19_Xu_Index_Ring = self.grouph.get_H19_Xu_Index_Ring()
        H20_Harary_Number_Ring = self.grouph.get_H20_Harary_Number_Ring()
        H21_Chi0_Ring = self.grouph.get_H21_Chi0_Ring()
        H22_DeltaChi0_Ring = self.grouph.get_H22_DeltaChi0_Ring()
        H23_Chi6p_Ring = self.grouph.get_H23_Chi6p_Ring()

        print("Hooray! 🎉 Group H MolD calculation succeed!!")

        
        print("Hooray! 🎉 Group I MolD calculation succeed!!")
            
        result_df = pd.DataFrame({
          "A01_MW": A01_molecular_weights,
          "A02_cLogP": A02_cLogP,
          "A03_HBD": A03_Num_H_donors,
          "A04_HBA": A04_Num_H_Acceptors,
          "A05_TPSA": A05_TPSA,
          "A06_NRB": A06_Num_Rotatable_Bonds,
          "A07_MRS": A07_ring_sizes,
          "A08_KI": A08_Kier_index,
          
          "B01_free_amide_counts": B01_free_amide_counts,
          "B02_sub_amide_counts": B02_sub_amide_counts,
          "B03_overall_amide_counts": B03_overall_amide_counts,
          "B04_macrocycle_free_amide_ratios": B04_macrocycle_free_amide_ratios,
          "B05_macrocycle_amide_ratios": B05_macrocycle_amide_ratios,
          "B06_Ring_Chiral_Centers_Normalised": B06_Ring_Chiral_Centers_Normalised,
          "B07_Normalised_Ring_Sizes": B07_Normalised_Ring_Sizes,
          "B08_Ring_Heteros_Normalised": B08_Ring_Heteros_Normalised,
          "B09_Macrocycle_Fsp3": B09_Macrocycle_Fsp3,
          "B10_rComplxC": B10_rComplxC,
          
          "C01_heavy_atom_count": C01_heavy_atom_counts,
          "C02_C_count": C02_Num_Carbon_Atoms,
          "C03_N_count": C03_Num_Nitrogen_Atoms,
          "C04_O_count": C04_Num_Oxygen_Atoms,
          "C05_S_count": C05_Num_Sulfur_Atoms,
          "C06_P_count": C06_Num_Phosphorus_Atoms,
          "C07_ring_count": C07_num_rings,
          "C08_aromatic_ring_count": C08_num_aromatic_rings,
          "C09_charged_atom_count": C09_Num_Charged_Atoms,
          "C10_net_charge": C10_Net_Charge,
          "C11_fraction_sp3_carbons": C11_fraction_sp3_carbons,
          "C12_Ratio_Total_N_to_Os": C12_Ratio_Total_N_to_Os,
          "C13_Chiral_Centers_Normalised": C13_Chiral_Centers_Normalised,
          "C14_Heteroatoms_Normalised": C14_Heteroatoms_Normalised,
          "C15_Degree_of_Unsaturation": C15_Degree_of_Unsaturation,
          "C16_Hydrophilic_index": C16_Hydrophilic_index,
#
          
#
#
#
          "D01_Num_Large_Substituents":D01_Num_Large_Substituents,
          "D02_Num_Small_Substituents":D02_Num_Small_Substituents,
          "D03_Normalised_Sub_HAs":D03_Normalised_Sub_HAs,
          "D04_Normalised_Num_Sub_MRSs":D04_Normalised_Num_Sub_MRSs,
          "D05_Normalised_Num_Periph_MRSs":D05_Normalised_Num_Periph_MRSs,
          "D06_Ratio_Sub_N_to_Os":D06_Ratio_Sub_N_to_Os,
          "D07_Ratio_Periph_N_to_Os":D07_Ratio_Periph_N_to_Os,
          "D08_Substituent_Fsp3":D08_Substituent_Fsp3,
          "D09_Max_Substituent_Size": D09_Max_Substituent_Size,
          "D10_Min_Substituent_Size": D10_Min_Substituent_Size,
          "D11_Mean_Substituent_Size": D11_Mean_Substituent_Size,
          "D12_Substituent_Size_StdDev": D12_Substituent_Size_StdDev,
          "D13_Substituent_Size_CV": D13_Substituent_Size_CV,
          "D14_Sub_Flexibility_Fraction": D14_Sub_Flexibility_Fraction,
          "D15_Sub_RigidB":D15_Sub_RigidB,
          "D16_Max_Gap_Size": D16_Max_Gap_Size,
          "D17_Min_Gap_Size": D17_Min_Gap_Size,
          "D18_Mean_Gap_Size": D18_Mean_Gap_Size,
          "D19_Gap_Size_StdDev": D19_Gap_Size_StdDev,
          "D20_Gap_Size_CV": D20_Gap_Size_CV,
           #
           "E01_Ring_Oxygens_Normalised": E01_Ring_Oxygens_Normalised,
           "E02_Total_Oxygens_Normalised": E02_Total_Oxygens_Normalised,
           "E03_Ring_Nitrogens_Normalised": E03_Ring_Nitrogens_Normalised,
           "E04_Total_Nitrogens_Normalised": E04_Total_Nitrogens_Normalised,
           "E05_Ring_Sulfurs_Normalised": E05_Ring_Sulfurs_Normalised,
           "E06_Total_Sulfurs_Normalised": E06_Total_Sulfurs_Normalised,
           "E07_Ring_Phosphorus_Normalised": E07_Ring_Phosphorus_Normalised,
           "E08_Total_Phosphorus_Normalised": E08_Total_Phosphorus_Normalised,
           "E09_Ring_Selenium_Normalised": E09_Ring_Selenium_Normalised,
           "E10_Total_Selenium_Normalised": E10_Total_Selenium_Normalised,    
           "E11_Ring_Nitrogens_over_Oxygens":E11_Ring_Nitrogens_over_Oxygens,
           "E12_SubO_over_SubHA": E12_SubO_over_SubHA,
           "E13_PeriphO_over_PeriphHA": E13_PeriphO_over_PeriphHA,
           "E14_SubF_over_SubHA": E14_SubF_over_SubHA,
           "E15_PeriphF_over_PeriphHA": E15_PeriphF_over_PeriphHA,
           "E16_SubCl_over_SubHA": E16_SubCl_over_SubHA,
           "E17_PeriphCl_over_PeriphHA": E17_PeriphCl_over_PeriphHA,
           "E18_SubBr_over_SubHA": E18_SubBr_over_SubHA,
           "E19_PeriphBr_over_PeriphHA": E19_PeriphBr_over_PeriphHA,
           "E20_SubN_over_SubHA": E20_SubN_over_SubHA,
           "E21_PeriphN_over_PeriphHA": E21_PeriphN_over_PeriphHA,
           "E22_SubP_over_SubHA": E22_SubP_over_SubHA,
           "E23_PeriphP_over_PeriphHA": E23_PeriphP_over_PeriphHA,
           "E24_SubSe_over_SubHA": E24_SubSe_over_SubHA,
           "E25_PeriphSe_over_PeriphHA": E25_PeriphSe_over_PeriphHA,
           "E26_SubHetero_over_SubHA": E26_SubHetero_over_SubHA,
           "E27_PeriphHetero_over_PeriphHA": E27_PeriphHetero_over_PeriphHA,
           "E28_rComplxHet":E28_rComplxHet,
#
        "F01_Num_Secondary_or_Tertiary_Amides": F01_Num_Secondary_or_Tertiary_Amides,
        "F02_Num_Ethers": F02_Num_Ethers,
        "F03_Num_Tertiary_Amines": F03_Num_Tertiary_Amines,
        "F04_Num_Secondary_Amines": F04_Num_Secondary_Amines,
        "F05_Num_Aliphatic_Alcohols": F05_Num_Aliphatic_Alcohols,
        "F06_Num_Carboxylic_Acids": F06_Num_Carboxylic_Acids,
        "F07_Num_Aromatic_Carbonyls": F07_Num_Aromatic_Carbonyls,
        "F08_Num_Aromatic_Hydroxyls": F08_Num_Aromatic_Hydroxyls,
        "F09_Num_Sulfonamides": F09_Num_Sulfonamides,
        "F10_Num_Aromatic_Amines": F10_Num_Aromatic_Amines,
        "F11_Num_Aliphatic_Amines": F11_Num_Aliphatic_Amines,
        "F12_Num_Esters": F12_Num_Esters,
        "F13_Num_Alkenes": F13_Num_Alkenes,
        "F14_Num_Ketones": F14_Num_Ketones,
        "F15_Num_Ureas": F15_Num_Ureas,
        "F16_Num_Thioethers": F16_Num_Thioethers,
        "F17_Num_Nitriles": F17_Num_Nitriles,
        "F18_Num_Carbamates": F18_Num_Carbamates,
        "F19_Num_Sulfones": F19_Num_Sulfones,
        "F20_Num_Guanidines": F20_Num_Guanidines,
        "F21_Pyranose_Count": F21_Pyranose_Count,
        "F22_PAINS_Count": F22_PAINS_Count,
        "F23_Brenk_Count": F23_Brenk_Count,
        "F24_NIH_Count": F24_NIH_Count,
          
           "G01_Spiro_atom_Normalised":G01_Spiro_atom_Normalised,
           "G02_Fused_bond_Normalised":G02_Fused_bond_Normalised,
           "G03_Bridgehead_atoms_Normalised":G03_Bridgehead_atoms_Normalised,
           "G04_Bridge_Rings_Normalised":G04_Bridge_Rings_Normalised,
           "G05_Bridge_Atoms_Normalised": G05_Bridge_Atoms_Normalised,
           "G06_Restricted_Fraction":G06_Restricted_Fraction,

            "H01_Balaban_J_Index": H01_Balaban_J_Index,
            "H02_BertzCT": H02_BertzCT,
            "H03_Petitjean_Index": H03_Petitjean_Index,
            "H04_Gutman_Index": H04_Gutman_Index,
            "H05_Radius": H05_Radius,
            "H05_Diameter": H05_Diameter,
            "H06_Graph_Distance": H06_Graph_Distance,
            "H07_Xu_Index": H07_Xu_Index,
            "H08_Harary_Number": H08_Harary_Number,
            "H09_Chi0": H09_Chi0,
            "H10_Chi4pc": H10_Chi4pc,
            "H11_Chiv3c": H11_Chiv3c,
            "H12_DeltaChi0": H12_DeltaChi0,
            "H13_Chi6p": H13_Chi6p,
            "H14_Balaban_J_Index_Ring": H14_Balaban_J_Index_Ring,
            "H15_BertzCT_Ring": H15_BertzCT_Ring,
            "H16_Gutman_Index_Ring": H16_Gutman_Index_Ring,
            "H17_Radius_Ring": H17_Radius_Ring,
            "H17_Diameter_Ring": H17_Diameter_Ring,
            "H18_Graph_Distance_Ring": H18_Graph_Distance_Ring,
            "H19_Xu_Index_Ring": H19_Xu_Index_Ring,
            "H20_Harary_Number_Ring": H20_Harary_Number_Ring,
            "H21_Chi0_Ring": H21_Chi0_Ring,
            "H22_DeltaChi0_Ring": H22_DeltaChi0_Ring,
            "H23_Chi6p_Ring": H23_Chi6p_Ring,
            "I01_acid_count": self.groupi.get_I01_acid_count(),
            "I02_base_count": self.groupi.get_I02_base_count(),
            "I03_most_acidic": self.groupi.get_I03_most_acidic(),
            "I04_most_basic": self.groupi.get_I04_most_basic(),

            #"J01_Macrocycle_Ring_SMILES": J01_ring_smiles,
            #"J02_Macrocycle_Peripheral_Smiles": J02_peripheral_smiles_list,
            #"J03_macrocycle_ring_smiles_nonstripped": J03_macrocycle_ring_smiles_nonstripped,
            #"J04_Murcko_Scaffold_SMILES": J04_murcko_scaffold_smiles,
            #"J05_Generic_Murcko_Scaffold_SMILES": J05_generic_murcko_scaffold_smiles,
            }

        )
        return result_df
    
