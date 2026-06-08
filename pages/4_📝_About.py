import streamlit as st
import os
from pathlib import Path
import pandas as pd
st.set_page_config(page_title='About', page_icon='📝', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title('📝 About')

st.markdown("""
            # Under construction
            """
            )
#
#if os.path.basename(os.path.dirname(__file__)) == "pages":
#    root_dir = Path(__file__).parent.parent
#else:
#    root_dir = Path(__file__).parent
#
## List of figure paths
#mold_path = root_dir / "figures" / "MolD.png"
#medchem_path = root_dir / "figures" / "MedChemBeyond.png"
#mc4dd_path = root_dir / "figures" / "mc4dd.jpg"
#dbmss_path = root_dir / "figures" / "dbmss.png"
#eu_logo_path = root_dir / "figures" / "eu-logo.jpg"
#onion_path = root_dir / "figures" / "onion.png"
#
#
#st.markdown("""
### Introduction 
#This **open-source** and **free** python based webserver allows users to calculate MolD for macrocyclic compounds (MC) in different aspects. 
#This webserver is aimed at helping users to identify and classify different kinds of macrocycle compounds. It can also help for machine learning model data preparation for MC properties. 
#
#In order to describe a MC as comprehensively as possible, we propose **151** MolDs. 
#The **151** MolDs include basic descriptors (Group A, 1 group), macrocycle specific descriptors (Group B-G, 6 groups) and general descriptors (Group H-K, 4 groups). 
#Most of them are inspired from [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f), [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093), 
#[Ertl et al., 2020](https://pubs.acs.org/doi/10.1021/acs.jmedchem.0c00754), [Ertl et al., 2025](https://www.sciencedirect.com/science/article/pii/S0223523425009432) and [Ertl et al., 2021](https://chemrxiv.org/engage/chemrxiv/article-details/60c7558aee301c5479c7b1be).
#
#The **151** MolDs are divided into **11** groups:
#
##### Basic Descriptors
#- **Group A**: Basic Descriptors
#
##### Macrocycle Specific Descriptors
#- **Group B**: Macrocycle Ring Structural Descriptors
#- **Group C**: Macrocycle Ring Heteroatoms Descriptors
#- **Group D**: Macrocycle Fragment Structural Descriptors
#- **Group E**: Macrocycle Fragment Heteroatoms Descriptors
#- **Group F**: The Ring Interactions with the MC Rings Related Molecular Descriptors
#- **Group G**: Macrocycle Ring Topological and Connectivity Descriptors
#
##### General Molecular Descriptors
#- **Group H**: General Macrocyclic Compound Descriptors
#- **Group I**: General Macrocyclic Compound Heteroatoms Descriptors
#- **Group J**: Number of Common Functional Groups and Rings in General Macrocyclic Compound
#- **Group K**: Topological and Connectivity Descriptors of General Macrocyclic Compound
#
#**The details for each MolD can be found below.**
#""")
#
#### Add the image of MolD list
##if mold_path.exists():
##    st.image(str(mold_path), use_column_width=True)
##else:
##    st.error("Missing MolD.png")
#
#
#st.markdown("""
### MolD Explanations
#
#### Basic Descriptors
#
##### Group A: Basic Descriptors
#- `A01_molecular_weights` to `A06_Num_Rotatable_Bonds`: Lipinski and Veber's molecular descriptors.
#- `A07_ring_sizes`: The max macrocycle ring size in the MC
#- `A08_Kier_index`: Kier's flexibility index, also known as Phi or Φ. See more on [Kier's et al., 1997](https://onlinelibrary.wiley.com/doi/abs/10.1002/qsar.19890080307)
#
#---
#
#### Macrocycle Specific Descriptors
#
##### Group B: Macrocycle Ring Structural Descriptors
#- `B01_Normalised_Ring_Size`: Ring size normalised by total heavy atom count
#- `B02_Macrocycle_Fsp3`: Fraction of sp³ hybridised carbon atoms in the macrocycle
#- `B03_Ring_Chiral_Centers_Normalised`: Count of atoms in the main MC ring that are chiral centres, normalised for overall ring size
#- `B04_rComplxC`: Carbon-based Ring complexity index. See details in [Supplementary files of Viarengo-Baker et al., 2021](https://www.rsc.org/suppdata/d0/sc/d0sc05788f/d0sc05788f1.pdf)
#- `B05_rComplxHet`: Ring complexity index considering all atoms. See details in [Supplementary files of Viarengo-Baker et al., 2021](https://www.rsc.org/suppdata/d0/sc/d0sc05788f/d0sc05788f1.pdf)
#- `B06_Macrocycle_Amide_Ratio`: A relevant and intuitive descriptor of the peptidic nature of macrocycles. See details in [Feng et al., 2025](https://www.nature.com/articles/s41597-024-04302-z)
#- `B07_Num_Other_Macrocycle`: The number of macrocycle rings other than the largest macrocycle ring
#- `B08_Num_Exocyclic_Atom`: The number of atoms connected by multiple bonds to the main macrocycle ring
#
##### Group C: Macrocycle Ring Heteroatoms Descriptors
#- `C01_Ring_Hetero_Normalised`: Number of heteroatoms in the macrocycle ring normalised by the macrocycle ring size
#- `C02_Ring_Oxygens_Normalised`, `C03_Ring_Nitrogens_Normalised`, `C04_Ring_Sulfurs_Normalised`: Number of O, N, S atoms in the macrocycle ring normalised by the macrocycle ring size
#- `C05_Ring_Nitrogens_over_Oxygens`: Ratio of N to O atoms in the macrocycle ring
#- `C06_Free_Amide_Count`, `C07_Sub_Amide_Count`, `C08_Overall_Amide_Count`, `C09_Macrocycle_Free_Amide_Ratio`: Please check the definition in [Supplementary information of Feng et al., 2025](https://static-content.springer.com/esm/art%3A10.1038%2Fs41597-024-04302-z/MediaObjects/41597_2024_4302_MOESM1_ESM.docx)
#
##### Group D: Macrocycle Fragment Structural Descriptors
#- `D01_Substituent_Fsp3`: Fraction of sp³ carbons in substituents
#- `D02_Sub_Flexibility_Fraction`: Ratio of substituent flexibility
#- `D03_Frag_RigidB`: Count of rigid bonds connecting ring to substituents
#- `D04_Num_Large_Substituents`: Number of substituents with ≥5 heavy atoms
#- `D05_Num_Small_Substituents`: Number of substituents with 2-4 heavy atoms
#- `D06_Normalised_Sub_HA`: Ratio of substituent heavy atoms to total heavy atoms
#- `D07_Normalised_Num_Sub_MRS`: Ratio of substituent count to macrocycle ring size
#- `D08_Normalised_Num_Periph_MRS`: Ratio of peripheral atoms to macrocycle ring size
#- `D09_Max_Substituent_Size`, `D10_Min_Substituent_Size`, `D11_Mean_Substituent_Size`, `D12_Substituent_Size_StdDev`, `D13_Substituent_Size_CV`: Statistical measures of substituent size (max, min, mean, StdDev, CV)
#- `D14_Max_Pair_Spacing`, `D15_Min_Pair_Spacing`, `D16_Mean_Pair_Spacing`, `D17_Pair_Spacing_StdDev`, `D18_Pair_Spacing_CV`: Statistical measures of Pair_Spacing values between substituted positions (max, min, mean, StdDev, CV)
#
##### Group E: Macrocycle Fragment Heteroatoms Descriptors
#- `E01_SubHetero_over_SubHA`: Ratio of the number of heteroatoms in substituent over the overall heavy atoms in substituent
#- `E02_PeriphHetero_over_PeriphHA`: Ratio of the number of heteroatoms in peripheral over the overall heavy atoms in peripheral
#- `E03_Ratio_Sub_N_to_O`: Ratio of N to O atoms in the macrocycle ring in substituent
#- `E04_Ratio_Periph_N_to_O`: Ratio of N to O atoms in the macrocycle ring in peripheral
#- `E05_SubO_over_SubHA` to `E16_PeriphCl_over_PeriphHA`: Ratio of O, S, N, P, F, Cl in substituent or peripheral over all heavy atoms in substituent or peripheral respectively
#
##### Group F: The Ring Interactions with the MC Rings Related Molecular Descriptors
#- `F01_Spiro_atom_Normalised`: Ratio of spiro atoms to ring size. We hereby define Spiro atom as the shared **atom** for both the **Macrocycle ring** and **another ring**. i.e., These two rings are linked with each other directly by **one** single atom
#- `F02_Fused_bond_Normalised`: Ratio of fused bonds to ring size. We hereby define Fused bonds as the shared **bond** for both the **Macrocycle ring** and **another ring**. i.e., These two rings are linked with each other directly by **one** single bond (two neighbour atoms)
#- `F03_Bridgehead_atoms_Normalised`: Ratio of bridgehead atoms to ring size. In RDKit, calculation of Bridgehead_atoms is provided. We use the function directly. However, if the Bridgehead_atoms in the MC ring are hard to detect, we use the **Total Bridgehead_atoms - Fragment Bridgehead_atoms**
#- `F04_Bridge_Rings_Normalised`: Ratio of bridge rings to ring size. Define Bridge Ring as: i) A ring that has three or more atoms in common with the main ring (MC) ii) A ring that has two atoms in common with the main ring, but the two atoms are not adjacent on the main ring
#- `F05_Bridge_Atoms_Normalised`: Ratio of bridge atoms to ring size
#- `F06_Restricted_Fraction`: Fraction of macrocycle bonds with restricted rotation. Count of bonds in the macrocycle that are rigidified:
#    - Bonds that are part of a ring fusion
#    - Bridge bonds
#    - Amide bonds
#    - Double, triple and aromatic bonds
#
##### Group G: Macrocycle Ring Topological and Connectivity Descriptors
#
#💡 **In this group of MolDs, we calculated the MolD by the package [PyBioMed](https://github.com/gadsbyfly/PyBioMed), the details can be found [here](https://www.researchgate.net/publication/235919348_manual_for_chemopy).**
#
#- `G01_Weiner_Ring`: Weiner Index, a topological MolD that describes the macrocyclic ring size
#- `G02_Harary_Ring`: Harary Number, describing the atom distance inside the macrocyclic ring. A topological measurement of molecular compactness
#- `G03_Balaban_Ring`: A topological molecular descriptor which can distinguish different molecular structures even with high similarity and can be used as a tool for QSAR model in drug design
#- `G04_BertzCT_Ring`: A topological measurement of macrocyclic ring complexity
#- `G05_Xu_Ring`: Expresses a molecule with hydrogen-depleted graph based on the adjacency matrix **A** and the distance matrix **D**, which is considered to be a useful parameter in the QSPR/QSAR studies
#
#---
#
#### General Molecular Descriptors
#
##### Group H: General Macrocyclic Compound Descriptors
#- `H01_heavy_atom_count`: The number of heavy atoms
#- `H02_Num_Carbon_Atoms`: The number of carbon atoms in the molecule
#- `H03_Num_Exocyclic_Atoms`: The number of atoms connected by multiple bonds to a ring
#- `H04_Num_atoms_at_least_two_connected_atoms_have_more_than_two_connections`: Number of atoms where at least 2 connected atoms have more than 2 connections
#- `H05_Num_atoms_in_conjugated_rings`: Number of atoms in conjugated rings
#- `H06_Num_bonds`: Number of bonds
#- `H07_Num_bonds_with_at_least_three_connections_on_both_atoms`: Number of bonds with at least 3 connections on both its atoms
#- `H08_num_of_rings`: Total number of rings in the molecule
#- `H09_num_of_aromatic_rings`: Number of aromatic rings
#- `H10_Num_of_Hetero_Rings`: Number of heterorings
#- `H11_Num_Simple_Rings`: Number of simple rings. A simple ring is a ring without any exocyclic atoms, nor any fused or bridged rings
#- `H12_Num_Ring_Systems`: Number of ring systems. A ring system is defined as a set of rings that are fused or bridged together, or a ring with exocyclic atoms
#- `H13_Num_Charged_Atoms`: Number of atoms with formal charges
#- `H14_Net_Charge`: Overall molecular charge
#- `H15_fraction_sp3_carbons`: Fraction of sp³ hybridised carbon atoms
#- `H16_Chiral_Centers_Normalised`: Number of chiral centres normalised by heavy atom count
#- `H17_Degree_of_Unsaturation`: Number of rings plus double bonds in the molecule. (Details [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f))
#- `H18_Hydrophilic_index`: Ratio of overall hydrophilicity (Details: [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093))
#
##### Group I: General Macrocyclic Compound Heteroatoms Descriptors
#- `I01_Heteroatoms_Normalised`: Ratio of heteroatoms to total heavy atoms
#- `I02_Ratio_Total_N_to_O`: Ratio of all nitrogen to all oxygen atoms
#- `I03_Total_Oxygens_Normalised` to `I06_Total_Phosphorus_Normalised`: Number of O, N, S, P atoms in the molecule normalised by total heavy atom count
#- `I07_Num_Other_Heteroatom_Normalised`: Number of other heteroatoms in the molecule normalised by total heavy atom count
#- `I08_Num_heteroatoms_with_more_than_two_connections`: Number of heteroatoms with more than 2 connections
#- `I09_Num_carbon_atoms_connected_to_at_least_two_heteroatoms`: Number of carbon atoms connected to at least 2 heteroatoms
#- `I10_Num_bonds_connecting_two_heteroatoms`: Number of bonds that connect two heteroatoms
#- `I11_Num_carbon_carbon_bonds_each_carbon_with_heteroatom`: Number of carbon-carbon bonds where each carbon bonds a heteroatom
#
##### Group J: Number of Common Functional Groups and Rings in General Macrocyclic Compound
#- `J01_PAINS_Count`: Count of Pan Assay Interference Compounds substructures ([PAINS](https://pubs.acs.org/doi/10.1021/jm901137j))
#- `J02_Brenk_Count`: Count of [Brenk filter](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cmdc.200700139) matches (undesirable PK/toxicity substructures)
#- `J03_NIH_Count`: Count of [NIH filter](https://pubs.rsc.org/en/content/articlelanding/2015/ob/c4ob02287d) matches (reactive/excluded functional groups)
#- `J04_Num_Alkyl_Groups` to `J24_Pyranose_Count`: Count Most Common Functional Groups in Bioactive Molecules according to [Ertl et al., 2020](https://pubs.acs.org/doi/10.1021/acs.jmedchem.0c00754)
#- `J25_Benzene_Count` to `J44_Tetrahydrofuran_Count`: Count Most Common Ring Systems in Bioactive Molecules according to [Ertl et al., 2025](https://www.sciencedirect.com/science/article/pii/S0223523425009432)
#
##### Group K: Topological and Connectivity Descriptors of General Macrocyclic Compound
#- `K01_Weiner`: A topological MolD that describes the molecular size
#- `K02_Harary`: Harary Number, describing the atom distance inside the molecule. A topological measurement of molecular compactness
#- `K03_Balaban`: A topological molecular descriptor which can distinguish different molecular structures even with high similarity and can be used as a tool for QSAR model in drug design
#- `K04_BertzCT`: A topological measurement of molecular complexity
#- `K05_Xu`: Expresses a molecule with hydrogen-depleted graph based on the adjacency matrix **A** and the distance matrix **D**, which is considered to be a useful parameter in the QSPR/QSAR studies
#- `K06_Petitjean`: A shape measurement to describe if the molecular shape is a ring or acyclic
#- `K07_Zagreb1` and `K08_Zagreb2`: Describing Molecular connectivity: Zagreb index with order 1 (ZM1) - reflects the degree of branching of a molecule based on vertex degrees. Zagreb index with order 2 (ZM2) - takes into account the connectivity of adjacent atoms
#
#---
#
### Macrocycle Onion
#""")            
#st.info(
#    """
#    We introduce the **Macrocycle Onion** framework—a systematic approach that generates multiple sub-structure descriptors for macrocyclic compounds, enabling layer-by-layer structural analysis at varying molecular detail levels like peeling the onion.
#    """)
#
#if onion_path.exists():
#    st.image(str(onion_path))
#else:
#    st.error("Onion.png")
#
#st.markdown("""
#
#- `Macrocycle_Ring_SMILES` and `Macrocycle_Peripheral_SMILES`: Please check the definition of '**Ring**' and '**Peripheral**' on [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f)
#- `Macrocycle_Ring_SMILES_Nonstripped`: Macrocycle ring and the first substitutional fragment attached to the ring, regardless if it is a peripheral atom (HA = 1) or substitution (HA >= 2)
#
#""")
#
##if scaffold_path.exists():
##    st.image(str(scaffold_path), use_column_width=True)
##else:
##    st.error("Missing scaffold.png")
#
#
#st.markdown("---")
#st.header("Key Development Tools")
#st.markdown("""
#            
#| Tools      | Version | Function|
#| :---        |    :----   |          :--- |
#| [RDKit](https://www.rdkit.org)      | 2023.3.2     | Molecular Descriptors Calculation   |
#| [Streamlit](https://streamlit.io)  | 1.23.1      | Web App Framework   |
#| [PyBioMed](https://pybiomed.readthedocs.io/en/latest/index.html)    | 1.0      | Molecular Descriptors Calculation   |
#            """)
#            
#
#st.markdown("---")
#st.header("Acknowledgements")
#st.markdown("""
#Qiushi Feng would like to thank [Saw Simeon](https://www.linkedin.com/in/sawsimeon/) for his contribution in this project.
#And also thank [Chenglong Li](https://maxchenglong.github.io/) for his advice in the code refactoring in the early stage of this project.       
#""")
#
#
#def get_image_as_base64(image_path):
#    import base64
#    with open(image_path, "rb") as img_file:
#        return base64.b64encode(img_file.read()).decode()
#
#col1, col2, col3 = st.columns(3)
#
#with col1:
#    if medchem_path.exists():
#        link_url = "https://www.cassmedchem.unito.it"  
#        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(medchem_path))}" width="100%"></a>'
#        st.markdown(html_code, unsafe_allow_html=True)
#    else:
#        st.error("Missing MedChemBeyond.png")
#
#with col2:
#    if mc4dd_path.exists():
#        link_url = "http://www.mc4dd.com"
#        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(mc4dd_path))}" width="100%"></a>'
#        st.markdown(html_code, unsafe_allow_html=True)
#    else:
#        st.error("Missing mc4dd.jpg")
#        
#with col3:
#    if dbmss_path.exists():
#        link_url = "https://www.dmbhs.unito.it/do/home.pl"
#        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(dbmss_path))}" width="100%"></a>'
#        st.markdown(html_code, unsafe_allow_html=True)
#    else:
#        st.error("Missing dbmss.png")
#
#col4, col5 = st.columns([1, 3])
#
#with col4:
#    if eu_logo_path.exists():
#        st.image(str(eu_logo_path), width=150)
#    else:
#        st.error("Missing eu-logo.jpg")
#
#with col5:
#    st.markdown("""
#    <div style="display: flex; align-items: center; height: 100%;">
#        <p style="margin: 0; padding: 10px; font-style: italic;">
#            This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
#        </p>
#    </div>
#    """, unsafe_allow_html=True)