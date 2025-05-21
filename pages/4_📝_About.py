import streamlit as st
import os
from pathlib import Path
import pandas as pd
st.set_page_config(page_title='About', page_icon='📝', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title('📝 About')

if os.path.basename(os.path.dirname(__file__)) == "pages":
    root_dir = Path(__file__).parent.parent
else:
    root_dir = Path(__file__).parent

# List of figure paths
mold_path = root_dir / "figures" / "MolD.png"
medchem_path = root_dir / "figures" / "MedChemBeyond.png"
mc4dd_path = root_dir / "figures" / "mc4dd.jpg"
dbmss_path = root_dir / "figures" / "dbmss.png"
eu_logo_path = root_dir / "figures" / "eu-logo.jpg"
scaffold_path = root_dir / "figures" / "scaffold.png"


st.markdown("""
## Introduction 
This **open-source** and **free** python based webserver allow users to calculate MolD for macrocyclic compounds(MC) in different aspect. 
This webserver is aimed at helping users to identify and classify different kinds of macrocycle compounds. And it can also help for machine learning model data preparation for MC properties. 

In order to describe a MC as comprehensive as possible, we purpose **135** MolDs,
            including 130 numeric (Group A-I, within 🧮 MolD Calculator) and 5 script MolD (Group J, within 🏗️ Scaffold Analysis), respectively. 
            The **135** MolDs are divided into **9** groups, most of them are inspired from [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f) and [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093), 
            including:

- **Group A**: Basic Descriptors: Linpinski, Veber and Macrocycle Ring Size and Kier's Index
- **Group B**: Descriptors Related to the Macrocycle Ring Core
- **Group C**: Other MolD about the overall macrocycle compound
- **Group D**: Regarding the Macrocycle Substituents
- **Group E**: Heteroatmos related MolD
- **Group F**: Functional Group related information
- **Group G**: The RING interactions with the MC RINGs related molecular descriptors.
- **Group H**: Topological and connectivity descriptors.
- **Group I**: **Predicted** pKa related MolD, with the package [MolGpka](https://xundrug.cn/molgpka) by [Pan et al. (2020)](https://pubs.acs.org/doi/10.1021/acs.jcim.1c00075)
- **Group J**: Script MolDs, mostly related to the SMILES structures about the scaffold. 

**The details for each MolDs can be found below.**
""")

### Add the image of MolD list
if mold_path.exists():
    st.image(str(mold_path), use_column_width=True)
else:
    st.error("Missing MolD.png")


st.markdown("""
            ## MolD Explanations

### Group A

- `A01_molecular_weights` to `A06_Num_Rotatable_Bonds`: [Lipinski](https://www.sciencedirect.com/science/article/pii/S0169409X96004231) and [Veber's](https://pubs.acs.org/doi/10.1021/jm020017n) molecular descriptors,including:
    - A01_MW: Molecular weight
    - A02_LogP: Octanol-water partition coefficient
    - A03_HBD: Number of hydrogen bond donors
    - A04_HBA: Number of hydrogen bond acceptors
    - A05_TPSA: Topological polar surface area
    - A06_Num_Rotatable_Bonds: Number of rotatable bonds
- `A07_MRS`: The max macrocycle ring size in the MC
- `A08_KI`: Kier's flexibility index, as know as Phi or Φ. See more on [Kier's et al.,1997](https://onlinelibrary.wiley.com/doi/abs/10.1002/qsar.19890080307)
  
### Group B

- `B01_free_amide_counts` to `B05_macrocycle_amide_ratios`: MolD related to the molecular amide bonds. Please check the definition in the Supplementary information of [Feng et al., 2025](https://www.nature.com/articles/s41597-024-04302-z)
- `B06_Ring_Chiral_Centers_Normalised`: Count of carbon atoms in the main MC ring that are chiral centers, normalized for overall ring size. i.e. `B06_Ring_Chiral_Centers_Normalised` = `(Number of chiral centers in the ring)` / `(Total number of heavy atoms in the ring)`
- `B07_Normalised_Ring_Sizes`: Ring size normalized by total heavy atom count
- `B08_Ring_Heteros_Normalised`: Ratio of heteroatoms in the ring to ring size
- `B09_Macrocycle_Fsp3`: Fraction of sp³ hybridized carbon atoms in the macrocycle
- `B10_rComplxC`: Ring complexity index (carbon-based):`B10_rComplxC` = `Ring carbons valances not bonded to H` / `Total ring carbon valances` = `(2rC - rCH)` / `2rC`

### Group C: Overall Molecular Composition
- `C01_heavy_atom_counts`: The number of Heavy atoms
- `C02_C_count` to `C06_P_count`: Counts of specific atoms (C, N, O, S, P)
- `C07_ring_count`: Total number of rings in the molecule
- `C08_aromatic_ring_count`: Number of aromatic rings
- `C09_charged_atom_count`: Number of atoms with formal charges
- `C10_net_charge`: Overall molecular charge
- `C11_fraction_sp3_carbons`: Fraction of sp³ hybridized carbon atoms
- `C12_Ratio_Total_N_to_Os`: Ratio of nitrogen to oxygen atoms
- `C13_Chiral_Centers_Normalised`: Number of chiral centers normalized by heavy atom count
- `C14_Heteroatoms_Normalised`: Ratio of heteroatoms to total heavy atoms
- `C15_Degree_of_Unsaturation`: Number of rings plus double bonds in the molecule. (Details [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f))
- `C16_Hydrophilic_index`: Measure of overall hydrophilicity (Details: [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093))

### Group D: Substituent Descriptors
- `D01_Num_Large_Substituents`: Number of substituents with ≥5 heavy atoms
- `D02_Num_Small_Substituents`: Number of substituents with 2-4 heavy atoms
- `D03_Normalised_Sub_HAs`: Ratio of substituent heavy atoms to total heavy atoms
- `D04_Normalised_Num_Sub_MRSs`: Ratio of substituent count to macrocycle ring size
- `D05_Normalised_Num_Periph_MRSs`: Ratio of peripheral atoms to macrocycle ring size
- `D06_Ratio_Sub_N_to_Os` to `D07_Ratio_Periph_N_to_Os`: Nitrogen:oxygen ratios in substituents/peripherals
- `D08_Substituent_Fsp3`: Fraction of sp³ carbons in substituents
- `D09` to `D13`: Statistical measures of substituent size (max, min, mean, StdDev, CV)
- `D14_Sub_Flexibility_Fraction`: Measure of substituent flexibility
- `D15_Sub_RigidB`: Count of rigid bonds connecting ring to substituents
- `D16` to `D20`: Statistical measures of gap sizes between substituted positions(max, min, mean, StdDev, CV)

### Group E: Heteroatom Distribution
- `E01` to `E10`: Normalized counts of specific heteroatoms (O, N, S, P, Se) in ring/total structure
- `E11_Ring_Nitrogens_over_Oxygens`: Ratio of N to O atoms in the macrocycle ring
- `E12` to `E27`: Ratios of specific heteroatoms in **substituents** and **peripheral** groups
- `E28_rComplxHet`: Ring complexity index considering heteroatoms

### Group F: Functional Group Counts
- `F01` to `F10`: Counts of specific functional groups (carbonyls, carboxylates, alcohols, etc.)
- `F11_PAINS_Count`: Count of Pan Assay Interference Compounds substructures ([PAINS](https://pubs.acs.org/doi/10.1021/jm901137j)).
- `F12_Brenk_Count`: Count of [Brenk filter](https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cmdc.200700139)  matches(undesirable PK/toxicity substructures)
- `F13_NIH_Count`: Count of [NIH filter](https://pubs.rsc.org/en/content/articlelanding/2015/ob/c4ob02287d) matches (reactive/excluded functional groups)

### Group G: Ring Interaction Descriptors
- `G01_Spiro_atom_Normalised`: Ratio of spiro atoms to ring size. We here by define Spiro atom as the shared **atom** for both the **Macrocycle ring** and **another ring**. i.e., These two ring linked with each other directly by **one** single ring.
  
- `G02_Fused_bond_Normalised`: Ratio of fused bonds to ring size.We here by define Fused bonds as the shared **bond** for both the **Macrocycle ring** and **another ring**. i.e., These two ring linked with each other directly by **one** single bond (two neighbour atoms).
  
- `G03_Bridgehead_atoms_Normalised`: Ratio of bridgehead atoms to ring size.In RDKit,calculation of Bridgehead_atoms is provide. We use the the function directly. However, if the Bridgehead_atoms is in the MC ring is hard to detect, so we use the **Total Bridgehead_atoms - Fragment Bridgehead_atoms**
  
- `G04_Bridge_Rings_Normalised`: Ratio of bridge rings to ring size.  Define Bridge Ring as:i) A ring that has three or more atoms in common with the main ring (MC) ii) A ring that has two atoms in common with the main ring, but the two atoms are not adjacent on the main ring
  
- `G05_Bridge_Atoms_Normalised`: Ratio of bridge atoms to ring size.
  
- `G06_Restricted_Fraction`: Fraction of macrocycle bonds with restricted rotation.Count of bonds in the macrocycle that are rigidified:
    - Bonds that are part of a ring fusion
    - Bridge bonds
    - Amide bonds
    -  Double, triple and aromatic bonds

### Group H: Topological and Connectivity MolD

💡 **In this group of MolDs, we calculated the MolD by the package [PyBioMed](https://github.com/gadsbyfly/PyBioMed), the details can be found [here](https://www.researchgate.net/publication/235919348_manual_for_chemopy).**


- `H01_Balaban_J_Index`: A topological index sensitive to ring structures and substituent distribution patterns. Particularly useful for macrocycles to optimize substituent arrangement.

- `H02_BertzCT`: Quantifies topological complexity of macrocycles, correlating with synthetic feasibility and conformational diversity. Useful for ranking candidate structures.

- `H03_Petitjean_Index`: Characterizes ring shape through diameter/radius ratio, helping to match macrocycles to target binding pocket geometry.

- `H04_Gutman_Index`: Based on simple vertex degree to characterize topological features, useful for structural classification of macrocycles.

- `H05_Radius` and `H05_Diameter`: Direct quantification of macrocycle size parameters, useful for excluding molecules that don't match target binding pocket dimensions.

- `H06_Graph_Distance_Index`: Focuses on local distance features, reflecting the arrangement patterns of atoms within the macrocycle. Alternative to Wiener index.

- `H07_Xu_Index`: Weights polar atom distribution, balancing membrane permeability and target binding. Essential for transmembrane macrocycles.

- `H08_Harary_Number`: Captures short-range interactions (hydrogen bonds/π-π stacking), essential for designing self-folding macrocycles like cyclic peptides.

- `H09_Chi0`: Reflects basic topological size and complexity of macrocycles. Selected for its ability to characterize overall molecular size, directly impacting pharmacokinetic properties like solubility.

- `H10_Chi4pc`: Measures mixed path/cluster topological features in macrocycles. Chosen to capture complex ring systems with branching, distinguishing between rigid rings and flexible chains relevant for target binding.

- `H11_Chiv3c`: Valence-adjusted connectivity for 3-atom clusters. Incorporates electronic properties of atoms, capturing hydrogen bond donors/acceptors and polarity features crucial for macrocycle binding.

- `H12_DeltaChi0`: Measures deviation between electronic distribution and topological structure. Selected for potential correlation with molecular polarity and charge distribution, predicting macrocycle solubility and membrane permeability.

- `H13_Chi6p`: Characterizes extended continuous atom chains in macrocycles. Higher-order path descriptors reflect ring extensibility and conformational flexibility, influencing binding mode and pocket size matching.

- `H14` to `H23`: Same MolD calculated for the ring structure.

### Group I
This group used the package [MolGpka](https://github.com/Xundrug/MolGpKa), published by [Pan et al., 2021](https://pubs.acs.org/doi/10.1021/acs.jcim.1c00075). 

- `I01_acid_count` and `I02_base_count`: The number of acid/base centre
- `I03_most_acidic` and `I04_most_basic` : The predicted pKa of the most acid/base centre. **If the number of acid/base centre is 0, then return 14**.

### Group J
- `J01_ring_smiles` and `J02_peripheral_smiles_list`: Please check the definition of '**Ring**' and '**Peripheral**' on [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f)
- `J03_macrocycle_ring_smiles_nonstripped` : Macrocycle ring and the first substitutional fragment attached to the ring, regardless if it is a peripheral atom (HA = 1) or subsitution (HA >= 2).
- `J04_Murcko_Scaffold_SMILES` and `J05_Generic_Murcko_Scaffold_SMILES`: The SMILES of Murcko Scaffold.
""")

if scaffold_path.exists():
    st.image(str(scaffold_path), use_column_width=True)
else:
    st.error("Missing scaffold.png")


st.markdown("---")
st.header("Key Development Tools")
st.markdown("""
            
| Tools      | Version | Function|
| :---        |    :----   |          :--- |
| [RDKit](https://www.rdkit.org)      | 2023.3.2     | Molecular Descriptors Calculation   |
| [Streamlit](https://streamlit.io)  | 1.23.1      | Web App Framework   |
| [PyBioMed](https://pybiomed.readthedocs.io/en/latest/index.html)    | 1.0      | Molecular Descriptors Calculation   |
| [MolGpka](https://github.com/Xundrug/MolGpKa)    | --    | pKa related Molecular Descriptors Calculation   |      
            """)
            

st.markdown("---")
st.header("Acknowledgements")
st.markdown("""
Qiushi Feng would like to thank [Saw Simeon](https://www.linkedin.com/in/sawsimeon/) for his contribution in this project.
And also thank [Chenglong Li](https://maxchenglong.github.io/) for his advice in the code refactoring in the early stage of this project.       
""")






def get_image_as_base64(image_path):
    import base64
    with open(image_path, "rb") as img_file:
        return base64.b64encode(img_file.read()).decode()

col1, col2,col3 = st.columns(3)

with col1:
    if medchem_path.exists():
        link_url = "https://www.cassmedchem.unito.it"  
        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(medchem_path))}" width="100%"></a>'
        st.markdown(html_code, unsafe_allow_html=True)
    else:
        st.error("Missing MedChemBeyond.png")


with col2:
    if mc4dd_path.exists():
        link_url = "http://www.mc4dd.com"
        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(mc4dd_path))}" width="100%"></a>'
        st.markdown(html_code, unsafe_allow_html=True)
    else:
        st.error("Missing mc4dd.jpg ")
        
with col3:
    if dbmss_path.exists():
        link_url = "https://www.dmbhs.unito.it/do/home.pl"
        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(dbmss_path))}" width="100%"></a>'
        st.markdown(html_code, unsafe_allow_html=True)
    else:
        st.error("Missing dbmss.png ")
col4, col5 = st.columns([1, 3])

with col4:
    if eu_logo_path.exists():
        st.image(str(eu_logo_path), width=150)
    else:
        st.error("Missing eu-logo.jpg ")

with col5:
    st.markdown("""
    <div style="display: flex; align-items: center; height: 100%;">
        <p style="margin: 0; padding: 10px; font-style: italic;">
            This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
        </p>
    </div>
    """, unsafe_allow_html=True)