import streamlit as st
import numpy as np
import pandas as pd
import sys
import os
from io import StringIO
import time
import warnings
warnings.filterwarnings('ignore')

# Import the calculator classes from the MacrocycleWizard package
from MacrocycleWizard.MolD.basic.GroupA import GroupA
from MacrocycleWizard.MolD.specific.GroupB import GroupB
from MacrocycleWizard.MolD.specific.GroupC import GroupC
from MacrocycleWizard.MolD.specific.GroupD import GroupD
from MacrocycleWizard.MolD.specific.GroupE import GroupE
from MacrocycleWizard.MolD.specific.GroupF import GroupF
from MacrocycleWizard.MolD.specific.GroupG import GroupG
from MacrocycleWizard.MolD.general.GroupH import GroupH
from MacrocycleWizard.MolD.general.GroupI import GroupI
from MacrocycleWizard.MolD.general.GroupJ import GroupJ
from MacrocycleWizard.MolD.general.GroupK import GroupK

if 'page_config_set' not in st.session_state:
    try:
        st.set_page_config(page_title='MolD Calculator', page_icon='🧮', layout="wide", initial_sidebar_state="auto", menu_items=None)
        st.session_state['page_config_set'] = True
    except:
        pass

st.title("🧮 MolD Calculator")
st.info("""
##### Macrocycle Molecular Descriptors (MolD) Groups (151 MolDs Total)

**Basic Descriptors (1 group):**
- **Group A**: Basic Descriptors - Lipinski, Veber and Macrocycle Ring Size and Kier's Index

**Macrocycle Specific Descriptors (6 groups):**
- **Group B**: Macrocycle Ring Structural Descriptors
- **Group C**: Macrocycle Ring Heteroatoms Descriptors
- **Group D**: Macrocycle Fragment Structural Descriptors
- **Group E**: Macrocycle Fragment Heteroatoms Descriptors
- **Group F**: Ring Interactions with MC Rings Related Descriptors
- **Group G**: Macrocycle Ring Topological and Connectivity Descriptors

**General Descriptors (4 groups):**
- **Group H**: General Macrocyclic Compound Descriptors
- **Group I**: General Macrocyclic Compound Heteroatoms Descriptors
- **Group J**: Number of Common Functional Groups and Rings
- **Group K**: Topological and Connectivity Descriptors of General Compound
 """)

# Group information dictionary with updated structure
GROUP_INFO = {
    'Group A': {
        'name': 'Basic Descriptors',
        'category': 'Basic',
        'description': 'Lipinski and Veber\'s molecular descriptors, macrocycle ring size, and Kier\'s flexibility index (Φ)',
        'details': 'A01-A06: Lipinski/Veber descriptors | A07: Max MC ring size | A08: Kier\'s flexibility index',
        'calculator': GroupA,
        'method': 'calculate_all_group_a',
        'descriptor_count': 8
    },
    'Group B': {
        'name': 'Macrocycle Ring Structural Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Structural characteristics of the macrocycle ring core',
        'details': 'Normalized ring size, Fsp3, chiral centers, ring complexity indices, amide ratio, exocyclic atoms',
        'calculator': GroupB,
        'method': 'calculate_all_group_b',
        'descriptor_count': 8
    },
    'Group C': {
        'name': 'Macrocycle Ring Heteroatoms Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Heteroatom composition and ratios in the macrocycle ring',
        'details': 'Normalized heteroatom counts (O, N, S), N/O ratios, amide counts and ratios',
        'calculator': GroupC,
        'method': 'calculate_all_group_c',
        'descriptor_count': 9
    },
    'Group D': {
        'name': 'Macrocycle Fragment Structural Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Characteristics of substituents attached to the macrocycle',
        'details': 'Substituent Fsp3, flexibility, size statistics (max, min, mean, StdDev, CV), Pair_Spacing distributions',
        'calculator': GroupD,
        'method': 'calculate_all_group_d',
        'descriptor_count': 18
    },
    'Group E': {
        'name': 'Macrocycle Fragment Heteroatoms Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Heteroatom composition in substituents and peripheral regions',
        'details': 'Ratios of O, S, N, P, F, Cl in substituents and peripheral regions',
        'calculator': GroupE,
        'method': 'calculate_all_group_e',
        'descriptor_count': 16
    },
    'Group F': {
        'name': 'Ring Interactions with MC Rings',
        'category': 'Macrocycle Specific',
        'description': 'Interactions between the macrocycle and other ring systems',
        'details': 'Spiro atoms, fused bonds, bridgehead atoms, bridge rings, restricted rotation fraction',
        'calculator': GroupF,
        'method': 'calculate_all_group_f',
        'descriptor_count': 6
    },
    'Group G': {
        'name': 'Macrocycle Ring Topological Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Topological and connectivity features of the macrocycle ring',
        'details': 'Wiener, Harary, Balaban, BertzCT, Xu indices calculated using PyBioMed',
        'calculator': GroupG,
        'method': 'calculate_all_group_g',
        'descriptor_count': 5
    },
    'Group H': {
        'name': 'General Macrocyclic Compound Descriptors',
        'category': 'General',
        'description': 'General structural features of the entire macrocyclic compound',
        'details': 'Heavy atom count, rings, aromatic systems, chirality, degree of unsaturation, hydrophilic index',
        'calculator': GroupH,
        'method': 'calculate_all_group_h',
        'descriptor_count': 18
    },
    'Group I': {
        'name': 'General Heteroatoms Descriptors',
        'category': 'General',
        'description': 'Heteroatom composition and connectivity in the entire molecule',
        'details': 'Normalized heteroatom counts, N/O ratios, heteroatom connectivity patterns',
        'calculator': GroupI,
        'method': 'calculate_all_group_i',
        'descriptor_count': 11
    },
    'Group J': {
        'name': 'Functional Groups and Ring Systems',
        'category': 'General',
        'description': 'Counts of common functional groups and ring systems in bioactive molecules',
        'details': 'PAINS, Brenk, NIH filters | Common functional groups (J04-J24) | Common ring systems (J25-J44)',
        'calculator': GroupJ,
        'method': 'calculate_all_group_j',
        'descriptor_count': 44
    },
    'Group K': {
        'name': 'General Topological and Connectivity Descriptors',
        'category': 'General',
        'description': 'Topological indices for the complete molecular structure',
        'details': 'Wiener, Harary, Balaban, BertzCT, Xu, Petitjean, Zagreb indices',
        'calculator': GroupK,
        'method': 'calculate_all_group_k',
        'descriptor_count': 8
    }
}

# Function to get color for group based on category
def get_group_color(category):
    """Return color code based on category"""
    if category == 'Basic':
        return '#0066CC'  # Blue
    elif category == 'Macrocycle Specific':
        return '#00AA00'  # Green
    else:  # General
        return '#888888'  # Grey

def calculate_selected_groups(df, selected_groups):
    """Calculate descriptors for selected groups"""
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        
        results = {}
        total_groups = len(selected_groups)
        
        for i, group_name in enumerate(selected_groups):
            progress = (i + 1) / total_groups
            group_info = GROUP_INFO[group_name]
            status_text.text(f"Calculating {group_name} ({group_info['descriptor_count']} descriptors)...")
            
            # Get group information
            calculator_class = group_info['calculator']
            method_name = group_info['method']
            
            # Initialize calculator and run calculation
            calculator = calculator_class(smiles_list)
            result_df = getattr(calculator, method_name)()
            
            results[group_name] = result_df
            progress_bar.progress(progress)
        
        # Combine all results
        if len(results) == 1:
            final_result = list(results.values())[0]
        else:
            final_result = pd.concat(list(results.values()), axis=1)
        
        progress_bar.empty()
        status_text.empty()
        return final_result
    
    except Exception as e:
        st.error(f"An error occurred during calculation: {str(e)}")
        return None

# Check if data is loaded
if 'data' not in st.session_state:
    st.warning("⚠️ No data loaded. Please upload a CSV file on the main page first.")
    st.stop()
else:
    df = st.session_state['data']
    st.success(f"✅ Using data: {st.session_state.get('previous_file', 'Unknown file')} ({df.shape[0]} rows)")

uploaded_file = st.session_state.get('uploaded_file', None)

# Display dataframe preview
st.subheader("Data Preview")
st.dataframe(df.head(5))

st.markdown("---")

# Group selection interface
st.subheader("📋 Select Descriptor Groups to Calculate")

# Create tabs for different categories
tab1, tab2, tab3, tab4 = st.tabs(["📊 All Groups", "🟦 Basic", "🟩 Macrocycle Specific", "⬜️General"])

# Initialize session state with default selection A-G
if 'selected_groups' not in st.session_state:
    # Default selection: Group A through Group G
    st.session_state['selected_groups'] = ['Group A', 'Group B', 'Group C', 'Group D', 'Group E', 'Group F', 'Group G']

# Use a set to avoid duplicates, then convert to list
selected_groups_set = set()

with tab1:
    st.write("**All Available Groups (151 total descriptors):**")
    col1, col2 = st.columns(2)
    
    with col1:
        if st.button("🔲 Select All Groups", key="select_all_main"):
            st.session_state['selected_groups'] = list(GROUP_INFO.keys())
            st.experimental_rerun()
    
    with col2:
        if st.button("🔳 Clear All Selections", key="clear_all_main"):
            st.session_state['selected_groups'] = []
            st.experimental_rerun()
    
    for group_name, group_info in GROUP_INFO.items():
        checkbox_key = f"checkbox_all_{group_name}"
        color = get_group_color(group_info['category'])
        
        is_selected = st.checkbox(
            f"**{group_name}** ({group_info['descriptor_count']} descriptors): {group_info['name']}", 
            key=checkbox_key,
            value=group_name in st.session_state['selected_groups']
        )
        
        if is_selected:
            selected_groups_set.add(group_name)
            # Display description with color coding
            st.markdown(f"<p style='color: {color}; margin-left: 20px;'>📝 {group_info['description']}</p>", unsafe_allow_html=True)
            with st.expander(f"ℹ️ Details about {group_name}"):
                st.write(group_info['details'])

with tab2:
    st.write("**Basic Descriptors (1 group, 8 descriptors):**")
    for group_name, group_info in GROUP_INFO.items():
        if group_info['category'] == 'Basic':
            checkbox_key = f"checkbox_basic_{group_name}"
            color = get_group_color(group_info['category'])
            
            is_selected = st.checkbox(
                f"**{group_name}** ({group_info['descriptor_count']} descriptors): {group_info['name']}", 
                key=checkbox_key,
                value=group_name in st.session_state['selected_groups']
            )
            
            if is_selected:
                selected_groups_set.add(group_name)
                st.markdown(f"<p style='color: {color}; margin-left: 20px;'>📝 {group_info['description']}</p>", unsafe_allow_html=True)
                with st.expander(f"ℹ️ Details"):
                    st.write(group_info['details'])

with tab3:
    st.write("**Macrocycle Specific Descriptors (6 groups, 62 descriptors):**")
    for group_name, group_info in GROUP_INFO.items():
        if group_info['category'] == 'Macrocycle Specific':
            checkbox_key = f"checkbox_specific_{group_name}"
            color = get_group_color(group_info['category'])
            
            is_selected = st.checkbox(
                f"**{group_name}** ({group_info['descriptor_count']} descriptors): {group_info['name']}", 
                key=checkbox_key,
                value=group_name in st.session_state['selected_groups']
            )
            
            if is_selected:
                selected_groups_set.add(group_name)
                st.markdown(f"<p style='color: {color}; margin-left: 20px;'>📝 {group_info['description']}</p>", unsafe_allow_html=True)
                with st.expander(f"ℹ️ Details"):
                    st.write(group_info['details'])

with tab4:
    st.write("**General Descriptors (4 groups, 81 descriptors):**")
    for group_name, group_info in GROUP_INFO.items():
        if group_info['category'] == 'General':
            checkbox_key = f"checkbox_general_{group_name}"
            color = get_group_color(group_info['category'])
            
            is_selected = st.checkbox(
                f"**{group_name}** ({group_info['descriptor_count']} descriptors): {group_info['name']}", 
                key=checkbox_key,
                value=group_name in st.session_state['selected_groups']
            )
            
            if is_selected:
                selected_groups_set.add(group_name)
                st.markdown(f"<p style='color: {color}; margin-left: 20px;'>📝 {group_info['description']}</p>", unsafe_allow_html=True)
                with st.expander(f"ℹ️ Details"):
                    st.write(group_info['details'])

# Convert set to sorted list to maintain order
selected_groups = sorted(list(selected_groups_set), key=lambda x: list(GROUP_INFO.keys()).index(x))

# Update session state
st.session_state['selected_groups'] = selected_groups

# Display selection summary
st.markdown("---")
if selected_groups:
    total_descriptors = sum(GROUP_INFO[g]['descriptor_count'] for g in selected_groups)
    st.info(f"📊 **Selected:** {len(selected_groups)} group(s) with {total_descriptors} descriptors total")
    st.write("**Selected groups:**")
    for group in selected_groups:
        color = get_group_color(GROUP_INFO[group]['category'])
        st.markdown(f"<p style='color: {color};'>• {group}: {GROUP_INFO[group]['name']} ({GROUP_INFO[group]['descriptor_count']} descriptors)</p>", unsafe_allow_html=True)
else:
    st.info("🔍 No groups selected")

# Calculate button
st.subheader("🧮 Calculate Selected Descriptors")

if selected_groups:
    total_descriptors = sum(GROUP_INFO[g]['descriptor_count'] for g in selected_groups)
    
    # Calculate button
    if st.button(f"🚀 Calculate {len(selected_groups)} Group(s) ({total_descriptors} Descriptors)"):
        with st.spinner(f"Calculating {total_descriptors} descriptors from {len(selected_groups)} group(s)..."):
            results = calculate_selected_groups(df, selected_groups)
            
            if results is not None:
                # Store results in session state
                st.session_state['calculation_results'] = results
                st.session_state['calculated_groups'] = selected_groups
                
                # Display success message
                st.success(f"✅ Successfully calculated {results.shape[1]} descriptors from {len(selected_groups)} group(s)!")
                
                # Combine with original data
                combined_data = pd.concat([df, results], axis=1)
                st.session_state['combined_results'] = combined_data
                
                # Display results summary
                st.subheader("📈 Results Summary")
                col1, col2, col3 = st.columns(3)
                with col1:
                    st.metric("Original Columns", df.shape[1])
                with col2:
                    st.metric("New Descriptors", results.shape[1])
                with col3:
                    st.metric("Total Columns", combined_data.shape[1])
                
                # Breakdown by group
                with st.expander("📊 Descriptor Breakdown by Group"):
                    for group in selected_groups:
                        color = get_group_color(GROUP_INFO[group]['category'])
                        st.markdown(f"<p style='color: {color};'><b>{group}</b>: {GROUP_INFO[group]['descriptor_count']} descriptors - {GROUP_INFO[group]['name']}</p>", unsafe_allow_html=True)
                
                # Download button
                filename = f"mold_results_{uploaded_file.name}" if uploaded_file else "mold_results.csv"
                st.download_button(
                    label=f"📥 Download Results ({combined_data.shape[1]} columns)",
                    data=combined_data.to_csv(index=False),
                    file_name=filename,
                    mime="text/csv"
                )
                
                # Display results preview
                st.subheader("📋 Results Preview")
                st.dataframe(combined_data.head())
                
                # Show detailed results in an expander
                with st.expander("🔍 View Full Results"):
                    st.dataframe(combined_data)
else:
    st.warning("⚠️ Please select at least one descriptor group to calculate.")

# Footer
st.markdown("---")
st.markdown("""
###### 🇪🇺 This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
""")