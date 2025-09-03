import streamlit as st
import numpy as np
import pandas as pd
import sys
import os
from io import StringIO
import time
import warnings
warnings.filterwarnings('ignore')

# Import the GroupA class from the MacrocycleWizard package
from MacrocycleWizard.GroupA import GroupA
from MacrocycleWizard.GroupB import GroupB
from MacrocycleWizard.GroupC import GroupC
from MacrocycleWizard.GroupD import GroupD
from MacrocycleWizard.GroupE import GroupE      
from MacrocycleWizard.GroupF import GroupF
from MacrocycleWizard.GroupG import GroupG
from MacrocycleWizard.GroupH import GroupH
from MacrocycleWizard.GroupI import GroupI

if 'page_config_set' not in st.session_state:
    try:
        st.set_page_config(page_title='MolD Calculator', page_icon='🧮', layout="wide", initial_sidebar_state="auto", menu_items=None)
        st.session_state['page_config_set'] = True
    except:
        pass

st.title("🧮 MolD Calculator")
st.info("""
##### Macrocycle Molecular Descriptors (MolD) Groups
- Group A: Basic Descriptors: Linpinski, Veber and Macrocycle Ring Size and Kier's Index
- Group B: Descriptors Related to the Macrocycle Ring Core
- Group C: Other MolD about the overall macrocycle compound
- Group D: Regarding the Macrocycle Substituents
- Group E: Heteroatmos related MolD
- Group F: Functional Group related information
- Group G: The RING interactions with the MC RINGs related molecular descriptors.
- Group H: Topological and connectivity descriptors.
- Group I: pKa related MolD.
 """)
# Group information dictionary
GROUP_INFO = {
    'Group A': {
        'name': 'Basic Descriptors',
        'description': 'Linpinski, Veber and Macrocycle Ring Size and Kier\'s Index',
        'calculator': GroupA,
        'method': 'calculate_all_group_a'
    },
    'Group B': {
        'name': 'Descriptors Related to the Macrocycle Ring Core',
        'description': 'These descriptors focus on the macrocycle\'s ring structure and features.',
        'calculator': GroupB,
        'method': 'calculate_all_group_b'
    },
    'Group C': {
        'name': 'Other MolD about the overall macrocycle compound',
        'description': 'These descriptors provide information about the overall macrocycle structure.',
        'calculator': GroupC,
        'method': 'calculate_all_group_c'
    },
    'Group D': {
        'name': 'Regarding the Macrocycle Substituents',
        'description': 'These descriptors focus on the substituents attached to the macrocycle.',
        'calculator': GroupD,
        'method': 'calculate_all_group_d'
    },
    'Group E': {
        'name': 'Heteroatmos related MolD',
        'description': 'These descriptors focus on the heteroatoms present in the macrocycle.',
        'calculator': GroupE,
        'method': 'calculate_all_group_e'
    },
    'Group F': {
        'name': 'Functional Group related information',
        'description': 'These descriptors focus on the functional groups present in the macrocycle.',
        'calculator': GroupF,
        'method': 'calculate_all_group_f'
    },
    'Group G': {
        'name': 'The RING interactions with the MC RINGs related molecular descriptors',
        'description': 'These descriptors focus on the interactions between the macrocycle and its rings.',
        'calculator': GroupG,
        'method': 'calculate_all_group_g'
    },
    'Group H': {
        'name': 'Topological and connectivity descriptors',
        'description': 'These descriptors focus on the topological and connectivity features of the macrocycle.',
        'calculator': GroupH,
        'method': 'calculate_all_group_h'
    },
    'Group I': {
        'name': 'pKa related MolD',
        'description': 'These MolDs were calculated by a Graph Neural Network model so it might take longer time.',
        'calculator': GroupI,
        'method': 'calculate_all_group_i',
        'warning': '⚠️ Attention: These MolDs were calculated by a Graph Neural Network model so it might take longer time. You can try on [MolGpka](https://xundrug.cn/molgpka) instead.'
    }
}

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
            status_text.text(f"Calculating {group_name}...")
            
            # Get group information
            group_info = GROUP_INFO[group_name]
            calculator_class = group_info['calculator']
            method_name = group_info['method']
            
            # Initialize calculator and run calculation
            calculator = calculator_class(smiles_list)
            result_df = getattr(calculator, method_name)()
            
            results[group_name] = result_df
            progress_bar.progress(progress)
        
        # Combine all results
        if len(results) == 1:
            combined_results = list(results.values())[0]
        else:
            combined_results = pd.concat(list(results.values()), axis=1)
        
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        
        return combined_results
        
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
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

# Create columns for better layout
col1, col2 = st.columns([1, 1])

with col1:
    st.write("**Available Groups:**")
    
    # Create checkboxes for each group
    selected_groups = []
    
    # Use session state to remember selections
    if 'selected_groups' not in st.session_state:
        st.session_state['selected_groups'] = []
    
    for group_name, group_info in GROUP_INFO.items():
        # Create checkbox with group name and description
        checkbox_key = f"checkbox_{group_name}"
        is_selected = st.checkbox(
            f"**{group_name}**: {group_info['name']}", 
            key=checkbox_key,
            value=group_name in st.session_state['selected_groups']
        )
        
        if is_selected:
            selected_groups.append(group_name)
            st.caption(f"📝 {group_info['description']}")
            
            # Show warning for Group I
            if group_name == 'Group I' and 'warning' in group_info:
                st.warning(group_info['warning'])

with col2:
    st.write("**Quick Selection:**")
    
    # Quick selection buttons
    col2_1, col2_2 = st.columns(2)
    
    with col2_1:
        if st.button("🔲 Select All"):
            st.session_state['selected_groups'] = list(GROUP_INFO.keys())
            st.experimental_rerun()
    
    with col2_2:
        if st.button("🔳 Clear All"):
            st.session_state['selected_groups'] = []
            st.experimental_rerun()
    
    # Update session state
    st.session_state['selected_groups'] = selected_groups
    
    # Display selected groups count
    if selected_groups:
        st.info(f"📊 Selected {len(selected_groups)} group(s): {', '.join(selected_groups)}")
    else:
        st.info("🔍 No groups selected")

# Calculate button
st.subheader("🧮 Calculate Selected Descriptors")

if selected_groups:
    # Estimate calculation time
    estimated_time = len(selected_groups) * 2  # rough estimate
    if 'Group I' in selected_groups:
        estimated_time += 5  # Group I takes longer
    
    #st.info(f"⏱️ Estimated calculation time: ~{estimated_time} minutes")
    
    # Calculate button
    if st.button("🚀 Calculate Selected Groups"):
        with st.spinner(f"Calculating {len(selected_groups)} descriptor group(s)..."):
            results = calculate_selected_groups(df, selected_groups)
            
            if results is not None:
                # Store results in session state
                st.session_state['calculation_results'] = results
                st.session_state['calculated_groups'] = selected_groups
                
                # Display success message
                st.success(f"✅ Successfully calculated descriptors for {len(selected_groups)} group(s)!")
                
                # Combine with original data
                combined_data = pd.concat([df, results], axis=1)
                st.session_state['combined_results'] = combined_data
                
                # Display results summary
                st.subheader("📈 Results Summary")
                st.write(f"**Original data columns:** {df.shape[1]}")
                st.write(f"**New descriptor columns:** {results.shape[1]}")
                st.write(f"**Total columns:** {combined_data.shape[1]}")
                
                # Download button
                filename = f"mold_results_{uploaded_file.name}" if uploaded_file else "mold_results.csv"
                st.download_button(
                    label="📥 Download Results",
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