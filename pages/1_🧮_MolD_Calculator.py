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


if 'page_config_set' not in st.session_state:
    try:
        st.set_page_config(page_title='MolD Calculator', page_icon='🧮', layout="wide", initial_sidebar_state="auto", menu_items=None)
        st.session_state['page_config_set'] = True
    except:
        # If set_page_config has already been called (we're in a multipage app), just continue
        pass

st.title("🧮 MolD Calculator")

st.write("""
- Group A: Basic Descriptors: Linpinski, Veber and Macrocycle Ring Size and Kier's Index
- Group B: Descriptors Related to the Macrocycle Ring Core
- Group C: Other MolD about the overall macrocycle compound
- Group D: Regarding the Macrocycle Substituents
- Group E: Heteroatmos related MolD
- Group F: Functional Group related information
- Group G: The RING interactions with the MC RINGs related molecular descriptors.
- Group H: Topological and connectivity descriptors.
- Group I: pKa related MolD. Which can be calculated in pka_Prediction_RawinColab.ipynb
 """)

# Function to calculate Group A MolDs using the new module
def calculate_group_a(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        
        # Initialize the GroupA class with the SMILES list
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        
        # Create GroupA object and calculate all descriptors
        group_a_calculator = GroupA(smiles_list)
        
        # Update progress
        progress_bar.progress(0.1)
        status_text.text("Calculating Group A descriptors...")
        
        # Calculate all Group A descriptors
        result_df = group_a_calculator.calculate_all_group_a()
        
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        
        return result_df
    
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None

def calculate_group_b(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        
        # Initialize the GroupB class with the SMILES list
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        
        # Create GroupB object and calculate all descriptors
        group_b_calculator = GroupB(smiles_list)
        
        # Update progress
        progress_bar.progress(0.1)
        status_text.text("Calculating Group B descriptors...")
        
        # Calculate all Group B descriptors
        result_df = group_b_calculator.calculate_all_group_b()
        
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        
        return result_df
    
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None
    
# Add file uploader to the main page
st.header("Data Upload")
uploaded_file = st.file_uploader("Upload CSV file with SMILES column", type=["csv"])

# Display upload results below the uploader
if uploaded_file is not None:
    try:
        # Read the CSV file
        df = pd.read_csv(uploaded_file)
        st.success(f"File successfully uploaded: {uploaded_file.name}")
        
        # Store the dataframe in session state for access across tabs
        st.session_state['data'] = df
        st.info(f"Loaded {df.shape[0]} rows and {df.shape[1]} columns.")
        
        # Display dataframe preview
        st.subheader("Data Preview")
        st.dataframe(df.head(5))
        
    except Exception as e:
        st.error(f"Error reading the file: {e}")

# Main content area with tabs
Group_A, Group_B, Group_C, Group_D, Group_E, Group_F, Group_G, Group_H, Group_I = st.tabs([
    'Group_A', 'Group_B', 'Group_C', 'Group_D', 'Group_E',
    'Group_F', 'Group_G', 'Group_H', 'Group_I'
])

# Group A tab content
with Group_A:
    st.header("Basic Descriptors")
    st.write("Linpinski, Veber and Macrocycle Ring Size and Kier's Index")
    
    # Check if data is loaded and display relevant information
    if 'data' in st.session_state:
        data = st.session_state['data']
        
        # Add a calculate button
        if st.button("Calculate Group A MolDs"):
            with st.spinner("Calculating Group A descriptors..."):
                group_a_results = calculate_group_a(data)
                
                if group_a_results is not None:
                    # Store results in session state
                    st.session_state['group_a_results'] = group_a_results
                    
                    # Display results
                    st.subheader("Group A Results")
                    st.write('👏Calculated Group A descriptors completed. Click here to download🍾')
                    
                    # Combine with original data
                    if 'combined_results_a' not in st.session_state:
                        st.session_state['combined_results_a'] = pd.concat([data, group_a_results], axis=1)
                    else:
                        st.session_state['combined_results_a_a'] = pd.concat([
                            st.session_state['combined_results_a'].drop(
                                columns=[col for col in st.session_state['combined_results_a'].columns 
                                         if col in group_a_results.columns], 
                                errors='ignore'
                            ),
                            group_a_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_a']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_a'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    st.session_state['combined_results_a']
                    
    else:
        st.warning("Please upload a CSV file with SMILES data first.")



with Group_B:
    st.header("Descriptors Related to the Macrocycle Ring Core")
    st.write("These descriptors focus on the macrocycle's ring structure and features.")
    
    # Check if data is loaded
    if 'data' in st.session_state:
        data = st.session_state['data']
        
        # Add calculate button
        if st.button("Calculate Group B MolDs"):
            with st.spinner("Calculating Group B descriptors..."):
                group_b_results = calculate_group_b(data)
                
                if group_b_results is not None:
                    # Store results in session state
                    st.session_state['group_b_results'] = group_b_results
                    
                    # Display results
                    st.subheader("Group B Results")
                    st.write('👏 Calculated Group B descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_b' not in st.session_state:
                        st.session_state['combined_results_b'] = pd.concat([data, group_b_results], axis=1)
                    else:
                        st.session_state['combined_results_b'] = pd.concat([
                            st.session_state['combined_results_b'].drop(
                                columns=[col for col in st.session_state['combined_results_b'].columns 
                                         if col in group_b_results.columns], 
                                errors='ignore'
                            ),
                            group_b_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_b']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_b'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_b']
    else:
        st.warning("Please upload a CSV file with SMILES data first.")
        


with Group_C:
    st.header("Other MolD about the overall macrocycle compound")
    st.write("Upload data and implement Group C calculations here.")

with Group_D:
    st.header("Regarding the Macrocycle Substituents")
    st.write("Upload data and implement Group D calculations here.")

with Group_E:
    st.header("Heteroatmos related MolD")
    st.write("Upload data and implement Group E calculations here.")

with Group_F:
    st.header("Functional Group related information")
    st.write("Upload data and implement Group F calculations here.")

with Group_G:
    st.header("The RING interactions with the MC RINGs related molecular descriptors")
    st.write("Upload data and implement Group G calculations here.")

with Group_H:
    st.header("Topological and connectivity descriptors")
    st.write("Upload data and implement Group H calculations here.")

with Group_I:
    st.header("pKa related MolD")
    st.write("Upload data and implement Group I calculations here.")