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
        # If set_page_config has already been called (we're in a multipage app), just continue
        pass

st.title("🧮 MolD Calculator")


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


def calculate_group_c(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        
        # Initialize the GroupC class with the SMILES list
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        
        # Create GroupC object and calculate all descriptors
        group_c_calculator = GroupC(smiles_list)
        
        # Update progress
        progress_bar.progress(0.1)
        status_text.text("Calculating Group C descriptors...")
        
        # Calculate all Group C descriptors
        result_df = group_c_calculator.calculate_all_group_c()
        
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        
        return result_df
    
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None
    
def calculate_group_d(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        group_d_calculator = GroupD(smiles_list)
        progress_bar.progress(0.1)
        status_text.text("Calculating Group D descriptors...")
        result_df = group_d_calculator.calculate_all_group_d()
        
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        
        return result_df
    
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None
    
def calculate_group_e(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        group_e_calculator = GroupE(smiles_list)
        progress_bar.progress(0.1)
        status_text.text("Calculating Group E descriptors...")
        result_df = group_e_calculator.calculate_all_group_e()
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        return result_df
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None
    
def calculate_group_f(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        group_f_calculator = GroupF(smiles_list)
        progress_bar.progress(0.1)
        status_text.text("Calculating Group F descriptors...")
        result_df = group_f_calculator.calculate_all_group_f()
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        return result_df
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None
def calculate_group_g(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        group_g_calculator = GroupG(smiles_list)
        progress_bar.progress(0.1)
        status_text.text("Calculating Group G descriptors...")
        result_df = group_g_calculator.calculate_all_group_g()
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        return result_df
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None
def calculate_group_h(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        group_h_calculator = GroupH(smiles_list)
        progress_bar.progress(0.1)
        status_text.text("Calculating Group H descriptors...")
        result_df = group_h_calculator.calculate_all_group_h()
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        return result_df
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None
def calculate_group_i(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        group_i_calculator = GroupI(smiles_list)
        progress_bar.progress(0.1)
        status_text.text("Calculating Group I descriptors...")
        result_df = group_i_calculator.calculate_all_group_i()
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        return result_df
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None

def calculate_all(df):
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        
        # Initialize all groups
        group_a_calculator = GroupA(smiles_list)
        group_b_calculator = GroupB(smiles_list)
        group_c_calculator = GroupC(smiles_list)
        group_d_calculator = GroupD(smiles_list)
        group_e_calculator = GroupE(smiles_list)
        group_f_calculator = GroupF(smiles_list)
        group_g_calculator = GroupG(smiles_list)
        group_h_calculator = GroupH(smiles_list)
        group_i_calculator = GroupI(smiles_list)
        
        # Update progress
        progress_bar.progress(0.1)
        status_text.text("Calculating all descriptors...")
        
        # Calculate all descriptors
        result_df_a = group_a_calculator.calculate_all_group_a()
        result_df_b = group_b_calculator.calculate_all_group_b()
        result_df_c = group_c_calculator.calculate_all_group_c()
        result_df_d = group_d_calculator.calculate_all_group_d()
        result_df_e = group_e_calculator.calculate_all_group_e()
        result_df_f = group_f_calculator.calculate_all_group_f()
        result_df_g = group_g_calculator.calculate_all_group_g()
        result_df_h = group_h_calculator.calculate_all_group_h()
        result_df_i = group_i_calculator.calculate_all_group_i()
        
        # Combine all results into one DataFrame
        combined_results = pd.concat([result_df_a, result_df_b, result_df_c, result_df_d, 
                                      result_df_e, result_df_f, result_df_g, result_df_h, result_df_i], axis=1)

        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        
        return combined_results
    
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None
       
# Add file uploader to the main page
st.header("Data Upload")
uploaded_file = st.file_uploader("Upload CSV file with 'SMILES' column", type=["csv"], key="file_uploader")

st.markdown("""
            ⚠️We suggest refreshing the page if you want to upload a new file.
            """)

# Clear session state data when file is newly uploaded
if uploaded_file is not None and ('previous_file' not in st.session_state or st.session_state['previous_file'] != uploaded_file.name):
    # Store current filename to detect changes
    st.session_state['previous_file'] = uploaded_file.name
    
    # Clear any previous results when a new file is uploaded
    for key in ['scaffold_results', 'combined_results', 'data']:
        if key in st.session_state:
            del st.session_state[key]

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

# Main content area with tabs
Group_A, Group_B, Group_C, Group_D, Group_E, Group_F, Group_G, Group_H, Group_I,All = st.tabs([
    'Group A', 'Group B', 'Group C', 'Group D', 'Group E',
    'Group F', 'Group G', 'Group H', 'Group I','I WANT ALL'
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
    st.write("These descriptors provide information about the overall macrocycle structure.")
    
    # Check if data is loaded
    if 'data' in st.session_state:
        data = st.session_state['data']
        
        # Add calculate button
        if st.button("Calculate Group C MolDs"):
            with st.spinner("Calculating Group C descriptors..."):
                group_c_results = calculate_group_c(data)
                
                if group_c_results is not None:
                    # Store results in session state
                    st.session_state['group_c_results'] = group_c_results
                    
                    # Display results
                    st.subheader("Group C Results")
                    st.write('👏 Calculated Group C descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_c' not in st.session_state:
                        st.session_state['combined_results_c'] = pd.concat([data, group_c_results], axis=1)
                    else:
                        st.session_state['combined_results_c'] = pd.concat([
                            st.session_state['combined_results_c'].drop(
                                columns=[col for col in st.session_state['combined_results_c'].columns 
                                         if col in group_c_results.columns], 
                                errors='ignore'
                            ),
                            group_c_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_c']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_c'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_c']
    else:
        st.warning("Please upload a CSV file with SMILES data first.")

with Group_D:
    st.header("Regarding the Macrocycle Substituents")
    st.write("These descriptors focus on the substituents attached to the macrocycle.")
    
    # Check if data is loaded
    if 'data' in st.session_state:
        data = st.session_state['data']
        
        # Add calculate button
        if st.button("Calculate Group D MolDs"):
            with st.spinner("Calculating Group D descriptors..."):
                group_d_results = calculate_group_d(data)
                
                if group_d_results is not None:
                    # Store results in session state
                    st.session_state['group_d_results'] = group_d_results
                    
                    # Display results
                    st.subheader("Group D Results")
                    st.write('👏 Calculated Group D descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_d' not in st.session_state:
                        st.session_state['combined_results_d'] = pd.concat([data, group_d_results], axis=1)
                    else:
                        st.session_state['combined_results_d'] = pd.concat([
                            st.session_state['combined_results_d'].drop(
                                columns=[col for col in st.session_state['combined_results_d'].columns 
                                         if col in group_d_results.columns], 
                                errors='ignore'
                            ),
                            group_d_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_d']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_d'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_d']
    else:
        st.warning("Please upload a CSV file with SMILES data first.")


with Group_E:
    st.header("Heteroatmos related MolD")
    st.write("These descriptors focus on the heteroatoms present in the macrocycle.")
    if 'data' in st.session_state:
        data = st.session_state['data']
        # Add calculate button
        if st.button("Calculate Group E MolDs"):
            with st.spinner("Calculating Group E descriptors..."):
                group_e_results = calculate_group_e(data)
                
                if group_e_results is not None:
                    # Store results in session state
                    st.session_state['group_e_results'] = group_e_results
                    
                    # Display results
                    st.subheader("Group E Results")
                    st.write('👏 Calculated Group E descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_e' not in st.session_state:
                        st.session_state['combined_results_e'] = pd.concat([data, group_e_results], axis=1)
                    else:
                        st.session_state['combined_results_e'] = pd.concat([
                            st.session_state['combined_results_e'].drop(
                                columns=[col for col in st.session_state['combined_results_e'].columns 
                                         if col in group_e_results.columns], 
                                errors='ignore'
                            ),
                            group_e_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_e']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_e'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_e']
    else:   
        st.warning("Please upload a CSV file with SMILES data first.")


with Group_F:
    st.header("Functional Group related information")
    st.write("These descriptors focus on the functional groups present in the macrocycle.")
    if 'data' in st.session_state:
        data = st.session_state['data']
        # Add calculate button
        if st.button("Calculate Group F MolDs"):
            with st.spinner("Calculating Group F descriptors..."):
                group_f_results = calculate_group_f(data)
                
                if group_f_results is not None:
                    # Store results in session state
                    st.session_state['group_f_results'] = group_f_results
                    
                    # Display results
                    st.subheader("Group F Results")
                    st.write('👏 Calculated Group F descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_f' not in st.session_state:
                        st.session_state['combined_results_f'] = pd.concat([data, group_f_results], axis=1)
                    else:
                        st.session_state['combined_results_f'] = pd.concat([
                            st.session_state['combined_results_f'].drop(
                                columns=[col for col in st.session_state['combined_results_f'].columns 
                                         if col in group_f_results.columns], 
                                errors='ignore'
                            ),
                            group_f_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_f']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_f'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_f']
    else:   
        st.warning("Please upload a CSV file with SMILES data first.")

with Group_G:
    st.header("The RING interactions with the MC RINGs related molecular descriptors")
    st.write("These descriptors focus on the interactions between the macrocycle and its rings.")
    if 'data' in st.session_state:
        data = st.session_state['data']
        # Add calculate button
        if st.button("Calculate Group G MolDs"):
            with st.spinner("Calculating Group G descriptors..."):
                group_g_results = calculate_group_g(data)
                
                if group_g_results is not None:
                    # Store results in session state
                    st.session_state['group_g_results'] = group_g_results
                    
                    # Display results
                    st.subheader("Group G Results")
                    st.write('👏 Calculated Group G descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_g' not in st.session_state:
                        st.session_state['combined_results_g'] = pd.concat([data, group_g_results], axis=1)
                    else:
                        st.session_state['combined_results_g'] = pd.concat([
                            st.session_state['combined_results_g'].drop(
                                columns=[col for col in st.session_state['combined_results_g'].columns 
                                         if col in group_g_results.columns], 
                                errors='ignore'
                            ),
                            group_g_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_g']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_g'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_g']
    else:   
        st.warning("Please upload a CSV file with SMILES data first.")

with Group_H:
    st.header("Topological and connectivity descriptors")
    st.write("These descriptors focus on the topological and connectivity features of the macrocycle.")
    if 'data' in st.session_state:
        data = st.session_state['data']
        # Add calculate button
        if st.button("Calculate Group H MolDs"):
            with st.spinner("Calculating Group H descriptors..."):
                group_h_results = calculate_group_h(data)
                
                if group_h_results is not None:
                    # Store results in session state
                    st.session_state['group_h_results'] = group_h_results
                    
                    # Display results
                    st.subheader("Group H Results")
                    st.write('👏 Calculated Group H descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_h' not in st.session_state:
                        st.session_state['combined_results_h'] = pd.concat([data, group_h_results], axis=1)
                    else:
                        st.session_state['combined_results_h'] = pd.concat([
                            st.session_state['combined_results_h'].drop(
                                columns=[col for col in st.session_state['combined_results_h'].columns 
                                         if col in group_h_results.columns], 
                                errors='ignore'
                            ),
                            group_h_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_h']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_h'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_h']
    else:   
        st.warning("Please upload a CSV file with SMILES data first.")

with Group_I:
    st.header("pKa related MolD")
    st.write("Upload data and implement Group I calculations here.")
    st.write(""" 
    ⚠️ Attention: These MolDs were calculated by a Graph Neural Network model so it might take longer time.You can try on [MolGpka](https://xundrug.cn/molgpka) instead.
    """)
    if 'data' in st.session_state:
        data = st.session_state['data']
        # Add calculate button
        if st.button("Calculate Group I MolDs"):
            with st.spinner("Calculating Group I descriptors..."):
                group_i_results = calculate_group_i(data)
                
                if group_i_results is not None:
                    # Store results in session state
                    st.session_state['group_i_results'] = group_i_results
                    
                    # Display results
                    st.subheader("Group I Results")
                    st.write('👏 Calculated Group I descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_i' not in st.session_state:
                        st.session_state['combined_results_i'] = pd.concat([data, group_i_results], axis=1)
                    else:
                        st.session_state['combined_results_i'] = pd.concat([
                            st.session_state['combined_results_i'].drop(
                                columns=[col for col in st.session_state['combined_results_i'].columns 
                                         if col in group_i_results.columns], 
                                errors='ignore'
                            ),
                            group_i_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_i']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_i'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_i']
    else:   
        st.warning("Please upload a CSV file with SMILES data first.")

with All:
    st.header("Calculate All MolDs")
    st.write("This section allows you to calculate all molecular descriptors at once.")
    
    # Check if data is loaded
    if 'data' in st.session_state:
        data = st.session_state['data']
        
        # Add calculate button
        if st.button("Calculate All MolDs"):
            with st.spinner("Calculating all descriptors..."):
                all_results = calculate_all(data)
                
                if all_results is not None:
                    # Store results in session state
                    st.session_state['all_results'] = all_results
                    
                    # Display results
                    st.subheader("All Results")
                    st.write('👏 Calculated all descriptors completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results_all' not in st.session_state:
                        st.session_state['combined_results_all'] = pd.concat([data, all_results], axis=1)
                    else:
                        st.session_state['combined_results_all'] = pd.concat([
                            st.session_state['combined_results_all'].drop(
                                columns=[col for col in st.session_state['combined_results_all'].columns 
                                         if col in all_results.columns], 
                                errors='ignore'
                            ),
                            all_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results_all']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results_all'].to_csv(index=False),
                        file_name=f"mold_results_{uploaded_file.name}",
                        mime="text/csv"
                    )

                    # Display the results dataframe
                    st.session_state['combined_results_all']
    else:   
        st.warning("Please upload a CSV file with SMILES data first.")

