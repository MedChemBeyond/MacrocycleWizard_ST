# Import modules/packages
import streamlit as st
import pandas as pd
from MacrocycleWizard.scaffold import ScaffoldAnalyzer
from MacrocycleWizard.image import process_molecules
import io
from PIL import Image
import time
import os
#Page setup
st.set_page_config(page_title='Scaffold Analysis', page_icon='🏗️', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title("🏗️ Scaffold Analysis")


# Add file uploader to the main page
st.header("Data Upload")
uploaded_file = st.file_uploader("Upload CSV file with 'SMILES' column", type=["csv"])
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


def get_scaffold_analysis():
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        scaffold_analyzer = ScaffoldAnalyzer(smiles_list)
        progress_bar.progress(0.1)
        status_text.text("Calculating scaffold representations...")
        result_df = scaffold_analyzer.get_all_scaffolds()
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        st.success("Scaffold analysis completed successfully.")
        return result_df
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None



# Create tabs
tab1, tab2 = st.tabs(["File Analysis", "Single Molecule Visualisation"])

# Tab 1: File Analysis (原有功能)
with tab1:
    st.subheader("Scaffold Analysis from File")
    st.write("This tool analyzes the scaffold of molecules based on their SMILES representation.")
    # Check if data is loaded
    if 'data' in st.session_state:
        data = st.session_state['data']
        # Add calculate button
        if st.button("Analyse Scaffolds"):
            with st.spinner("Calculating..."):
                scaffold_results = get_scaffold_analysis()
                
                if scaffold_results is not None:
                    # Store results in session state
                    st.session_state['scaffold_results'] = scaffold_results
                    
                    # Display results
                    st.subheader("Scaffold Analysis Results")
                    st.write('👏 Scaffold analysis completed. Click here to download 🍾')
                    
                    # Combine with original data
                    if 'combined_results' not in st.session_state:
                        st.session_state['combined_results'] = pd.concat([data, scaffold_results], axis=1)
                    else:
                        st.session_state['combined_results'] = pd.concat([
                            st.session_state['combined_results'].drop(
                                columns=[col for col in st.session_state['combined_results'].columns 
                                         if col in scaffold_results.columns], 
                                errors='ignore'
                            ),
                            scaffold_results
                        ], axis=1)
                        st.session_state['data'] = st.session_state['combined_results']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results'].to_csv(index=False),
                        file_name=f"scaffold_analysis_{uploaded_file.name}",
                        mime="text/csv"
                    )
                    # Display the results dataframe
                    st.session_state['combined_results']
    else:
        st.warning("Please upload a CSV file with SMILES data first.")

# Tab 2: Single Molecule Visualization
with tab2:
    st.subheader("Single Molecule Scaffold Visualisation")
    st.write("Enter a SMILES string and click 'Visualise Scaffolds' to see different scaffold representations.")
    st.markdown("""
<p>Example SMILES: '<b>[H][C@@]12[C@@H](C)C(=O)[C@H](C)C[C@@](C)(OC)[C@H](O[C@@H]3O[C@H](C)C[C@@H]([C@H]3O)N(C)C)[C@@H](C)C(=O)[C@@H](C)C(=O)O[C@H](CC)[C@@]1(C)OC(=O)N2CCCCN1C=NC(=C1)C1=CC=CN=C1</b>' (Telithromycin)</p>
""", unsafe_allow_html=True)
    # Input for SMILES
    smiles_input = st.text_input("SMILES", placeholder="Enter SMILES representation of a molecule")
    
    # Add button to trigger analysis with a unique key
    if st.button("Visualise Scaffolds", key="visualize_button"):
        if smiles_input:
            try:
                # Create a temporary directory for images
                import tempfile
                temp_dir = tempfile.mkdtemp()
                
                # Analyze the scaffold
                with st.spinner("Analyzing molecule structure..."):
                    scaffold_analyzer = ScaffoldAnalyzer([smiles_input])
                    scaffold_results = scaffold_analyzer.get_all_scaffolds()
                
                # Show results
                st.success("Scaffold analysis completed successfully.")
                
                # Show all scaffold types in columns
                scaffold_types = [
                    ("Original Molecule", smiles_input),
                    ("Macrocycle Ring", scaffold_results["J01_Macrocycle_Ring_SMILES"][0]),
                    ("Peripheral Structure", scaffold_results["J02_Macrocycle_Peripheral_SMILES"][0]),
                    ("Ring (Non-stripped)", scaffold_results["J03_Macrocycle_Ring_SMILES_Nonstripped"][0]),
                    ("Murcko Scaffold", scaffold_results["J04_Murcko_Scaffold_SMILES"][0]),
                    ("Generic Murcko Scaffold", scaffold_results["J05_Generic_Murcko_Scaffold_SMILES"][0])
                ]
                
                # Create tabs for different scaffolds
                scaffold_tabs = st.tabs([s[0] for s in scaffold_types])
                
                # Process each scaffold type
                for i, (tab, (name, smiles)) in enumerate(zip(scaffold_tabs, scaffold_types)):
                    with tab:
                        st.write(f"**{name}:**")
                        st.text(smiles)
                        
                        if smiles:
                            # Generate image
                            try:
                                mol_id = f"scaffold_{i}"
                                process_molecules([smiles], [mol_id], temp_dir)
                                img_path = f"{temp_dir}/{mol_id}.png"
                                
                                # Display image
                                if os.path.exists(img_path):
                                    st.image(img_path, caption=name)
                                else:            
                                    st.warning("Could not generate image for this scaffold type.")
                            except Exception as e:
                                st.error(f"Error generating image: {str(e)}")
                        else:
                            st.info("No structure available for this scaffold type.")
                
                # Display the full DataFrame of SMILES
                with st.expander("Show all SMILES"):
                    st.dataframe(scaffold_results)
                    
                # Allow download of results
                st.download_button(
                    label="Download Results",
                    data=scaffold_results.to_csv(index=False),
                    file_name="single_molecule_scaffold_analysis.csv",
                    mime="text/csv"
                )
                
            except Exception as e:
                st.error(f"Error analyzing molecule: {str(e)}")
                st.info("Please check that the SMILES string is valid.")
        else:
            st.warning("Please enter a SMILES string first.")