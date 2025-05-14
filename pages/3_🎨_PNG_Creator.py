# Import modules/packages
import streamlit as st
import pandas as pd
import os
import tempfile
import zipfile
import io
from MacrocycleWizard.image import process_molecules

# Page setup
st.set_page_config(page_title='PNG Creator', page_icon='🎨', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title("🎨 PNG Creator")

# Add file uploader to the main page
st.header("Data Upload")
uploaded_file = st.file_uploader("Upload CSV file with 'SMILES' column", type=["csv"])

st.markdown("""
            ⚠️We suggest refreshing the page if you want to upload a new file.
            """)



# Function to create a zip file of PNGs
def create_zip_from_dir(dir_path):
    zip_buffer = io.BytesIO()
    with zipfile.ZipFile(zip_buffer, "w", zipfile.ZIP_DEFLATED) as zip_file:
        for root, _, files in os.walk(dir_path):
            for file in files:
                if file.endswith('.png'):
                    file_path = os.path.join(root, file)
                    arcname = os.path.relpath(file_path, dir_path)
                    zip_file.write(file_path, arcname)
    zip_buffer.seek(0)
    return zip_buffer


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
        
        # Check if SMILES column exists
        if 'SMILES' in df.columns:
            st.success("SMILES column found in the data.")
            
            # Settings for PNG creation
            st.header("PNG Creation Settings")
            
            col1, col2 = st.columns(2)
            
            with col1:
                # Option to use a specific column for molecule IDs
                id_options = ['Default (Molecule_N)'] + list(df.columns)
                id_column = st.selectbox(
                    "Select column to use as molecule ID (optional):",
                    options=id_options
                )
            
            with col2:
                # Option to set a custom output directory name
                default_dir_name = "molecule_images"
                output_dir_name = st.text_input("Output folder name:", value=default_dir_name)
            
            # Create button to generate PNGs
            if st.button("Generate PNG Images"):
                with st.spinner("Generating PNG images..."):
                    # Extract SMILES list
                    smiles_list = df['SMILES'].tolist()
                    
                    # Determine molecule IDs
                    mol_ids = None
                    if id_column != 'Default (Molecule_N)':
                        mol_ids = df[id_column].astype(str).tolist()
                    
                    # Create a temporary directory for the images
                    with tempfile.TemporaryDirectory() as temp_dir:
                        output_dir = os.path.join(temp_dir, output_dir_name)
                        
                        # Process molecules to create PNGs
                        process_molecules(smiles_list, mol_ids=mol_ids, output_dir=output_dir)
                        
                        # Count images created
                        created_files = [f for f in os.listdir(output_dir) if f.endswith('.png')]
                        
                        if created_files:
                            st.success(f"Successfully created {len(created_files)} PNG images!")
                            
                            # Create a zip file containing all PNGs for download
                            zip_buffer = create_zip_from_dir(output_dir)
                            
                            # Create download button
                            st.download_button(
                                label="Download PNG Images as ZIP",
                                data=zip_buffer,
                                file_name=f"{output_dir_name}.zip",
                                mime="application/zip"
                            )
                            
                            # Display a few examples
                            st.subheader("Example Images")
                            
                            # Display up to 3 images as examples
                            example_files = created_files[:3]
                            cols = st.columns(len(example_files))
                            
                            for i, col in enumerate(cols):
                                with col:
                                    image_path = os.path.join(output_dir, example_files[i])
                                    st.image(image_path, caption=example_files[i])
                        else:
                            st.error("No PNG images were created. Please check your SMILES data.")
        else:
            st.error("Error: The uploaded CSV file must contain a 'SMILES' column.")
    except Exception as e:
        st.error(f"Error reading the file: {e}")
else:
    # Show instructions when no file is uploaded
    st.info("""
    ### Instructions:
    1. Upload a CSV file containing a 'SMILES' column
    2. Configure PNG generation settings
    3. Click 'Generate PNG Images' to create molecular structure visualizations
    4. Download the generated images as a ZIP file
    
    This tool uses RDKit to convert SMILES strings to visual molecular structures.
    """)
    
