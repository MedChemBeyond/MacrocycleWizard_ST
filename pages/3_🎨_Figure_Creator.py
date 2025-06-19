# Import modules/packages
import streamlit as st
import pandas as pd
import os
import tempfile
import zipfile
import io
import streamlit.components.v1 as components
from MacrocycleWizard.image import process_molecules

# Page setup
st.set_page_config(page_title='Figure Creator', page_icon='🎨', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title("🎨 Figure Creator")

# Add file uploader to the main page
st.header("Data Upload")
uploaded_file = st.file_uploader("Upload CSV file with 'SMILES' column", type=["csv"])

st.markdown("""
            ⚠️We suggest refreshing the page if you want to upload a new file.
            """)



# Function to create a zip file of images (PNG or SVG)
def create_zip_from_dir(dir_path, file_extension):
    zip_buffer = io.BytesIO()
    with zipfile.ZipFile(zip_buffer, "w", zipfile.ZIP_DEFLATED) as zip_file:
        for root, _, files in os.walk(dir_path):
            for file in files:
                if file.endswith(f'.{file_extension}'):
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
            
            # Settings for image creation
            st.header("Image Creation Settings")
            
            col1, col2, col3 = st.columns(3)
            
            with col1:
                # Option to choose output format
                output_format = st.selectbox(
                    "Select output format:",
                    options=["PNG", "SVG"],
                    index=0
                )
            
            with col2:
                # Option to use a specific column for molecule IDs
                id_options = ['Default (Molecule_N)'] + list(df.columns)
                id_column = st.selectbox(
                    "Select column to use as molecule ID (optional):",
                    options=id_options
                )
            
            with col3:
                # Option to set a custom output directory name
                default_dir_name = f"molecule_images_{output_format.lower()}"
                output_dir_name = st.text_input("Output folder name:", value=default_dir_name)
            
            # Create button to generate images
            if st.button(f"Generate {output_format} Images"):
                with st.spinner(f"Generating {output_format} images..."):
                    # Extract SMILES list
                    smiles_list = df['SMILES'].tolist()
                    
                    # Determine molecule IDs
                    mol_ids = None
                    if id_column != 'Default (Molecule_N)':
                        mol_ids = df[id_column].astype(str).tolist()
                    
                    # Create a temporary directory for the images
                    with tempfile.TemporaryDirectory() as temp_dir:
                        output_dir = os.path.join(temp_dir, output_dir_name)
                        
                        # Process molecules to create images
                        process_molecules(smiles_list, mol_ids=mol_ids, output_dir=output_dir, output_format=output_format.lower())
                        
                        # Count images created
                        file_extension = output_format.lower()
                        created_files = [f for f in os.listdir(output_dir) if f.endswith(f'.{file_extension}')]
                        
                        if created_files:
                            st.success(f"Successfully created {len(created_files)} {output_format} images!")
                            
                            # Create a zip file containing all images for download
                            zip_buffer = create_zip_from_dir(output_dir, file_extension)
                            
                            # Create download button
                            st.download_button(
                                label=f"Download {output_format} Images as ZIP",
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
                                    if output_format.lower() == "png":
                                        st.image(image_path, caption=example_files[i])
                                    else:  # SVG
                                        # For SVG, read the file content and display using components
                                        with open(image_path, 'r') as f:
                                            svg_content = f.read()
                                        st.markdown(f"**{example_files[i]}**")
                                        # Wrap SVG in HTML container with proper styling
                                        html_content = f"""
                                        <div style="display: flex; justify-content: center; align-items: center; padding: 10px;">
                                            {svg_content}
                                        </div>
                                        """
                                        components.html(html_content, height=650)
                        else:
                            st.error(f"No {output_format} images were created. Please check your SMILES data.")
        else:
            st.error("Error: The uploaded CSV file must contain a 'SMILES' column.")
    except Exception as e:
        st.error(f"Error reading the file: {e}")
else:
    # Show instructions when no file is uploaded
    st.info("""
    ### Instructions:
    1. Upload a CSV file containing a 'SMILES' column
    2. Choose output format (PNG or SVG)
    3. Configure image generation settings
    4. Click 'Generate Images' to create molecular structure visualizations
    5. Download the generated images as a ZIP file
    
    This tool uses RDKit to convert SMILES strings to visual molecular structures.
    
    **Format Options:**
    - **PNG**: Raster images, suitable for most uses
    - **SVG**: Vector images, scalable and editable
    """)