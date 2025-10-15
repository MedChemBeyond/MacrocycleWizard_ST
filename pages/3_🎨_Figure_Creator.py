# Import modules/packages
import streamlit as st
import pandas as pd
import os
import tempfile
import zipfile
import io
import streamlit.components.v1 as components
from MacrocycleWizard.CreateFig.FigGenerator import MoleculeVisualizer

# Page setup
st.set_page_config(
    page_title='Figure Creator', 
    page_icon='🎨', 
    layout="wide", 
    initial_sidebar_state="auto", 
    menu_items=None
)
st.title("🎨 Figure Creator")

# Check if data is loaded
if 'data' not in st.session_state:
    st.warning("⚠️ No data loaded. Please upload a CSV file on the main page first.")
    st.stop()
else:
    df = st.session_state['data']
    st.success(f"✅ Data: {st.session_state.get('previous_file', 'Unknown file')} ({df.shape[0]} rows)")


# Function to create a zip file of images (PNG or SVG)
def create_zip_from_dir(dir_path, file_extension):
    """Create a zip file containing all images with the specified extension"""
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


# Display dataframe preview
st.subheader("📊 Data Preview")
st.dataframe(df.head(5))

# Check if SMILES column exists
if 'SMILES' not in df.columns:
    st.error("❌ Error: The uploaded CSV file must contain a 'SMILES' column.")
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
    st.stop()

st.success("✅ SMILES column found in the data.")

# Image Creation Settings
st.header("⚙️ Image Creation Settings")

# Basic Settings
st.subheader("Basic Settings")
col1, col2, col3 = st.columns(3)

with col1:
    output_format = st.selectbox(
        "Output format:",
        options=["PNG", "SVG", "Both (PNG + SVG)"],
        index=0,
        help="Choose the image format for molecular structures"
    )

with col2:
    id_options = ['Default (Molecule_N)'] + list(df.columns)
    id_column = st.selectbox(
        "Molecule ID column:",
        options=id_options,
        help="Select a column to use as molecule identifier"
    )

with col3:
    default_dir_name = f"molecule_images_{output_format.lower().replace(' ', '_').replace('(', '').replace(')', '').replace('+', 'and')}"
    output_dir_name = st.text_input(
        "Output folder name:", 
        value=default_dir_name,
        help="Name of the folder containing generated images"
    )

# Advanced Settings (expandable)
with st.expander("🔧 Advanced Settings", expanded=False):
    col4, col5, col6 = st.columns(3)
    
    with col4:
        highlight_ring = st.checkbox(
            "Highlight macrocycle ring",
            value=False,
            help="Highlight the macrocycle ring structure in red/pink"
        )
    
    with col5:
        img_width = st.number_input(
            "Image width (px):",
            min_value=200,
            max_value=2000,
            value=600,
            step=50,
            help="Width of generated images in pixels"
        )
    
    with col6:
        img_height = st.number_input(
            "Image height (px):",
            min_value=200,
            max_value=2000,
            value=600,
            step=50,
            help="Height of generated images in pixels"
        )
    
    legend_font_size = st.slider(
        "Legend font size:",
        min_value=10,
        max_value=50,
        value=24,
        step=2,
        help="Font size for molecule ID labels"
    )

# Generate button
st.markdown("---")
generate_button = st.button(
    f"🚀 Generate {output_format} Images",
    type="primary"
)

if generate_button:
    with st.spinner(f"⏳ Generating {output_format} images..."):
        try:
            # Extract SMILES list
            smiles_list = df['SMILES'].tolist()
            
            # Determine molecule IDs
            mol_ids = None
            if id_column != 'Default (Molecule_N)':
                mol_ids = df[id_column].astype(str).tolist()
            
            # Create a temporary directory for the images
            with tempfile.TemporaryDirectory() as temp_dir:
                output_dir = os.path.join(temp_dir, output_dir_name)
                
                # Initialize MoleculeVisualizer
                visualizer = MoleculeVisualizer(smiles_list)
                
                # Generate images based on selected format
                img_size = (img_width, img_height)
                
                if output_format == "PNG":
                    visualizer.generate_png(
                        mol_ids=mol_ids,
                        output_dir=output_dir,
                        highlight_ring=highlight_ring,
                        img_size=img_size,
                        legend_font_size=legend_font_size
                    )
                    file_extension = "png"
                    
                elif output_format == "SVG":
                    visualizer.generate_svg(
                        mol_ids=mol_ids,
                        output_dir=output_dir,
                        highlight_ring=highlight_ring,
                        img_size=img_size,
                        legend_font_size=legend_font_size
                    )
                    file_extension = "svg"
                    
                else:  # Both
                    visualizer.generate_both(
                        mol_ids=mol_ids,
                        output_dir=output_dir,
                        highlight_ring=highlight_ring,
                        img_size=img_size,
                        legend_font_size=legend_font_size
                    )
                    file_extension = None  # Will handle both formats
                
                # Count created files
                if file_extension:
                    created_files = [f for f in os.listdir(output_dir) if f.endswith(f'.{file_extension}')]
                else:
                    created_files = [f for f in os.listdir(output_dir) if f.endswith('.png') or f.endswith('.svg')]
                
                if created_files:
                    st.success(f"✅ Successfully created {len(created_files)} image(s)!")
                    
                    # Create download section
                    st.markdown("---")
                    st.subheader("📥 Download Images")
                    
                    if output_format == "Both (PNG + SVG)":
                        # Create separate zip files for PNG and SVG
                        col_download1, col_download2 = st.columns(2)
                        
                        with col_download1:
                            png_files = [f for f in os.listdir(output_dir) if f.endswith('.png')]
                            if png_files:
                                zip_buffer_png = create_zip_from_dir(output_dir, "png")
                                st.download_button(
                                    label=f"📦 Download PNG Images ({len(png_files)} files)",
                                    data=zip_buffer_png,
                                    file_name=f"{output_dir_name}_png.zip",
                                    mime="application/zip"
                                )
                        
                        with col_download2:
                            svg_files = [f for f in os.listdir(output_dir) if f.endswith('.svg')]
                            if svg_files:
                                zip_buffer_svg = create_zip_from_dir(output_dir, "svg")
                                st.download_button(
                                    label=f"📦 Download SVG Images ({len(svg_files)} files)",
                                    data=zip_buffer_svg,
                                    file_name=f"{output_dir_name}_svg.zip",
                                    mime="application/zip"
                                )
                    else:
                        # Single format download
                        zip_buffer = create_zip_from_dir(output_dir, file_extension)
                        st.download_button(
                            label=f"📦 Download {output_format} Images as ZIP ({len(created_files)} files)",
                            data=zip_buffer,
                            file_name=f"{output_dir_name}.zip",
                            mime="application/zip"
                        )
                    
                    # Display example images
                    st.markdown("---")
                    st.subheader("🖼️ Example Images")
                    
                    # Filter examples by format
                    if output_format == "PNG":
                        example_files = [f for f in created_files if f.endswith('.png')][:3]
                    elif output_format == "SVG":
                        example_files = [f for f in created_files if f.endswith('.svg')][:3]
                    else:
                        # Show PNG examples for "Both" option
                        example_files = [f for f in created_files if f.endswith('.png')][:3]
                    
                    if example_files:
                        cols = st.columns(min(len(example_files), 3))
                        
                        for i, col in enumerate(cols):
                            if i < len(example_files):
                                with col:
                                    image_path = os.path.join(output_dir, example_files[i])
                                    
                                    if example_files[i].endswith('.png'):
                                        st.image(image_path, caption=example_files[i])
                                    else:  # SVG
                                        with open(image_path, 'r') as f:
                                            svg_content = f.read()
                                        st.markdown(f"**{example_files[i]}**")
                                        html_content = f"""
                                        <div style="display: flex; justify-content: center; align-items: center; padding: 10px; border: 1px solid #ddd; border-radius: 5px;">
                                            {svg_content}
                                        </div>
                                        """
                                        components.html(html_content, height=img_height + 50)
                    
                else:
                    st.error(f"❌ No images were created. Please check your SMILES data.")
                    
        except Exception as e:
            st.error(f"❌ An error occurred during image generation: {str(e)}")
            st.exception(e)

# Footer
st.markdown("---")
st.markdown("""
###### 🇪🇺 This project has received funding from the European Union's HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
""")