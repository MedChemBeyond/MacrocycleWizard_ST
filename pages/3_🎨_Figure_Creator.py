# Import modules/packages
import streamlit as st
import pandas as pd
import os
import tempfile
import zipfile
import io
import streamlit.components.v1 as components
from MacrocycleWizard.CreateFig.FigGenerator import MoleculeVisualizer
from MacrocycleWizard.Onion.Onion import OnionAnalyzer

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


tab1, tab2 = st.tabs(["🏭 Batch Figure Creation", "🧅 Single Molecule Onion Visualisation"])
with tab1: 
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
            "Molecule Names in Figures:",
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
                help="Highlight the macrocycle ring with a soft peach halo"
            )
            color_atoms = st.checkbox(
                "Colour heteroatoms",
                value=False,
                help="Colour heteroatom labels (O red, N blue, S yellow, ...). "
                     "Unchecked: all-black labels, as in ChemDraw."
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
                            legend_font_size=legend_font_size,
                            color_atoms=color_atoms
                        )
                        file_extension = "png"

                    elif output_format == "SVG":
                        visualizer.generate_svg(
                            mol_ids=mol_ids,
                            output_dir=output_dir,
                            highlight_ring=highlight_ring,
                            img_size=img_size,
                            legend_font_size=legend_font_size,
                            color_atoms=color_atoms
                        )
                        file_extension = "svg"

                    else:  # Both
                        visualizer.generate_both(
                            mol_ids=mol_ids,
                            output_dir=output_dir,
                            highlight_ring=highlight_ring,
                            img_size=img_size,
                            legend_font_size=legend_font_size,
                            color_atoms=color_atoms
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

with tab2:
    st.subheader("Single Molecule Onion Visualisation")
    st.write("Enter a SMILES string and click 'Visualise onions' to see different onion representations.")
    st.markdown("""
<p>Example SMILES: '<b>[H][C@@]12[C@@H](C)C(=O)[C@H](C)C[C@@](C)(OC)[C@H](O[C@@H]3O[C@H](C)C[C@@H]([C@H]3O)N(C)C)[C@@H](C)C(=O)[C@@H](C)C(=O)O[C@H](CC)[C@@]1(C)OC(=O)N2CCCCN1C=NC(=C1)C1=CC=CN=C1</b>' (Telithromycin)</p>
""", unsafe_allow_html=True)
    
    # Input for SMILES
    smiles_input = st.text_input("SMILES", placeholder="Enter SMILES representation of a molecule")
    
    # Add button to trigger analysis with a unique key
    if st.button("Visualise onions", key="visualize_button"):
        if smiles_input:
            try:
                # Analyze the onion
                with st.spinner("Analyzing molecule structure..."):
                    onion_analyzer = OnionAnalyzer([smiles_input])
                    onion_results = onion_analyzer.get_all_onion_layers()

                # Show results
                st.success("Onion Analysis completed successfully.")
                
                onion_layers = [
                    {
                        "name": "Original Molecule",
                        "column": "SMILES",
                        "representation": smiles_input,
                        "highlight_ring": True,
                    },
                    {
                        "name": "Macrocycle Ring",
                        "column": "Macrocycle_Ring_SMILES",
                        "representation": onion_results.at[0, "Macrocycle_Ring_SMILES"],
                        "highlight_ring": True,
                    },
                    {
                        "name": "Peripheral Layer",
                        "column": "Macrocycle_Peripheral_SMILES",
                        "representation": onion_results.at[0, "Macrocycle_Peripheral_SMILES"],
                        "highlight_ring": True,
                    },
                    {
                        "name": "Alpha Atoms Layer",
                        "column": "Macrocycle_Alpha_Atoms_SMILES",
                        "representation": onion_results.at[0, "Macrocycle_Alpha_Atoms_SMILES"],
                        "highlight_ring": True,
                    },
                    {
                        "name": "Substituent Layer",
                        "column": "Macrocycle_Substituent_SMILES",
                        "representation": onion_results.at[0, "Macrocycle_Substituent_SMILES"],
                        "highlight_ring": True,
                    },
                ]
                
                with tempfile.TemporaryDirectory() as temp_dir:
                    onion_tabs = st.tabs([layer["name"] for layer in onion_layers])
                    
                    for i, (onion_tab, layer) in enumerate(zip(onion_tabs, onion_layers)):
                        with onion_tab:
                            representation = layer["representation"]
                            if pd.isna(representation):
                                representation = ""
                            representation = str(representation)
                            
                            st.write(f"**{layer['column']}:**")
                            st.text(representation)
                            
                            if representation:
                                try:
                                    mol_id = f"onion_{i}"
                                    visualizer = MoleculeVisualizer([representation])
                                    visualizer.generate_png(
                                        mol_ids=[mol_id],
                                        output_dir=temp_dir,
                                        highlight_ring=layer["highlight_ring"],
                                        img_size=(600, 600),
                                        legend_font_size=20
                                    )
                                    
                                    img_path = os.path.join(temp_dir, f"{mol_id}.png")
                                    
                                    if os.path.exists(img_path):
                                        st.image(img_path, caption=layer["name"], width=600)
                                    else:
                                        st.warning("Could not generate image for this onion layer.")
                                except Exception as e:
                                    st.error(f"Error generating image: {str(e)}")
                                    import traceback
                                    st.code(traceback.format_exc())
                            else:
                                st.info("No structure available for this onion layer.")
                
                with st.expander("Show all Onion representations"):
                    st.dataframe(onion_results)
                    
                # Allow download of results
                st.download_button(
                    label="Download Results",
                    data=onion_results.to_csv(index=False),
                    file_name="single_molecule_onion_analysis.csv",
                    mime="text/csv"
                )
                
            except Exception as e:
                st.error(f"Error analyzing molecule: {str(e)}")
                st.info("Please check that the SMILES string is valid.")
                import traceback
                st.code(traceback.format_exc())
        else:
            st.warning("Please enter a SMILES string first.")

# Footer
st.markdown("---")
st.markdown("""
###### 🇪🇺 This project has received funding from the European Union's HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
""")
