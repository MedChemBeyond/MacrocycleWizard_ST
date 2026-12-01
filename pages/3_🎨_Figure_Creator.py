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
from sidebar_logo import render_sidebar_logo

# Page setup
st.set_page_config(
    page_title='Figure Creator', 
    page_icon='🎨', 
    layout="wide", 
    initial_sidebar_state="auto", 
    menu_items=None
)
render_sidebar_logo()
st.title("🎨 Figure Creator")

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


def _sanitize_folder_name(name, default="molecule_images"):
    cleaned = "".join(c if c.isalnum() or c in ("_", "-") else "_" for c in str(name).strip())
    return cleaned or default


tab1, tab2 = st.tabs(["🏭 Batch Figure Creation", "🧅 Single Molecule Onion Visualisation"])
with tab1:
    if 'data' not in st.session_state:
        st.warning("⚠️ No data loaded. Please upload a CSV file on the main page first to use Batch Figure Creation.")
    else:
        df = st.session_state['data']
        st.success(f"✅ Data: {st.session_state.get('previous_file', 'Unknown file')} ({df.shape[0]} rows)")
        st.subheader("📊 Data Preview")
        st.dataframe(df.head(5))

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
        else:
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
                        smiles_list = df['SMILES'].tolist()
                        mol_ids = None
                        if id_column != 'Default (Molecule_N)':
                            mol_ids = df[id_column].astype(str).tolist()

                        safe_dir_name = _sanitize_folder_name(output_dir_name, default_dir_name)

                        with tempfile.TemporaryDirectory() as temp_dir:
                            output_dir = os.path.join(temp_dir, safe_dir_name)
                            img_size = (img_width, img_height)
                            fig_errors = []

                            def _render_batch(batch_smiles, batch_ids):
                                vis = MoleculeVisualizer(batch_smiles)
                                if output_format == "PNG":
                                    vis.generate_png(
                                        mol_ids=batch_ids,
                                        output_dir=output_dir,
                                        highlight_ring=highlight_ring,
                                        img_size=img_size,
                                        legend_font_size=legend_font_size,
                                        color_atoms=color_atoms
                                    )
                                elif output_format == "SVG":
                                    vis.generate_svg(
                                        mol_ids=batch_ids,
                                        output_dir=output_dir,
                                        highlight_ring=highlight_ring,
                                        img_size=img_size,
                                        legend_font_size=legend_font_size,
                                        color_atoms=color_atoms
                                    )
                                else:
                                    vis.generate_both(
                                        mol_ids=batch_ids,
                                        output_dir=output_dir,
                                        highlight_ring=highlight_ring,
                                        img_size=img_size,
                                        legend_font_size=legend_font_size,
                                        color_atoms=color_atoms
                                    )

                            file_extension = "png" if output_format == "PNG" else ("svg" if output_format == "SVG" else None)

                            effective_ids = mol_ids if mol_ids is not None else [f"Molecule_{i + 1}" for i in range(len(smiles_list))]
                            try:
                                _render_batch(smiles_list, effective_ids)
                            except Exception:
                                for row_idx, (smi, mid) in enumerate(zip(smiles_list, effective_ids)):
                                    try:
                                        _render_batch([smi], [mid])
                                    except Exception as mol_err:
                                        fig_errors.append({
                                            "Row": row_idx + 1,
                                            "ID": mid,
                                            "SMILES": smi,
                                            "Reason": str(mol_err),
                                        })

                            created_files = []
                            if os.path.isdir(output_dir):
                                if file_extension:
                                    created_files = [f for f in os.listdir(output_dir) if f.endswith(f'.{file_extension}')]
                                else:
                                    created_files = [f for f in os.listdir(output_dir) if f.endswith('.png') or f.endswith('.svg')]

                            if created_files or fig_errors:
                                cache = {
                                    "output_format": output_format,
                                    "safe_dir_name": safe_dir_name,
                                    "created_count": len(created_files),
                                    "img_height": img_height,
                                    "downloads": [],
                                    "examples": [],
                                    "errors": fig_errors,
                                }
                                if created_files:
                                    if output_format == "Both (PNG + SVG)":
                                        png_files = [f for f in created_files if f.endswith('.png')]
                                        svg_files = [f for f in created_files if f.endswith('.svg')]
                                        if png_files:
                                            cache["downloads"].append((
                                                f"📦 Download PNG Images ({len(png_files)} files)",
                                                create_zip_from_dir(output_dir, "png").getvalue(),
                                                f"{safe_dir_name}_png.zip",
                                            ))
                                        if svg_files:
                                            cache["downloads"].append((
                                                f"📦 Download SVG Images ({len(svg_files)} files)",
                                                create_zip_from_dir(output_dir, "svg").getvalue(),
                                                f"{safe_dir_name}_svg.zip",
                                            ))
                                        example_files = png_files[:3]
                                    else:
                                        cache["downloads"].append((
                                            f"📦 Download {output_format} Images as ZIP ({len(created_files)} files)",
                                            create_zip_from_dir(output_dir, file_extension).getvalue(),
                                            f"{safe_dir_name}.zip",
                                        ))
                                        example_files = [f for f in created_files if f.endswith(f'.{file_extension}')][:3]

                                    for fname in example_files:
                                        fpath = os.path.join(output_dir, fname)
                                        if fname.endswith('.png'):
                                            with open(fpath, 'rb') as f:
                                                cache["examples"].append(("png", fname, f.read()))
                                        else:
                                            with open(fpath, 'r', encoding='utf-8') as f:
                                                cache["examples"].append(("svg", fname, f.read()))

                                st.session_state["fig_zip_cache"] = cache
                            else:
                                st.error("❌ No images were created. Please check your SMILES data.")

                    except Exception as e:
                        st.error(f"❌ An error occurred during image generation: {str(e)}")
                        st.exception(e)

            if "fig_zip_cache" in st.session_state:
                cache = st.session_state["fig_zip_cache"]
                fig_errors = cache.get("errors", [])
                if fig_errors:
                    st.warning(
                        f"⚠️ Skipped {len(fig_errors)} molecule(s) due to rendering errors. "
                        f"Successfully created {cache['created_count']} image(s)."
                    )
                    errors_df = pd.DataFrame(fig_errors)
                    with st.expander(f"📋 View Skipped Molecules Report ({len(fig_errors)} error(s))", expanded=True):
                        st.dataframe(errors_df)
                        st.download_button(
                            label="📥 Download Skipped Molecules Report (CSV)",
                            data=errors_df.to_csv(index=False),
                            file_name="figure_creator_skipped_report.csv",
                            mime="text/csv",
                            key="download_fig_error_report",
                        )
                else:
                    st.success(f"✅ Successfully created {cache['created_count']} image(s)!")

                if cache["downloads"]:
                    st.markdown("---")
                    st.subheader("📥 Download Images")

                    dl_cols = st.columns(len(cache["downloads"])) if len(cache["downloads"]) > 1 else [st.container()]
                    for col, (label, data_bytes, zip_name) in zip(dl_cols, cache["downloads"]):
                        with col:
                            st.download_button(
                                label=label,
                                data=data_bytes,
                                file_name=zip_name,
                                mime="application/zip",
                            )

                if cache["examples"]:
                    st.markdown("---")
                    st.subheader("🖼️ Example Images")
                    cols = st.columns(min(len(cache["examples"]), 3))
                    for col, (kind, fname, payload) in zip(cols, cache["examples"]):
                        with col:
                            if kind == "png":
                                st.image(payload, caption=fname)
                            else:
                                st.markdown(f"**{fname}**")
                                html_content = f"""
                                <div style="display: flex; justify-content: center; align-items: center; padding: 10px; border: 1px solid #ddd; border-radius: 5px;">
                                    {payload}
                                </div>
                                """
                                components.html(html_content, height=cache["img_height"] + 50)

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
