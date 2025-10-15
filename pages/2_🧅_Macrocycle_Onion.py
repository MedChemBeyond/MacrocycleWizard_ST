# Import modules/packages
import streamlit as st
import pandas as pd
from MacrocycleWizard.Onion.Onion import OnionAnalyzer
from MacrocycleWizard.CreateFig import MoleculeVisualizer
import io
from PIL import Image
import time
import os
#Page setup
st.set_page_config(page_title='Macrocycle Onion', page_icon='🧅', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title("🧅 Macrocycle Onion")

uploaded_file = st.session_state.get('uploaded_file', None)
# Display dataframe preview



# 在其他页面开头添加
if 'data' not in st.session_state:
    st.warning("⚠️ No data loaded. Please upload a CSV file on the main page first.")
    st.stop()
else:
    df = st.session_state['data']
    st.success(f"✅  data: {st.session_state.get('previous_file', 'Unknown file')} ({df.shape[0]} rows)")

st.subheader("Data Preview")
st.dataframe(df.head(5))



def get_onion_analysis():
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None
    
    try:
        # Create progress bar
        progress_bar = st.progress(0)
        status_text = st.empty()
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].tolist()
        onion_analyzer = OnionAnalyzer(smiles_list)
        progress_bar.progress(0.1)
        status_text.text("Calculating onion representations...")
        result_df = onion_analyzer.get_all_onion_layers()
        progress_bar.progress(1.0)
        status_text.text("Calculations complete!")
        time.sleep(0.5)
        status_text.empty()
        progress_bar.empty()
        st.success("Onion Analysis completed successfully.")
        return result_df
    except Exception as e:
        st.error(f"Error in calculation: {str(e)}")
        return None



# Create tabs
tab1, tab2 = st.tabs(["File Analysis", "Single Molecule Visualisation"])

# Tab 1: File Analysis (原有功能)
with tab1:
    st.subheader("Onion Analysis from File")
    st.write("This tool analyzes the onion of molecules based on their SMILES representation.")
    
    # Check if data is loaded
    if 'data' in st.session_state:
        data = st.session_state['data']
        
        # Add calculate button
        if st.button("Analyse onions"):
            with st.spinner("Calculating..."):
                onion_results = get_onion_analysis()
                
                if onion_results is not None:
                    # Store results in session state
                    st.session_state['onion_results'] = onion_results
                    
                    # Display results
                    st.subheader("Onion Analysis Results")
                    st.write('👏 Onion Analysis completed. Click here to download 🍾')
                    
                    # Combine with original data - 修复重复列问题
                    if 'combined_results' not in st.session_state:
                        # 第一次合并：移除 onion_results 中与 data 重复的列
                        onion_cols_to_add = [col for col in onion_results.columns 
                                            if col not in data.columns]
                        st.session_state['combined_results'] = pd.concat(
                            [data, onion_results[onion_cols_to_add]], 
                            axis=1
                        )
                    else:
                        # 后续合并：先删除旧的 onion 列，再添加新的
                        combined = st.session_state['combined_results'].copy()
                        
                        # 删除已存在的 onion_results 列
                        cols_to_drop = [col for col in combined.columns 
                                       if col in onion_results.columns and col not in data.columns]
                        combined = combined.drop(columns=cols_to_drop, errors='ignore')
                        
                        # 只添加新的列（不在原始 data 中的列）
                        onion_cols_to_add = [col for col in onion_results.columns 
                                            if col not in data.columns]
                        st.session_state['combined_results'] = pd.concat(
                            [combined, onion_results[onion_cols_to_add]], 
                            axis=1
                        )
                    
                    # 移除任何可能的重复列（额外保险）
                    st.session_state['combined_results'] = st.session_state['combined_results'].loc[
                        :, ~st.session_state['combined_results'].columns.duplicated()
                    ]
                    
                    st.session_state['data'] = st.session_state['combined_results']
                    
                    # Allow download of results
                    st.download_button(
                        label="Download Results",
                        data=st.session_state['combined_results'].to_csv(index=False),
                        file_name=f"onion_analysis_{uploaded_file.name}",
                        mime="text/csv"
                    )
                    
                    # Display the results dataframe
                    st.dataframe(st.session_state['combined_results'])
    else:
        st.warning("Please upload a CSV file with SMILES data first.")

# Tab 2: Single Molecule Visualization
with tab2:
    st.subheader("Single Molecule onion Visualisation")
    st.write("Enter a SMILES string and click 'Visualise onions' to see different onion representations.")
    st.markdown("""
<p>Example SMILES: '<b>[H][C@@]12[C@@H](C)C(=O)[C@H](C)C[C@@](C)(OC)[C@H](O[C@@H]3O[C@H](C)C[C@@H]([C@H]3O)N(C)C)[C@@H](C)C(=O)[C@@H](C)C(=O)O[C@H](CC)[C@@]1(C)OC(=O)N2CCCCN1C=NC(=C1)C1=CC=CN=C1</b>' (Telithromycin)</p>
""", unsafe_allow_html=True)
    
    # Input for SMILES
    smiles_input = st.text_input("SMILES", placeholder="Enter SMILES representation of a molecule")
    
    # Add checkbox for highlighting ring
    #highlight_ring = st.checkbox("Highlight Macrocycle Ring", value=True, key="highlight_checkbox")
    
    # Add button to trigger analysis with a unique key
    if st.button("Visualise onions", key="visualize_button"):
        if smiles_input:
            try:
                # Create a temporary directory for images
                import tempfile
                temp_dir = tempfile.mkdtemp()
                
                # Analyze the onion
                with st.spinner("Analyzing molecule structure..."):
                    onion_analyzer = OnionAnalyzer([smiles_input])
                    onion_results = onion_analyzer.get_all_onion_layers()

                # Show results
                st.success("Onion Analysis completed successfully.")
                
                # Show all onion types in columns
                onion_types = [
                    ("Original Molecule", smiles_input, False),  # Don't highlight original
                    ("Macrocycle Ring", onion_results["Macrocycle_Ring_SMILES"][0], True),  # Highlight ring
                    ("Peripheral Structure", onion_results["Macrocycle_Peripheral_SMILES"][0], False),
                    ("Ring (Non-stripped)", onion_results["Macrocycle_Ring_SMILES_Nonstripped"][0], True),
                ]
                
                # Create tabs for different onions
                onion_tabs = st.tabs([s[0] for s in onion_types])
                
                # Process each onion type
                for i, (tab, (name, smiles, should_highlight)) in enumerate(zip(onion_tabs, onion_types)):
                    with tab:
                        st.write(f"**{name}:**")
                        st.text(smiles)
                        
                        if smiles:
                            # Generate image
                            try:
                                mol_id = f"onion_{i}"
                                
                                # 正确的调用方式：先实例化类，再调用方法
                                visualizer = MoleculeVisualizer([smiles])
                                
                                # 决定是否高亮显示（只对包含 ring 的结构高亮）
                                #do_highlight = highlight_ring and should_highlight
                                
                                # 调用 generate_png 方法
                                visualizer.generate_png(
                                    mol_ids=[mol_id],
                                    output_dir=temp_dir,
                                    highlight_ring=True,
                                    img_size=(600, 600),
                                    legend_font_size=20
                                )
                                
                                img_path = os.path.join(temp_dir, f"{mol_id}.png")
                                
                                # Display image - 兼容旧版本 Streamlit
                                if os.path.exists(img_path):
                                    st.image(img_path, caption=name, width=600)
                                else:
                                    st.warning("Could not generate image for this onion type.")
                            except Exception as e:
                                st.error(f"Error generating image: {str(e)}")
                                import traceback
                                st.code(traceback.format_exc())
                        else:
                            st.info("No structure available for this onion type.")
                
                # Display the full DataFrame of SMILES
                with st.expander("Show all SMILES"):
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

st.markdown("""
            ---
           ###### 🇪🇺 This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
            """)