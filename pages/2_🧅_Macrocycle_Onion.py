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


st.subheader("Onion Analysis from File")
st.write("This tool analyzes the onion of molecules based on their SMILES representation.")

# Check if data is loaded
if 'data' in st.session_state:
    data = st.session_state['data']
    
    # Add calculate button
    if st.button("Analyse onions"):
        if 'onion_results' in st.session_state:
            del st.session_state['onion_results']
        with st.spinner("Calculating..."):
            onion_results = get_onion_analysis()
            
            if onion_results is not None:
                # Store results in session state
                st.session_state['onion_results'] = onion_results
                
                # Display results
                st.subheader("Onion Analysis Results")
                st.write('👏 Onion Analysis completed. Click here to download 🍾')
                
                # Combine with original data
                if 'combined_results' not in st.session_state:
                    onion_cols_to_add = [col for col in onion_results.columns 
                                        if col not in data.columns]
                    st.session_state['combined_results'] = pd.concat(
                        [data, onion_results[onion_cols_to_add]], 
                        axis=1
                    )
                else:
                    combined = st.session_state['combined_results'].copy()
                    cols_to_drop = [col for col in combined.columns 
                                   if col in onion_results.columns and col not in data.columns]
                    combined = combined.drop(columns=cols_to_drop, errors='ignore')
                    onion_cols_to_add = [col for col in onion_results.columns 
                                        if col not in data.columns]
                    st.session_state['combined_results'] = pd.concat(
                        [combined, onion_results[onion_cols_to_add]], 
                        axis=1
                    )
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




st.markdown("""
            ---
           ###### 🇪🇺 This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
            """)