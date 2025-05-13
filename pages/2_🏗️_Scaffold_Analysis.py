# Import modules/packages
import streamlit as st
import pandas as pd
from MacrocycleWizard.scaffold import ScaffoldAnalyzer
import time

#Page setup
st.set_page_config(page_title='Scaffold Analysis', page_icon='🏗️', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title("🏗️ Scaffold Analysis")


# Add file uploader to the main page
st.header("Data Upload")
uploaded_file = st.file_uploader("Upload CSV file with 'SMILES' column", type=["csv"])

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

# Main content area with tabs

st.subheader("Scaffold Analysis")
st.write("This tool analyzes the scaffold of molecules based on their SMILES representation.")
    # Check if data is loaded
if 'data' in st.session_state:
    data = st.session_state['data']
    # Add calculate button
    if st.button("Analyze Scaffolds"):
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