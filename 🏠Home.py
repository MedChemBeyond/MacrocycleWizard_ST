import streamlit as st
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
import warnings
from sidebar_logo import render_sidebar_logo
warnings.filterwarnings("ignore")

def _get_macrocycle_ring_size(mol):
    if mol is None:
        return 0
    ri = mol.GetRingInfo()
    atom_rings = ri.AtomRings()
    if not atom_rings:
        return 0
    return len(max(atom_rings, key=len))

# Define the layout of the app
st.set_page_config(page_title='Macrocycle Wizard', page_icon="🧙", layout="wide", initial_sidebar_state="auto", menu_items=None)
render_sidebar_logo()

# App introduction
st.title('🧙 Macrocycle Wizard')

st.subheader('👏Welcome to the Macrocycle Wizard!')

st.markdown("""
    This web application is designed to assist you in the analysis of macrocyclic compounds. 
    It provides a user-friendly interface for generating and visualizing macrocycles based on your input.
    The functionality includes:
    - **🧮 Molecular Descriptor (MolD) Calculator**: You can calculate 151 MolDs of macrocyclic compounds.
    - **🧅 Macrocycle Onion**: You can get the SMILES and SMARTS structures of a macrocyclic compound using the [*Macrocycle Onion*](/About#macrocycle-onion) theory we proposed.
    - **🎨 Figure Creator**: You can create PNG or SVG images of the macrocyclic compounds and [*Macrocycle Onion*](/About#macrocycle-onion) structures.
    """)

# Add file uploader to the main page
st.header("Data Upload")

MAX_FILE_SIZE_MB = 1
MAX_FILE_SIZE_BYTES = MAX_FILE_SIZE_MB * 1024 * 1024
MAX_ROWS = 1000

# Display 1MB limit in the uploader UI while keeping server maxUploadSize=20
# so files between 1MB and 20MB reach Python and trigger our custom script-redirect error.
st.markdown(
    f"""
    <style>
    [data-testid="stFileUploader"] section small {{
        font-size: 0 !important;
    }}
    [data-testid="stFileUploader"] section small::after {{
        content: "Limit {MAX_FILE_SIZE_MB}MB per file • CSV";
        font-size: 0.875rem !important;
    }}
    </style>
    """,
    unsafe_allow_html=True,
)

uploaded_file = st.file_uploader("Upload CSV file with 'ID' and 'SMILES' columns, ⏬ download [test file](https://github.com/MedChemBeyond/MacrocycleWizard_ST/blob/main/Test_small.csv) as template.", type=["csv"], key="file_uploader")
st.info(
    f"💡 **Usage Tips:**\n"
    f"- We recommend refreshing the page before uploading a new file.\n"
    f"- To keep the web server fast and responsive for all users, please kindly keep each submission within **{MAX_ROWS:,} entries** and **{MAX_FILE_SIZE_MB} MB**.\n"
    f"- For batch or large-scale calculations, we warmly recommend running our local [MacrocycleWizard script](https://github.com/MedChemBeyond/MacrocycleWizard) on your own machine."
)

# Clear session state data when file is newly uploaded
if uploaded_file is not None and ('previous_file' not in st.session_state or st.session_state['previous_file'] != uploaded_file.name):
    # Store current filename to detect changes
    st.session_state['previous_file'] = uploaded_file.name
    
    # Clear any previous results when a new file is uploaded
    for key in ['scaffold_results', 'combined_results', 'onion_results', 'onion_combined_results', 'onion_errors', 'calculation_results', 'calculated_groups', 'calculation_errors', 'fig_zip_cache', 'data', 'uploaded_file']:
        if key in st.session_state:
            del st.session_state[key]

# Display upload results below the uploader
if uploaded_file is not None and uploaded_file.size > MAX_FILE_SIZE_BYTES:
    file_size_mb = uploaded_file.size / (1024 * 1024)
    st.warning(
        f"⚠️ `{uploaded_file.name}` is **{file_size_mb:.2f} MB**, which exceeds the web server's **{MAX_FILE_SIZE_MB} MB** single-file limit.\n\n"
        f"To ensure a smooth experience for all users, please kindly split your file into smaller batches (up to {MAX_ROWS:,} entries and {MAX_FILE_SIZE_MB} MB each), "
        "or run our local Python script for batch calculations:\n"
        "👉 [https://github.com/MedChemBeyond/MacrocycleWizard](https://github.com/MedChemBeyond/MacrocycleWizard)"
    )
elif uploaded_file is not None:
    try:
        # Read the CSV file
        df = pd.read_csv(uploaded_file)
        
        # Data validation checks
        validation_passed = True
        error_messages = []
        non_macrocycles = []
        invalid_smiles = []
        
        # Check 1: Verify required columns exist and row count is within web server limit
        required_columns = ['ID', 'SMILES']
        missing_columns = [col for col in required_columns if col not in df.columns]
        
        if missing_columns:
            validation_passed = False
            error_messages.append(f"❌ Missing required columns: {', '.join(missing_columns)}")
        elif df.empty:
            validation_passed = False
            error_messages.append("❌ The uploaded CSV file contains no rows.")
        elif len(df) > MAX_ROWS:
            st.warning(
                f"⚠️ Your file contains **{len(df):,} entries**, which exceeds the web server's single-submission limit of **{MAX_ROWS:,} entries**.\n\n"
                f"To keep the server responsive for everyone, please kindly submit up to **{MAX_ROWS:,} entries** at a time, "
                "or run our local Python script for fast batch calculations:\n"
                "👉 [https://github.com/MedChemBeyond/MacrocycleWizard](https://github.com/MedChemBeyond/MacrocycleWizard)"
            )
            st.stop()
        
        if validation_passed:
            # Check 2: Verify all molecules are macrocycles (ring_size >= 12)
            st.info("🔍 Checking if all molecules are macrocycles (ring size ≥ 12)...")
            
            progress_bar = st.progress(0)
            total_rows = len(df)
            
            for idx, row in df.iterrows():
                progress_bar.progress((idx + 1) / total_rows)
                
                smiles = row['SMILES']
                molecule_id = row['ID']
                
                try:
                    if pd.isna(smiles) or str(smiles).strip() == "":
                        invalid_smiles.append(f"The molecule id: 【{molecule_id}】  (empty SMILES)")
                        continue
                    mol = Chem.MolFromSmiles(str(smiles))
                    if mol is None:
                        invalid_smiles.append(f"The molecule id: 【{molecule_id}】  (invalid SMILES: {smiles})")
                        continue
                    
                    ring_size = _get_macrocycle_ring_size(mol)
                    if ring_size < 12:
                        non_macrocycles.append(f"The molecule id: 【{molecule_id}】  is not a macrocycle (largest ring size: {ring_size})")
                except Exception as e:
                    invalid_smiles.append(f"{molecule_id} (error: {str(e)})")
            
            progress_bar.empty()
            
            # Report validation results
            if invalid_smiles:
                validation_passed = False
                error_messages.append(f"❌ Found {len(invalid_smiles)} invalid SMILES:")
                # Show ALL invalid SMILES
                for invalid in invalid_smiles:
                    error_messages.append(f"   • {invalid}")
            
            if non_macrocycles:
                validation_passed = False
                error_messages.append(f"❌ Found {len(non_macrocycles)} non-macrocycles (ring size < 12):")
                # Show ALL non-macrocycles
                for non_macro in non_macrocycles:
                    error_messages.append(f"   • {non_macro}")
        
        # Display results
        if validation_passed:
            st.success(f"✅ File successfully uploaded and validated: {uploaded_file.name}")
            st.success("✅ All molecules are valid macrocycles!")
            st.success("##### 🔔 Now please choose the function you want to use from the **sidebars** to the left")
            
            # Display dataframe preview
            st.subheader("Data Preview")
            st.dataframe(df.head(5))
            
            # Store the dataframe in session state
            st.session_state['data'] = df
            st.session_state['uploaded_file'] = uploaded_file
            st.info(f"Loaded {df.shape[0]} rows and {df.shape[1]} columns.")
            
        else:
            #st.error("❌ Data validation failed!")
            
            # Display error messages in an expandable section for better readability
            st.error("❌ Data validation failed!")
            
            # Count total errors
            total_errors = len(invalid_smiles) + len(non_macrocycles) if validation_passed is False else 0
            
            # If there are many errors, use an expander for better UX
            if len(error_messages) > 20:
                with st.expander(f"📋 View all {total_errors} error(s) - Click to expand", expanded=False):
                    for error_msg in error_messages:
                        st.write(error_msg)
                        
                # Also provide a downloadable error report
                if invalid_smiles or non_macrocycles:
                    error_report = []
                    if invalid_smiles:
                        error_report.append("=== Invalid SMILES ===")
                        error_report.extend(invalid_smiles)
                        error_report.append("")
                    if non_macrocycles:
                        error_report.append("=== Non-macrocycles (ring size < 12) ===")
                        error_report.extend(non_macrocycles)
                    
                    error_text = "\n".join(error_report)
                    st.download_button(
                        label="📥 Download Error Report",
                        data=error_text,
                        file_name="validation_errors.txt",
                        mime="text/plain"
                    )
            else:
                # For fewer errors, display directly
                for error_msg in error_messages:
                    st.error(error_msg)
            
            st.warning("⚠️Please fix the issues above and upload a corrected file. Columns must include 'ID' and 'SMILES' and make sure all molecules are macrocycles (ring size ≥ 12).")
            
    except Exception as e:
        st.error(f"Error reading the file: {e}")




st.markdown("""
            ---
           ###### 🇪🇺 This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
            """)