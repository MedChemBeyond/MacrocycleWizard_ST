import streamlit as st
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
import warnings
warnings.filterwarnings("ignore")

# Import the ring size calculation function from base.py
def _get_macrocycle_ring_mol(mol, strip=False):
    mol = Chem.Mol(mol) # Make a copy
    Chem.RemoveStereochemistry(mol) 
    Chem.Kekulize(mol, clearAromaticFlags=True)
    ri = mol.GetRingInfo()
    atoms_ring = max(ri.AtomRings(), key=len)
    if strip:
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=list(atoms_ring))
    else:
        query = Chem.MolFromSmarts('[!#1;!#7]~[R]*')
        matches = mol.GetSubstructMatches(query)
        atoms_to_use = list(atoms_ring) + [m[0] for m in matches]
        macrocycle_smiles = AllChem.MolFragmentToSmiles(mol, atomsToUse=atoms_to_use)
    macrocycle_mol = Chem.MolFromSmiles(macrocycle_smiles)
    mol_frags = Chem.rdmolops.GetMolFrags(macrocycle_mol, asMols=True)
    largest_mol = max(mol_frags, default=macrocycle_mol, key=lambda m: m.GetNumAtoms())
    return largest_mol

def _get_macrocycle_ring_size(mol):
    macrocycle_mol = _get_macrocycle_ring_mol(mol)
    ring_size_count = macrocycle_mol.GetNumBonds()
    return ring_size_count

# Define the layout of the app
st.set_page_config(page_title='Macrocycle Wizard', page_icon="🧙", layout="wide", initial_sidebar_state="auto", menu_items=None)

# App introduction
st.title('🧙 Macrocycle Wizard')

st.subheader('👏Welcome to the Macrocycle Wizard!')

st.markdown("""
    This web application is designed to assist you in the analysis of macrocyclic compounds. 
    It provides a user-friendly interface for generating and visualizing macrocycles based on your input.
    The functionality includes:
    - **🧮 Molecular Descriptor(MolD) Calculator**: You can calculate ~ 150 MolDs of a macrocyclic compounds.
    - **🧅 Macrocycle Onion**: You can get the SMILES structures of a macrocyclic compound using [*Macrocycle Onion*](/About#macrocycle-onion) theroy we purposed.
    - **🎨 Figure Creator**: You can create PNG or SVG images of the macrocyclic compounds and [*Macrocycle Onion*](/About#macrocycle-onion) sturctures.
    """)

# Add file uploader to the main page
st.header("Data Upload")

uploaded_file = st.file_uploader("Upload CSV file with 'ID' and 'SMILES' columns, ⏬ download [test file](https://github.com/MedChemBeyond/MacrocycleWizard_ST/blob/bfde219c025d4b145364d9e976d79a1621468152/Test.csv) as template.", type=["csv"], key="file_uploader")
st.markdown("""
            ⚠️We suggest refreshing the page if you want to upload a new file.\n
            ⚠️If your dataset is large (>10,000 rows), please try to split it into smaller files to ensure smooth processing or use the [python package](https://github.com/MedChemBeyond/MacrocycleWizard) instead.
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
        
        # Data validation checks
        validation_passed = True
        error_messages = []
        
        # Check 1: Verify required columns exist
        required_columns = ['ID', 'SMILES']
        missing_columns = [col for col in required_columns if col not in df.columns]
        
        if missing_columns:
            validation_passed = False
            error_messages.append(f"❌ Missing required columns: {', '.join(missing_columns)}")
            #error_messages.append(f"Available columns: {', '.join(df.columns.tolist())}")
        
        if validation_passed:
            # Check 2: Verify all molecules are macrocycles (ring_size >= 12)
            st.info("🔍 Checking if all molecules are macrocycles (ring size ≥ 12)...")
            
            non_macrocycles = []
            invalid_smiles = []
            
            progress_bar = st.progress(0)
            total_rows = len(df)
            
            for idx, row in df.iterrows():
                progress_bar.progress((idx + 1) / total_rows)
                
                smiles = row['SMILES']
                molecule_id = row['ID']
                
                try:
                    mol = Chem.MolFromSmiles(smiles)
                    if mol is None:
                        invalid_smiles.append(f"The molecule id: 【{molecule_id}】  (invalid SMILES: {smiles})")
                        continue
                    
                    ring_size = _get_macrocycle_ring_size(mol)
                    if ring_size < 12:
                        non_macrocycles.append(f"The molecule id: 【{molecule_id}】  is not a macrocycle")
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