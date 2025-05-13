# Import modules/packages
import streamlit as st
import pandas as pd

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


