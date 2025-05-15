import streamlit as st


# Define the layout of the app
st.set_page_config(page_title='Macrocycle Wizard', page_icon="🧙", layout="wide", initial_sidebar_state="auto", menu_items=None)


# App introduction
st.title('🧙 Macrocycle Wizard')

st.subheader('👏Welcome to the Macrocycle Wizard!')

st.markdown("""
    This web application is designed to assist you in the analysis of macrocyclic compounds. 
    It provides a user-friendly interface for generating and visualizing macrocycles based on your input.
    The functionality includes:
    - **🧮 Molecular Descriptor(MolD) Calculator**: You can calculate ~ 130 MolDs of a macrocyclic compounds.
    - **🏗️ Scaffold Analysis**: You can analyze the scaffold of a macrocyclic compound, including macrocycle ring and Murcko scaffolds. You can also visualise the scaffold and its 2D structure.
    - **🎨 PNG Creator**: You can create PNG images of the macrocyclic compounds.
    """)


st.subheader('🎬 Guide Video')
col1, col2, col3 = st.columns([1, 5, 1])
with col2:
    st.markdown("Example of how to use the Macrocycle Wizard")
    #st.video("https://www.youtube.com/watch?v=o-YBDTqX_ZU")




