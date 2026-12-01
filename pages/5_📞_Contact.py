import streamlit as st
from sidebar_logo import render_sidebar_logo

st.set_page_config(page_title='Contact', page_icon='📞', layout="wide", initial_sidebar_state="auto", menu_items=None)
render_sidebar_logo()
st.title('📞Contact')
# Center aligned container
col1, col2, col3 = st.columns([1, 8, 1])

with col2:

    
    st.markdown("#### If you have questions, please contact:")
    
    st.markdown("**[Qiushi Feng (冯秋实)](https://www.linkedin.com/in/qiushi-feng-79574126a)** (📧 qiushi.feng*unito.it)")
    st.markdown("**Giulia Caron** (📧  giulia.caron*unito.it)")
    st.markdown("**Giuseppe Ermondi** (📧  giuseppe.ermondi*unito.it)")
    
    st.markdown("[MedChem beyond lab](https://www.cassmedchem.unito.it)")
    st.markdown("Centro di Biotecnologie e Medicina Traslazionale dell'Università degli studi di Torino")
    st.markdown("Piazza Nizza, 44, 10126 Torino TO, Italy🇮🇹")
    
    st.markdown("---")
    
    st.markdown("*Please replace \* with @ to send the E-mail*")



st.markdown("""
            ---
           ###### 🇪🇺 This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
            """)