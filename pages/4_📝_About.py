import streamlit as st
import os
from pathlib import Path

st.set_page_config(page_title='About', page_icon='📝', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title('📝 About')



st.markdown("---") 
st.subheader("Acknowledgements")
st.markdown("""
Qiushi Feng would like to thank [Saw Simeon](https://www.linkedin.com/in/sawsimeon/) for his contribution in this project.
And also thank [Chenglong Li](https://maxchenglong.github.io/) for his advice in the code refactoring in the early stage of this project.       
""")

st.markdown("---")  
if os.path.basename(os.path.dirname(__file__)) == "pages":
    root_dir = Path(__file__).parent.parent
else:
    root_dir = Path(__file__).parent

medchem_path = root_dir / "figures" / "MedChemBeyond.png"
mc4dd_path = root_dir / "figures" / "mc4dd.jpg"
dbmss_path = root_dir / "figures" / "dbmss.png"
eu_logo_path = root_dir / "figures" / "eu-logo.jpg"


col1, col2,col3 = st.columns(3)

with col1:
    if medchem_path.exists():
        st.image(str(medchem_path), use_column_width=True)
    else:
        st.error("Missing MedChemBeyond.png")

with col2:
    if mc4dd_path.exists():
        st.image(str(mc4dd_path), use_column_width=True)
    else:
        st.error("Missing mc4dd.jpg ")
with col3:
    if dbmss_path.exists():
        st.image(str(dbmss_path), use_column_width=True)
    else:
        st.error("Missing dbmss.png ")
col4, col5 = st.columns([1, 3])

with col4:
    if eu_logo_path.exists():
        st.image(str(eu_logo_path), width=150)
    else:
        st.error("Missing eu-logo.jpg ")

with col5:
    st.markdown("""
    <div style="display: flex; align-items: center; height: 100%;">
        <p style="margin: 0; padding: 10px; font-style: italic;">
            This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
        </p>
    </div>
    """, unsafe_allow_html=True)