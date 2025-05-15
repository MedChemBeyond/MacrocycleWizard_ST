import streamlit as st

st.set_page_config(page_title='Contact', page_icon='📞', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title('📞Contact')
# Center aligned container
col1, col2, col3 = st.columns([1, 8, 1])

with col2:

    
    st.markdown("#### If you have questions, please contact:")
    
    st.markdown("**Qiushi Feng (冯秋实)** (📧 qiushi.feng*unito.it)")
    st.markdown("**Giulia Caron** (📧  giulia.caron*unito.it)")
    st.markdown("**Giuseppe Ermondi** (📧  giuseppe.ermondi*unito.it)")
    
    st.markdown("[MedChem beyond lab](https://www.cassmedchem.unito.it)")
    st.markdown("Centro di Biotecnologie e Medicina Traslazionale dell'Università degli studi di Torino")
    st.markdown("Piazza Nizza, 44, 10126 Torino TO, Italy🇮🇹")
    
    st.markdown("---")
    
    st.markdown("*Please replace \* with @ to send the E-mail*")



import streamlit as st

footer="""<style>
a:link , a:visited{
color: blue;
background-color: transparent;
text-decoration: underline;
}

a:hover,  a:active {
color: red;
background-color: transparent;
text-decoration: underline;
}

.footer {
position: fixed;
left: 0;
bottom: 0;
width: 100%;
background-color: white;
color: black;
text-align: center;
}
</style>
<div class="footer">
<p>Developed with ❤ by <a style='display: block; text-align: center;' href="https://www.heflin.dev/" target="_blank">Heflin Stephen Raj S</a></p>
</div>
"""
st.markdown(footer,unsafe_allow_html=True)