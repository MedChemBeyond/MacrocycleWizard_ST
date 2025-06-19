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

#st.subheader('🎬 Guide Video')
#YouTube, Bilibili = st.tabs(["Youtube", "Bilibili"])
#col1, col2, col3 = st.columns([1, 3, 1])
#
#
#
#with col2:
#    with YouTube:
#        st.markdown("Example of how to use the Macrocycle Wizard")
#
#        # 使用HTML组件嵌入YouTube视频并控制大小
#        youtube_html = """
#        <iframe width="1080" height="600" src="https://www.youtube.com/embed/o-YBDTqX_ZU" 
#        frameborder="0" allow="accelerometer; autoplay; clipboard-write; encrypted-media; 
#        gyroscope; picture-in-picture" allowfullscreen></iframe>
#        """
#        st.components.v1.html(youtube_html, height=600)
#
#    with Bilibili:
#        bilibili_html = """
#        <iframe src="//player.bilibili.com/player.html?bvid=BV1Ks411r7pK&autoplay=0"
#        scrolling="no" border="0" frameborder="no" framespacing="0" allowfullscreen="true"
#        width="100%" height="600px"> </iframe>
#        """
#        st.components.v1.html(bilibili_html, height=600)