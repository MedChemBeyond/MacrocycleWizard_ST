from pathlib import Path
import streamlit as st

LOGO_PATH = Path(__file__).resolve().parent / "figures" / "logo.png"


def render_sidebar_logo() -> None:
    """Display the Macrocycle Wizard logo in the left sidebar."""
    if LOGO_PATH.exists():
        st.sidebar.image(str(LOGO_PATH), use_column_width=True)
