import base64
from pathlib import Path
import streamlit as st

LOGO_PATH = Path(__file__).resolve().parent / "figures" / "logo.png"


def _load_logo_base64() -> str:
    return base64.b64encode(LOGO_PATH.read_bytes()).decode("utf-8")


def render_sidebar_logo() -> None:
    """Display the Macrocycle Wizard logo at the top of the left sidebar without a collapsible divider."""
    if not LOGO_PATH.exists():
        return

    logo_b64 = _load_logo_base64()
    st.markdown(
        f"""
        <style>
        [data-testid="stSidebarNav"] {{
            background-image: url("data:image/png;base64,{logo_b64}");
            background-repeat: no-repeat;
            background-position: center 42px;
            background-size: 210px auto;
            padding-top: 160px;
        }}
        [data-testid="stSidebarNav"] > ul {{
            max-height: none !important;
            padding-top: 0 !important;
        }}
        [data-testid="stSidebarNavSeparator"] {{
            display: none !important;
        }}
        </style>
        """,
        unsafe_allow_html=True,
    )
