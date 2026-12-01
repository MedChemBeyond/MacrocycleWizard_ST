import base64
from pathlib import Path
import streamlit as st

LOGO_PATH = Path(__file__).resolve().parent / "figures" / "logo.png"


def _load_logo_base64() -> str:
    return base64.b64encode(LOGO_PATH.read_bytes()).decode("utf-8")


def render_sidebar_logo() -> None:
    """Display the Macrocycle Wizard logo pinned to the bottom of the left sidebar."""
    if not LOGO_PATH.exists():
        return

    logo_b64 = _load_logo_base64()
    st.sidebar.markdown(
        f"""
        <style>
        section[data-testid="stSidebar"] > div:first-child {{
            display: flex;
            flex-direction: column;
            height: 100%;
        }}
        section[data-testid="stSidebar"] [data-testid="stSidebarUserContent"],
        section[data-testid="stSidebar"] > div:first-child > div:last-child {{
            margin-top: auto;
            padding-top: 1rem;
            padding-bottom: 1.5rem;
        }}
        .mcw-sidebar-logo {{
            display: flex;
            justify-content: center;
            align-items: center;
            padding: 0 0.5rem;
        }}
        .mcw-sidebar-logo img {{
            width: 100%;
            max-width: 240px;
            height: auto;
        }}
        </style>
        <div class="mcw-sidebar-logo">
            <img src="data:image/png;base64,{logo_b64}" alt="Macrocycle Wizard Logo">
        </div>
        """,
        unsafe_allow_html=True,
    )
