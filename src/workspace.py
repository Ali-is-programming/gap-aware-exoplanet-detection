"""Each browser session owns its mutable downloads and exports."""
from pathlib import Path
from tempfile import TemporaryDirectory
import streamlit as st

def workspace():
    if "_workspace" not in st.session_state:
        st.session_state._workspace = TemporaryDirectory(prefix="tess-")
    return Path(st.session_state._workspace.name)

def reference(tic):
    name = f"NASA-{int(tic)}.csv"
    private = workspace()/name
    return private if private.exists() else Path("cache")/name
