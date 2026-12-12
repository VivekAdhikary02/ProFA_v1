"""Centred HTML tables used across ProFA."""

import pandas as pd
import streamlit as st


def render_table(df, formats=None, max_height=None):
    """
    Render a results table with centred headers and centred values.
    
    Args:
        df: DataFrame with the values to show (numeric columns stay numeric)
        formats: optional {column: format string} for display, e.g. "{:.2f}"
        max_height: optional height in pixels; the table scrolls beyond it
    """
    display_df = df.copy()
    for column, fmt in (formats or {}).items():
        if column in display_df.columns:
            display_df[column] = display_df[column].map(
                lambda value, fmt=fmt: fmt.format(value) if pd.notna(value) else ""
            )
    table_html = display_df.to_html(index=False, classes="profa-table", border=0, escape=True)
    # short tables show every row; long ones scroll inside a box and say so
    scroll = bool(max_height) and len(display_df) > 25
    style = f' style="max-height: {max_height}px; overflow-y: auto;"' if scroll else ""
    st.markdown(f'<div class="profa-table-wrap"{style}>{table_html}</div>', unsafe_allow_html=True)
    if scroll:
        st.caption(f"{len(display_df):,} rows: scroll inside the table to see them all.")
