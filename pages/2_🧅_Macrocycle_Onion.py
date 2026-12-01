# Import modules/packages
import streamlit as st
import pandas as pd
from MacrocycleWizard.Onion.Onion import OnionAnalyzer
from MacrocycleWizard.CreateFig import MoleculeVisualizer
import io
from PIL import Image
import time
import os
from sidebar_logo import render_sidebar_logo
#Page setup
st.set_page_config(page_title='Macrocycle Onion', page_icon='🧅', layout="wide", initial_sidebar_state="auto", menu_items=None)
render_sidebar_logo()
st.title("🧅 Macrocycle Onion")

uploaded_file = st.session_state.get('uploaded_file', None)
# Display dataframe preview


if 'data' not in st.session_state:
    st.warning("⚠️ No data loaded. Please upload a CSV file on the main page first.")
    st.stop()
else:
    df = st.session_state['data']
    st.success(f"✅ Using data: {st.session_state.get('previous_file', 'Unknown file')} ({df.shape[0]} rows)")

st.subheader("Data Preview")
st.dataframe(df.head(5))



def _calculate_onion_rows_with_skip(row_items, id_col="ID"):
    smiles_list = [str(row['SMILES']) for _, row in row_items]
    try:
        batch_df = OnionAnalyzer(smiles_list).get_all_onion_layers().reset_index(drop=True)
        return {
            row_index: batch_df.iloc[pos].to_dict()
            for pos, (row_index, _) in enumerate(row_items)
        }, []
    except Exception as error:
        if len(row_items) == 1:
            row_index, row = row_items[0]
            mol_id = row[id_col] if (id_col in row.index and pd.notna(row[id_col])) else row_index + 1
            return {row_index: {}}, [{
                "Row": row_index + 1,
                "ID": mol_id,
                "SMILES": row['SMILES'],
                "Reason": str(error),
            }]

        mid = len(row_items) // 2
        left_res, left_err = _calculate_onion_rows_with_skip(row_items[:mid], id_col=id_col)
        right_res, right_err = _calculate_onion_rows_with_skip(row_items[mid:], id_col=id_col)
        left_res.update(right_res)
        return left_res, left_err + right_err


def get_onion_analysis():
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None, []
    
    progress_bar = st.progress(0)
    status_text = st.empty()
    try:
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].astype(str).tolist()
        progress_bar.progress(0.1)
        status_text.text("Calculating onion representations...")

        try:
            result_df = OnionAnalyzer(smiles_list).get_all_onion_layers()
            result_df.index = df.index
            progress_bar.progress(1.0)
            status_text.text("Calculations complete!")
            time.sleep(0.3)
            return result_df, []
        except Exception:
            status_text.text("Error detected in batch; isolating and skipping problematic molecule(s)...")
            progress_bar.progress(0.5)
            row_items = list(df.iterrows())
            result_by_index, errors = _calculate_onion_rows_with_skip(row_items)

            onion_columns = next(
                (list(row_dict.keys()) for row_dict in result_by_index.values() if row_dict),
                None,
            )
            if onion_columns is None:
                return pd.DataFrame(index=df.index), errors

            ordered_rows = [
                {col: result_by_index.get(idx, {}).get(col, pd.NA) for col in onion_columns}
                for idx in df.index
            ]
            result_df = pd.DataFrame(ordered_rows, index=df.index, columns=onion_columns)
            progress_bar.progress(1.0)
            return result_df, errors
    finally:
        status_text.empty()
        progress_bar.empty()


st.subheader("Onion Analysis from File")
st.write("This tool analyzes the onion of molecules based on their SMILES representation.")

# Check if data is loaded
data = st.session_state['data']

# Add calculate button
if st.button("Analyse onions"):
    with st.spinner("Calculating..."):
        onion_results, onion_errors = get_onion_analysis()

        if onion_results is not None:
            st.session_state['onion_results'] = onion_results
            st.session_state['onion_errors'] = onion_errors
            onion_cols_to_add = [col for col in onion_results.columns if col not in data.columns]
            onion_combined = pd.concat([data, onion_results[onion_cols_to_add]], axis=1)
            onion_combined = onion_combined.loc[:, ~onion_combined.columns.duplicated()]
            st.session_state['onion_combined_results'] = onion_combined

if 'onion_combined_results' in st.session_state:
    onion_combined = st.session_state['onion_combined_results']
    onion_errors = st.session_state.get('onion_errors', [])
    st.subheader("Onion Analysis Results")

    if onion_errors:
        succeeded_count = len(data) - len(onion_errors)
        st.warning(
            f"⚠️ Skipped {len(onion_errors)} molecule(s) due to calculation errors. "
            f"Successfully analyzed {succeeded_count}/{len(data)} molecule(s)."
        )
        errors_df = pd.DataFrame(onion_errors)
        with st.expander(f"📋 View Skipped Molecules Report ({len(onion_errors)} error(s))", expanded=True):
            st.dataframe(errors_df)
            err_filename = f"onion_skipped_report_{uploaded_file.name}" if uploaded_file else "onion_skipped_report.csv"
            st.download_button(
                label="📥 Download Skipped Molecules Report (CSV)",
                data=errors_df.to_csv(index=False),
                file_name=err_filename,
                mime="text/csv",
                key="download_onion_error_report",
            )
    else:
        st.success("Onion Analysis completed successfully.")
        st.write('👏 Onion Analysis completed. Click here to download 🍾')

    filename = f"onion_analysis_{uploaded_file.name}" if uploaded_file else "onion_analysis.csv"
    st.download_button(
        label="Download Results",
        data=onion_combined.to_csv(index=False),
        file_name=filename,
        mime="text/csv"
    )
    st.dataframe(onion_combined)




st.markdown("""
            ---
           ###### 🇪🇺 This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
            """)