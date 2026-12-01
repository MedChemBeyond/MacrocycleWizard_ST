import streamlit as st
import numpy as np
import pandas as pd
import sys
import os
from io import StringIO
import time
import warnings
warnings.filterwarnings('ignore')

# Import the calculator classes from the MacrocycleWizard package
from MacrocycleWizard.MolD.basic.GroupA import GroupA
from MacrocycleWizard.MolD.specific.GroupB import GroupB
from MacrocycleWizard.MolD.specific.GroupC import GroupC
from MacrocycleWizard.MolD.specific.GroupD import GroupD
from MacrocycleWizard.MolD.specific.GroupE import GroupE
from MacrocycleWizard.MolD.specific.GroupF import GroupF
from MacrocycleWizard.MolD.specific.GroupG import GroupG
from MacrocycleWizard.MolD.general.GroupH import GroupH
from MacrocycleWizard.MolD.general.GroupI import GroupI
from MacrocycleWizard.MolD.general.GroupJ import GroupJ
from MacrocycleWizard.MolD.general.GroupK import GroupK
from sidebar_logo import render_sidebar_logo

st.set_page_config(page_title='MolD Calculator', page_icon='🧮', layout="wide", initial_sidebar_state="auto", menu_items=None)
render_sidebar_logo()

st.title("🧮 MolD Calculator")
st.info("""
##### Macrocycle Molecular Descriptors (MolD) Groups (151 MolDs Total)

**Basic Descriptors (1 group):**
- **Group A**: Basic Descriptors - Lipinski, Veber and Macrocycle Ring Size and Kier's Index

**Macrocycle Specific Descriptors (6 groups):**
- **Group B**: Macrocycle Ring Structural Descriptors
- **Group C**: Macrocycle Ring Heteroatoms Descriptors
- **Group D**: Macrocycle Fragment Structural Descriptors
- **Group E**: Macrocycle Fragment Heteroatoms Descriptors
- **Group F**: Ring Interactions with MC Rings Related Descriptors
- **Group G**: Macrocycle Ring Topological and Connectivity Descriptors

**General Descriptors (4 groups):**
- **Group H**: General Macrocyclic Compound Descriptors
- **Group I**: General Macrocyclic Compound Heteroatoms Descriptors
- **Group J**: Number of Common Functional Groups and Rings
- **Group K**: Topological and Connectivity Descriptors of General Compound
 """)

# Group information dictionary with updated structure
GROUP_INFO = {
    'Group A': {
        'name': 'Basic Descriptors',
        'category': 'Basic',
        'description': 'Lipinski and Veber\'s molecular descriptors, macrocycle ring size, and Kier\'s flexibility index (Φ)',
        'details': 'A01-A06: Lipinski/Veber descriptors | A07: Max MC ring size | A08: Kier\'s flexibility index',
        'calculator': GroupA,
        'method': 'calculate_all_group_a',
        'descriptor_count': 8
    },
    'Group B': {
        'name': 'Macrocycle Ring Structural Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Structural characteristics of the macrocycle ring core',
        'details': 'Normalized ring size, Fsp3, chiral centers, ring complexity indices, amide ratio, exocyclic atoms',
        'calculator': GroupB,
        'method': 'calculate_all_group_b',
        'descriptor_count': 8
    },
    'Group C': {
        'name': 'Macrocycle Ring Heteroatoms Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Heteroatom composition and ratios in the macrocycle ring',
        'details': 'Normalized heteroatom counts (O, N, S), N/O ratios, amide counts and ratios',
        'calculator': GroupC,
        'method': 'calculate_all_group_c',
        'descriptor_count': 9
    },
    'Group D': {
        'name': 'Macrocycle Fragment Structural Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Characteristics of substituents attached to the macrocycle',
        'details': 'Substituent Fsp3, flexibility, size statistics (max, min, mean, StdDev, CV), Pair_Spacing distributions',
        'calculator': GroupD,
        'method': 'calculate_all_group_d',
        'descriptor_count': 18
    },
    'Group E': {
        'name': 'Macrocycle Fragment Heteroatoms Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Heteroatom composition in substituents and peripheral regions',
        'details': 'Ratios of O, S, N, P, F, Cl in substituents and peripheral regions',
        'calculator': GroupE,
        'method': 'calculate_all_group_e',
        'descriptor_count': 16
    },
    'Group F': {
        'name': 'Ring Interactions with MC Rings',
        'category': 'Macrocycle Specific',
        'description': 'Interactions between the macrocycle and other ring systems',
        'details': 'Spiro atoms, fused bonds, bridgehead atoms, bridge rings, restricted rotation fraction',
        'calculator': GroupF,
        'method': 'calculate_all_group_f',
        'descriptor_count': 6
    },
    'Group G': {
        'name': 'Macrocycle Ring Topological Descriptors',
        'category': 'Macrocycle Specific',
        'description': 'Topological and connectivity features of the macrocycle ring',
        'details': 'Wiener, Harary, Balaban, BertzCT, Xu indices calculated using PyBioMed',
        'calculator': GroupG,
        'method': 'calculate_all_group_g',
        'descriptor_count': 5
    },
    'Group H': {
        'name': 'General Macrocyclic Compound Descriptors',
        'category': 'General',
        'description': 'General structural features of the entire macrocyclic compound',
        'details': 'Heavy atom count, rings, aromatic systems, chirality, degree of unsaturation, hydrophilic index',
        'calculator': GroupH,
        'method': 'calculate_all_group_h',
        'descriptor_count': 18
    },
    'Group I': {
        'name': 'General Heteroatoms Descriptors',
        'category': 'General',
        'description': 'Heteroatom composition and connectivity in the entire molecule',
        'details': 'Normalized heteroatom counts, N/O ratios, heteroatom connectivity patterns',
        'calculator': GroupI,
        'method': 'calculate_all_group_i',
        'descriptor_count': 11
    },
    'Group J': {
        'name': 'Functional Groups and Ring Systems',
        'category': 'General',
        'description': 'Counts of common functional groups and ring systems in bioactive molecules',
        'details': 'PAINS, Brenk, NIH filters | Common functional groups (J04-J24) | Common ring systems (J25-J44)',
        'calculator': GroupJ,
        'method': 'calculate_all_group_j',
        'descriptor_count': 44
    },
    'Group K': {
        'name': 'General Topological and Connectivity Descriptors',
        'category': 'General',
        'description': 'Topological indices for the complete molecular structure',
        'details': 'Wiener, Harary, Balaban, BertzCT, Xu, Petitjean, Zagreb indices',
        'calculator': GroupK,
        'method': 'calculate_all_group_k',
        'descriptor_count': 8
    }
}

# Function to get color for group based on category
def get_group_color(category):
    """Return color code based on category"""
    if category == 'Basic':
        return '#0066CC'  # Blue
    elif category == 'Macrocycle Specific':
        return '#00AA00'  # Green
    else:  # General
        return '#888888'  # Grey

def _run_selected_groups_batch(smiles_list, selected_groups, progress_bar=None, status_text=None):
    results = {}
    total_groups = len(selected_groups)

    for i, group_name in enumerate(selected_groups):
        group_info = GROUP_INFO[group_name]
        if status_text is not None:
            status_text.text(f"Calculating {group_name} ({group_info['descriptor_count']} descriptors)...")

        calculator_class = group_info['calculator']
        method_name = group_info['method']

        calculator = calculator_class(smiles_list)
        result_df = getattr(calculator, method_name)()
        results[group_name] = result_df.reset_index(drop=True)

        if progress_bar is not None:
            progress_bar.progress((i + 1) / total_groups)

    if len(results) == 1:
        return list(results.values())[0]
    return pd.concat(list(results.values()), axis=1)


def _calculate_rows_with_skip(row_items, selected_groups, id_col="ID"):
    smiles_list = [str(row['SMILES']) for _, row in row_items]
    try:
        batch_df = _run_selected_groups_batch(smiles_list, selected_groups)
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
        left_res, left_err = _calculate_rows_with_skip(row_items[:mid], selected_groups, id_col=id_col)
        right_res, right_err = _calculate_rows_with_skip(row_items[mid:], selected_groups, id_col=id_col)
        left_res.update(right_res)
        return left_res, left_err + right_err


def calculate_selected_groups(df, selected_groups):
    """Calculate descriptors for selected groups, skipping failing molecules and reporting them."""
    if 'SMILES' not in df.columns:
        st.error("The CSV file must contain a 'SMILES' column.")
        return None, []

    progress_bar = st.progress(0)
    status_text = st.empty()

    try:
        status_text.text("Initializing calculations...")
        smiles_list = df['SMILES'].astype(str).tolist()

        # Fast path: calculate full batch at once
        try:
            final_result = _run_selected_groups_batch(
                smiles_list, selected_groups, progress_bar=progress_bar, status_text=status_text
            )
            final_result.index = df.index
            return final_result, []
        except Exception:
            # Fallback: isolate and skip failing molecules while keeping all valid ones
            status_text.text("Error detected in batch; isolating and skipping problematic molecule(s)...")
            progress_bar.progress(0.5)
            row_items = list(df.iterrows())
            result_by_index, errors = _calculate_rows_with_skip(row_items, selected_groups)

            descriptor_columns = next(
                (list(row_dict.keys()) for row_dict in result_by_index.values() if row_dict),
                None,
            )
            if descriptor_columns is None:
                return pd.DataFrame(index=df.index), errors

            ordered_rows = [
                {col: result_by_index.get(idx, {}).get(col, pd.NA) for col in descriptor_columns}
                for idx in df.index
            ]
            final_result = pd.DataFrame(ordered_rows, index=df.index, columns=descriptor_columns)
            progress_bar.progress(1.0)
            return final_result, errors
    finally:
        progress_bar.empty()
        status_text.empty()

# Check if data is loaded
if 'data' not in st.session_state:
    st.warning("⚠️ No data loaded. Please upload a CSV file on the main page first.")
    st.stop()
else:
    df = st.session_state['data']
    st.success(f"✅ Using data: {st.session_state.get('previous_file', 'Unknown file')} ({df.shape[0]} rows)")

uploaded_file = st.session_state.get('uploaded_file', None)

# Display dataframe preview
st.subheader("Data Preview")
st.dataframe(df.head(5))

st.markdown("---")

# Group selection interface
st.subheader("📋 Select Descriptor Groups to Calculate")

# Create tabs for different categories
tab1, tab2, tab3, tab4 = st.tabs(["📊 All Groups", "🟦 Basic", "🟩 Macrocycle Specific", "⬜️General"])

# Initialize session state with default selection A-G
ALL_GROUP_NAMES = list(GROUP_INFO.keys())
DEFAULT_GROUPS = ['Group A', 'Group B', 'Group C', 'Group D', 'Group E', 'Group F', 'Group G']


def _cat_prefix(category):
    if category == 'Basic':
        return 'basic'
    if category == 'Macrocycle Specific':
        return 'specific'
    return 'general'


def _sync_group_checkboxes(group_name, checked):
    selected = set(st.session_state.get('selected_groups', DEFAULT_GROUPS))
    if checked:
        selected.add(group_name)
    else:
        selected.discard(group_name)
    st.session_state['selected_groups'] = [g for g in ALL_GROUP_NAMES if g in selected]
    st.session_state[f"checkbox_all_{group_name}"] = checked
    cat = _cat_prefix(GROUP_INFO[group_name]['category'])
    st.session_state[f"checkbox_{cat}_{group_name}"] = checked


def _on_checkbox_change(group_name, source_key):
    _sync_group_checkboxes(group_name, bool(st.session_state.get(source_key, False)))


def _set_all_groups(checked):
    st.session_state['selected_groups'] = list(ALL_GROUP_NAMES) if checked else []
    for g in ALL_GROUP_NAMES:
        st.session_state[f"checkbox_all_{g}"] = checked
        cat = _cat_prefix(GROUP_INFO[g]['category'])
        st.session_state[f"checkbox_{cat}_{g}"] = checked


def _rerun():
    if hasattr(st, "rerun"):
        st.rerun()
    else:
        st.experimental_rerun()


if 'selected_groups' not in st.session_state:
    st.session_state['selected_groups'] = list(DEFAULT_GROUPS)

for _g in ALL_GROUP_NAMES:
    _is_checked = _g in st.session_state['selected_groups']
    if f"checkbox_all_{_g}" not in st.session_state:
        st.session_state[f"checkbox_all_{_g}"] = _is_checked
    _cat = _cat_prefix(GROUP_INFO[_g]['category'])
    if f"checkbox_{_cat}_{_g}" not in st.session_state:
        st.session_state[f"checkbox_{_cat}_{_g}"] = _is_checked

with tab1:
    st.write("**All Available Groups (151 total descriptors):**")
    col1, col2 = st.columns(2)
    
    with col1:
        if st.button("🔲 Select All Groups", key="select_all_main"):
            _set_all_groups(True)
            _rerun()
    
    with col2:
        if st.button("🔳 Clear All Selections", key="clear_all_main"):
            _set_all_groups(False)
            _rerun()
    
    for group_name, group_info in GROUP_INFO.items():
        checkbox_key = f"checkbox_all_{group_name}"
        color = get_group_color(group_info['category'])
        
        is_selected = st.checkbox(
            f"**{group_name}** ({group_info['descriptor_count']} descriptors): {group_info['name']}", 
            key=checkbox_key,
            on_change=_on_checkbox_change,
            args=(group_name, checkbox_key),
        )
        
        if is_selected:
            st.markdown(f"<p style='color: {color}; margin-left: 20px;'>📝 {group_info['description']}</p>", unsafe_allow_html=True)
            with st.expander(f"ℹ️ Details about {group_name}"):
                st.write(group_info['details'])

with tab2:
    st.write("**Basic Descriptors (1 group, 8 descriptors):**")
    for group_name, group_info in GROUP_INFO.items():
        if group_info['category'] == 'Basic':
            checkbox_key = f"checkbox_basic_{group_name}"
            color = get_group_color(group_info['category'])
            
            is_selected = st.checkbox(
                f"**{group_name}** ({group_info['descriptor_count']} descriptors): {group_info['name']}", 
                key=checkbox_key,
                on_change=_on_checkbox_change,
                args=(group_name, checkbox_key),
            )
            
            if is_selected:
                st.markdown(f"<p style='color: {color}; margin-left: 20px;'>📝 {group_info['description']}</p>", unsafe_allow_html=True)
                with st.expander(f"ℹ️ Details"):
                    st.write(group_info['details'])

with tab3:
    st.write("**Macrocycle Specific Descriptors (6 groups, 62 descriptors):**")
    for group_name, group_info in GROUP_INFO.items():
        if group_info['category'] == 'Macrocycle Specific':
            checkbox_key = f"checkbox_specific_{group_name}"
            color = get_group_color(group_info['category'])
            
            is_selected = st.checkbox(
                f"**{group_name}** ({group_info['descriptor_count']} descriptors): {group_info['name']}", 
                key=checkbox_key,
                on_change=_on_checkbox_change,
                args=(group_name, checkbox_key),
            )
            
            if is_selected:
                st.markdown(f"<p style='color: {color}; margin-left: 20px;'>📝 {group_info['description']}</p>", unsafe_allow_html=True)
                with st.expander(f"ℹ️ Details"):
                    st.write(group_info['details'])

with tab4:
    st.write("**General Descriptors (4 groups, 81 descriptors):**")
    for group_name, group_info in GROUP_INFO.items():
        if group_info['category'] == 'General':
            checkbox_key = f"checkbox_general_{group_name}"
            color = get_group_color(group_info['category'])
            
            is_selected = st.checkbox(
                f"**{group_name}** ({group_info['descriptor_count']} descriptors): {group_info['name']}", 
                key=checkbox_key,
                on_change=_on_checkbox_change,
                args=(group_name, checkbox_key),
            )
            
            if is_selected:
                st.markdown(f"<p style='color: {color}; margin-left: 20px;'>📝 {group_info['description']}</p>", unsafe_allow_html=True)
                with st.expander(f"ℹ️ Details"):
                    st.write(group_info['details'])

selected_groups = [g for g in ALL_GROUP_NAMES if g in st.session_state['selected_groups']]

# Display selection summary
st.markdown("---")
if selected_groups:
    total_descriptors = sum(GROUP_INFO[g]['descriptor_count'] for g in selected_groups)
    st.info(f"📊 **Selected:** {len(selected_groups)} group(s) with {total_descriptors} descriptors total")
    st.write("**Selected groups:**")
    for group in selected_groups:
        color = get_group_color(GROUP_INFO[group]['category'])
        st.markdown(f"<p style='color: {color};'>• {group}: {GROUP_INFO[group]['name']} ({GROUP_INFO[group]['descriptor_count']} descriptors)</p>", unsafe_allow_html=True)
else:
    st.info("🔍 No groups selected")

# Calculate button
st.subheader("🧮 Calculate Selected Descriptors")

if selected_groups:
    total_descriptors = sum(GROUP_INFO[g]['descriptor_count'] for g in selected_groups)
    
    # Calculate button
    if st.button(f"🚀 Calculate {len(selected_groups)} Group(s) ({total_descriptors} Descriptors)"):
        with st.spinner(f"Calculating {total_descriptors} descriptors from {len(selected_groups)} group(s)..."):
            results, calc_errors = calculate_selected_groups(df, selected_groups)
            
            if results is not None:
                # Store results in session state
                st.session_state['calculation_results'] = results
                st.session_state['calculated_groups'] = list(selected_groups)
                st.session_state['calculation_errors'] = calc_errors
                st.session_state['combined_results'] = pd.concat([df, results], axis=1)
else:
    st.warning("⚠️ Please select at least one descriptor group to calculate.")

# Persist results display outside button block so downloading does not clear the view
if 'calculation_results' in st.session_state and 'combined_results' in st.session_state:
    results = st.session_state['calculation_results']
    combined_data = st.session_state['combined_results']
    calc_groups = st.session_state.get('calculated_groups', [])
    calc_errors = st.session_state.get('calculation_errors', [])

    succeeded_count = len(df) - len(calc_errors)
    if calc_errors:
        st.warning(
            f"⚠️ Skipped {len(calc_errors)} molecule(s) due to calculation errors. "
            f"Successfully calculated {results.shape[1]} descriptors for {succeeded_count}/{len(df)} molecule(s)."
        )
        errors_df = pd.DataFrame(calc_errors)
        with st.expander(f"📋 View Skipped Molecules Report ({len(calc_errors)} error(s))", expanded=True):
            st.dataframe(errors_df)
            err_filename = f"mold_skipped_report_{uploaded_file.name}" if uploaded_file else "mold_skipped_report.csv"
            st.download_button(
                label="📥 Download Skipped Molecules Report (CSV)",
                data=errors_df.to_csv(index=False),
                file_name=err_filename,
                mime="text/csv",
                key="download_mold_error_report",
            )
    else:
        st.success(f"✅ Successfully calculated {results.shape[1]} descriptors from {len(calc_groups)} group(s)!")

    st.subheader("📈 Results Summary")
    col1, col2, col3 = st.columns(3)
    with col1:
        st.metric("Original Columns", df.shape[1])
    with col2:
        st.metric("New Descriptors", results.shape[1])
    with col3:
        st.metric("Total Columns", combined_data.shape[1])

    with st.expander("📊 Descriptor Breakdown by Group"):
        for group in calc_groups:
            color = get_group_color(GROUP_INFO[group]['category'])
            st.markdown(f"<p style='color: {color};'><b>{group}</b>: {GROUP_INFO[group]['descriptor_count']} descriptors - {GROUP_INFO[group]['name']}</p>", unsafe_allow_html=True)

    filename = f"mold_results_{uploaded_file.name}" if uploaded_file else "mold_results.csv"
    st.download_button(
        label=f"📥 Download Results ({combined_data.shape[1]} columns)",
        data=combined_data.to_csv(index=False),
        file_name=filename,
        mime="text/csv"
    )

    st.subheader("📋 Results Preview")
    st.dataframe(combined_data.head())

    with st.expander("🔍 View Full Results"):
        st.dataframe(combined_data)

# Footer
st.markdown("---")
st.markdown("""
###### 🇪🇺 This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
""")