import streamlit as st
import os
from pathlib import Path
import pandas as pd
import re
from html import escape
st.set_page_config(page_title='About', page_icon='📝', layout="wide", initial_sidebar_state="auto", menu_items=None)
st.title('📝 About')

#st.markdown("""
#            # Under construction
#            """
#            )
#
if os.path.basename(os.path.dirname(__file__)) == "pages":
    root_dir = Path(__file__).parent.parent
else:
    root_dir = Path(__file__).parent

# List of figure paths
logo_path = root_dir / "figures" / "logo.png"
mold_path = root_dir / "figures" / "MolD_classification.png"
medchem_path = root_dir / "figures" / "MedChemBeyond.png"
mc4dd_path = root_dir / "figures" / "mc4dd.jpg"
dbmss_path = root_dir / "figures" / "dbmss.png"
eu_logo_path = root_dir / "figures" / "eu-logo.jpg"
onion_path = root_dir / "figures" / "Macrocycle_Onion.png"
alpha_smarts_path = root_dir / "figures" / "Alpha_Layer_SMARTS.png"
pair_path = root_dir / "figures" / "Pair_Spacing_and_Size.png"
interaction_path = root_dir / "figures" / "interaction.png"

MERGED_TABLE_STYLES = """
<style>
.merged-markdown-table-wrapper {
    width: 100%;
    max-width: 100%;
    overflow-x: auto;
    margin: 1rem 0 1.5rem;
    padding-bottom: 0.25rem;
}

.merged-markdown-table {
    border-collapse: collapse;
    margin-left: 0;
    margin-right: 0;
    table-layout: fixed;
    width: 100%;
}

.merged-markdown-table th,
.merged-markdown-table td {
    border: 1px solid #d8dee4;
    padding: 0.55rem 0.75rem;
    text-align: left;
    vertical-align: middle;
    overflow-wrap: break-word;
    word-break: normal;
    line-height: 1.35;
}

.merged-markdown-table th {
    background: #f6f8fa;
    font-weight: 600;
    text-align: center;
}

.merged-markdown-table code {
    white-space: pre-wrap;
}
</style>
"""

REFERENCE_LINKS = {
    "Viarengo-Baker, 2021": "https://pubs.rsc.org/sc/article-supplement/706373/pdf/d0sc05788f1_suppl/",
    "Cao et al., 2013": "https://academic.oup.com/bioinformatics/article/29/8/1092/233093",
    "Ertl et al., 2020": "https://pubs.acs.org/doi/10.1021/acs.jmedchem.0c00754",
    "Ertl et al., 2025": "https://www.sciencedirect.com/science/article/pii/S0223523425009432",
    "Ertl, 2021": "https://chemrxiv.org/engage/chemrxiv/article-details/60c7558aee301c5479c7b1be",
    "Feng et al, 2025": "https://www.nature.com/articles/s41597-024-04302-z",
    "Kier 1989": "https://onlinelibrary.wiley.com/doi/abs/10.1002/qsar.19890080307",
    "Baell et al., 2010": "https://pubs.acs.org/doi/10.1021/jm901137j",
    "Brenk et al., 2008": "https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cmdc.200700139",
    "Jadhav et al., 2010": "https://pubs.acs.org/doi/10.1021/jm901070c",
    "Doveston et al., 2014": "https://pubs.rsc.org/en/content/articlelanding/2015/ob/c4ob02287d",
}


def _link_reference_citations(text):
    for citation, url in REFERENCE_LINKS.items():
        text = text.replace(f"({citation})", f"([{citation}]({url}))")
        text = re.sub(
            rf"(?<!\[)\b{re.escape(citation)}\b",
            f"[{citation}]({url})",
            text,
        )
    return text


def _split_markdown_table_row(row):
    return [cell.strip() for cell in row.strip().strip("|").split("|")]


def _is_markdown_table_separator(row):
    cells = _split_markdown_table_row(row)
    return bool(cells) and all(re.fullmatch(r":?-{3,}:?", cell.replace(" ", "")) for cell in cells)


def _format_table_cell(cell):
    cell = cell.strip()
    if not cell:
        return "&nbsp;"

    cell = _link_reference_citations(cell)
    cell = re.sub(r"\*{2,}(?=(?:\d+\.|[ivx]+\)|-|`|Note))", "<br>", cell)
    html = escape(cell)
    html = re.sub(
        r"\[([^\]]+)\]\(([^)]+)\)",
        r'<a href="\2" target="_blank" rel="noopener noreferrer">\1</a>',
        html,
    )
    html = re.sub(r"`([^`]+)`", r"<code>\1</code>", html)
    html = re.sub(r"&lt;br\s*/?&gt;", "<br>", html, flags=re.IGNORECASE)
    html = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", html)

    return html


def _normalize_table_rows(rows, width):
    normalized_rows = []
    for row in rows:
        cells = _split_markdown_table_row(row)
        if len(cells) < width:
            cells.extend([""] * (width - len(cells)))
        normalized_rows.append(cells[:width])
    return normalized_rows


def _column_widths_for_table(headers):
    if len(headers) == 5 and headers[0] == "MolDs ID":
        return [360, 240, 520, 380, 760]
    if len(headers) == 4 and headers[0] == "MolDs ID":
        return [320, 240, 620, 360]
    if len(headers) == 3:
        return [220, 140, 380]
    return [240] * len(headers)


def _rowspans_for_duplicate_cells(rows):
    if not rows:
        return [], []

    column_count = len(rows[0])
    spans = [[1] * column_count for _ in rows]
    hidden = [[False] * column_count for _ in rows]

    for col_index in range(column_count):
        row_index = 0
        while row_index < len(rows):
            value = rows[row_index][col_index].strip()
            next_index = row_index + 1

            while next_index < len(rows) and rows[next_index][col_index].strip() == value:
                next_index += 1

            span = next_index - row_index
            if span > 1:
                spans[row_index][col_index] = span
                for duplicate_index in range(row_index + 1, next_index):
                    hidden[duplicate_index][col_index] = True

            row_index = next_index

    return spans, hidden


def _markdown_table_to_html(table_lines):
    headers = _split_markdown_table_row(table_lines[0])
    body_rows = _normalize_table_rows(table_lines[2:], len(headers))
    column_widths = _column_widths_for_table(headers)
    table_min_width = sum(column_widths)
    spans, hidden = _rowspans_for_duplicate_cells(body_rows)

    html_lines = [
        '<div class="merged-markdown-table-wrapper">',
        f'<table class="merged-markdown-table" style="min-width: {table_min_width}px;">',
        "<colgroup>",
        *[f'<col style="width: {width}px;">' for width in column_widths],
        "</colgroup>",
        "<thead>",
        "<tr>",
    ]
    html_lines.extend(f"<th>{_format_table_cell(header)}</th>" for header in headers)
    html_lines.extend(["</tr>", "</thead>", "<tbody>"])

    for row_index, row in enumerate(body_rows):
        html_lines.append("<tr>")
        for col_index, cell in enumerate(row):
            if hidden[row_index][col_index]:
                continue

            rowspan = spans[row_index][col_index]
            rowspan_attribute = f' rowspan="{rowspan}"' if rowspan > 1 else ""
            html_lines.append(f"<td{rowspan_attribute}>{_format_table_cell(cell)}</td>")
        html_lines.append("</tr>")

    html_lines.extend(["</tbody>", "</table>", "</div>"])
    return "\n".join(html_lines)


def _merge_markdown_tables(markdown_text):
    lines = markdown_text.splitlines()
    rendered_lines = []
    index = 0

    while index < len(lines):
        if (
            lines[index].lstrip().startswith("|")
            and index + 1 < len(lines)
            and _is_markdown_table_separator(lines[index + 1])
        ):
            table_lines = [lines[index], lines[index + 1]]
            index += 2
            while index < len(lines) and lines[index].lstrip().startswith("|"):
                table_lines.append(lines[index])
                index += 1
            rendered_lines.append(_markdown_table_to_html(table_lines))
            continue

        rendered_lines.append(lines[index])
        index += 1

    return "\n".join(rendered_lines)


st.markdown(MERGED_TABLE_STYLES, unsafe_allow_html=True)

if logo_path.exists():
    st.image(str(logo_path), width=360)

st.markdown("""
## Introduction 
**Macrocycle Wizard** ([https://mcwizard.streamlit.app](https://mcwizard.streamlit.app)) is a **free and open-source** Python-based web server and toolkit dedicated to macrocyclic compounds (MCs) for medicinal chemistry and cheminformatics applications. It helps users characterize, classify, and visualize macrocyclic compounds, as well as prepare molecular descriptor datasets for machine learning models of MC properties. For large-scale or automated pipelines, the standalone Python package is also available on GitHub at [MedChemBeyond/MacrocycleWizard](https://github.com/MedChemBeyond/MacrocycleWizard).

In order to describe a MC as comprehensively as possible, we propose **151** 2D MolDs organized into **3 categories** and **11 groups (A–K)**:
- **Basic Descriptors** (Group A, 8 MolDs)
- **Macrocycle-Specific Descriptors** (Groups B–G, 62 MolDs)
- **General Descriptors** (Groups H–K, 81 MolDs)

Most of them are inspired by [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f), [Cao et al., 2013](https://academic.oup.com/bioinformatics/article/29/8/1092/233093), 
[Ertl et al., 2020](https://pubs.acs.org/doi/10.1021/acs.jmedchem.0c00754), [Ertl et al., 2025](https://www.sciencedirect.com/science/article/pii/S0223523425009432), and [Ertl et al., 2021](https://chemrxiv.org/engage/chemrxiv/article-details/60c7558aee301c5479c7b1be).

The **151** MolDs are divided into **11** groups:


#### Basic Descriptors
- **Group A**: Basic Descriptors

#### Macrocycle Specific Descriptors
- **Group B**: Macrocycle Ring Structural Descriptors
- **Group C**: Macrocycle Ring Heteroatoms Descriptors
- **Group D**: Macrocycle Fragment Structural Descriptors
- **Group E**: Macrocycle Fragment Heteroatoms Descriptors
- **Group F**: The Ring Interactions with the MC Rings Related Molecular Descriptors
- **Group G**: Macrocycle Ring Topological and Connectivity Descriptors

#### General Molecular Descriptors
- **Group H**: General Macrocyclic Compound Descriptors
- **Group I**: General Macrocyclic Compound Heteroatoms Descriptors
- **Group J**: Number of Common Functional Groups and Rings in General Macrocyclic Compound
- **Group K**: Topological and Connectivity Descriptors of General Macrocyclic Compound

**The details for each MolD can be found below.**
""")

# Display MolD classification overview figure
if mold_path.exists():
    st.image(str(mold_path), caption="Molecular descriptor classification exemplified by enlicitide.", use_column_width=True)
else:
    st.error("Missing MolD_classification.png")


st.markdown(_merge_markdown_tables("""
## Macrocycle Onion

We introduce the **Macrocycle Onion** framework—a systematic approach that decomposes macrocyclic compounds into hierarchical structural layers, enabling layer-by-layer structural analysis and scaffold-based analogue retrieval:

- **Macrocycle Ring Layer**: the largest ring system (MR) within the compound.
- **Peripheral Layer**: MR plus peripheral atoms (single heavy-atom fragments covalently bonded to the MR).
- **Substituent Layer**: MR plus substituent atoms (fragments with ≥ 2 heavy atoms connected to the MR).
- **Alpha Layer**: MR plus alpha atoms (the first heavy atoms directly connected to the MR, encoded as SMILES or SMARTS).

## MolD Explanations

**For full details of each MolD, please refer to the Supporting Information of Feng et al. (2026).**
                                   
### General Definitions:
| MolDs ID                             | MolDs Source           | Definition                                                                                                                                                                                                              | Original Definition, if Different |
| ------------------------------------ | ---------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------- |
| Macrocycle_Ring_SMILES               | (Viarengo-Baker, 2021) | (Viarengo-Baker, 2021)                                                                                                                                                                                                  |                                   |
| Macrocycle_Peripheral_SMILES         | (Viarengo-Baker, 2021) | (Viarengo-Baker, 2021)                                                                                                                                                                                                  |                                   |
| Macrocycle_Substituent_SMILES        | (Viarengo-Baker, 2021) | (Viarengo-Baker, 2021)                                                                                                                                                                                                  |                                   |
| Macrocycle_Alpha_Atoms_SMILES        | New                    | The first heavy atom(s) directly linked to the macrocycle ring. Note: The output only shows the atom and its position on the macrocycle ring; the chemical bond type, e.g., double bond or aromatic bond, is not shown. |                                   |
| Macrocycle_Alpha_Atoms_SMARTS        | New                    | SMARTS of macrocycle alpha atoms. Both macrocycle ring atoms and alpha atoms are encoded as SMARTS tokens for substructure searching.                                                                                    |                                   |
| Macrocycle_Alpha_Atoms_SMARTS_Simple | New                    | Hybrid SMARTS of macrocycle alpha atoms. Only the alpha atom(s) are encoded as SMARTS tokens; the macrocycle ring atoms are shown as ordinary SMILES atoms.                                                              |                                   |
| **For Description Only:**                                                                                                                                                                                                                                                                                                   |
| Macrocycle Fragment                  | New                    | Peripheral + substituent, i.e., all atom groups attached to the macrocycle ring, regardless of whether they contain only one heavy atom or more than one heavy atom.                                                    | (Not shown in the calculation)    |
"""), unsafe_allow_html=True)

if onion_path.exists():
    st.image(str(onion_path), caption="Macrocycle Onion layer classification using telithromycin.", use_column_width=True)
else:
    st.error("Missing Macrocycle_Onion.png")

if alpha_smarts_path.exists():
    st.image(str(alpha_smarts_path), caption="Representing the Alpha Layer as SMARTS preserves hybridization and aromaticity.", use_column_width=True)
else:
    st.error("Missing Alpha_Layer_SMARTS.png")

st.markdown(_merge_markdown_tables("""

### Basic Descriptors

#### Group A: Basic Descriptors
| MolDs ID                         | MolDs Source       | Definition                                                            | Original Definition, if Different | Calculation Details                                                                                                                                                                                                                                               |
| -------------------------------- | ------------------ | --------------------------------------------------------------------- | --------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| A01_Molecular_Weight             | Lipinski's Rule    | Molecular weight                                                      |                                   | Calculated using the RDKit package function `Descriptors.MolWt()`.                                                                                                                                                                                                |
| A02_cLogP                        | Lipinski's Rule    | Calculated LogP                                                       |                                   | Calculated using the RDKit package function `Descriptors.MolLogP()`.                                                                                                                                                                                              |
| A03_Hydrogen_Bond_Donor_Count    | Lipinski's Rule    | Number of hydrogen bond donors                                        |                                   | Calculated using the RDKit package function `Descriptors.NumHDonors()`.                                                                                                                                                                                           |
| A04_Hydrogen_Bond_Acceptor_Count | Lipinski's Rule    | Number of hydrogen bond acceptors                                     |                                   | Calculated using the RDKit package function `Descriptors.NumHAcceptors()`.                                                                                                                                                                                        |
| A05_TPSA                         | Veber's Rule       | Topological polar surface area                                        |                                   | Calculated using the RDKit package function `Descriptors.TPSA()`. Sulfur and phosphorus atoms are included in the calculation.                                                                                                                                    |
| A06_Rotatable_Bond_Count         | Veber's Rule       | Number of rotatable bonds                                             |                                   | Calculated using the RDKit package function `Descriptors.NumRotatableBonds()`.                                                                                                                                                                                    |
| A07_Macrocycle_Ring_Size         | (Feng et al, 2025) | Number of heavy atoms in the largest ring of the macrocyclic compound |                                   | 1. Identify all ring systems in the compound using the RDKit package function `GetRingInfo()`.**2. Identify the largest ring within each ring system. Count the atoms in each ring using the RDKit package function `AtomRings()`, and select the largest ring. |
| A08_Kier_Index                   | (Kier 1989)        | Kappa-1 × Kappa-2 ÷ atom count:a kappa-shape-based measure quantifying molecular flexibility, decreasing with branching, cyclicity, and non-Csp3 atoms, while Kappa-1 (¹K) and Kappa-2 (²K) are shape indices from the "kappa index" framework used to numerically encode molecular shape                                                         |                                   | 1. Calculate Kappa 1, Kappa 2, and the number of heavy atoms using the RDKit package functions `Descriptors.Kappa1()`, `Descriptors.Kappa2()`, and `Descriptors.HeavyAtomCount()`.**2. Calculate the Kier index as Kappa 1 × Kappa 2 / number of heavy atoms.   |



            
### Macrocycle Specific Descriptors

#### Group B: Macrocycle Ring Structural Descriptors

| MolDs ID                            | MolDs Source                                       | Definition                                                                                                                          | Original Definition, if Different | Calculation Details                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           |
| ----------------------------------- | -------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------- | --------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| B01_Normalised_Ring_Ratio           | (Viarengo-Baker, 2021)                 | MolD No.20                                                                                                  |                                   | Calculate the ratio by dividing the macrocycle ring size by the number of heavy atoms.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| B02_Macrocycle_Fsp3_Ratio           | (Viarengo-Baker, 2021)                 | MolD No.65                                                                                                  |                                   | 1. Count the number of sp³-hybridized carbon atoms in the macrocycle ring using `GetSymbol() == 'C'` and `GetHybridization() == Chem.HybridizationType.SP3` in the RDKit package.**2. Divide the number of sp³-hybridized carbon atoms by the macrocycle ring size.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         |
| B03_Ring_Chiral_Centre_Normalised   | (Viarengo-Baker, 2021)                 | MolD No.19                                                                                                  |                                   | 1. Find all chiral centers using `FindMolChiralCenters()` in the RDKit package.**2. Check whether each chiral center is inside the macrocycle ring.**3. Divide the number of chiral centers inside the ring by the macrocycle ring size.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  |
| B04_Ring_Complexity_Carbon          | (Viarengo-Baker, 2021)                 | MolD No.85                                                                                                  |                                   | 1. Add explicit hydrogen atoms to the molecule using `Chem.AddHs()`.**2. Find all rings in the molecule using `mol.GetRingInfo().AtomRings()`.**3. Count the number of carbon atoms in the macrocycle ring. This value is defined as `rC`.**4. For each carbon atom in the main macrocycle ring, count the number of hydrogen atoms directly bonded to it. This value is defined as `rCH`.**5. Calculate the carbon-based ring complexity using the following formula: `rComplxC = [2(rC) - rCH] / [2rC]`.                                                                                                                                                                                                                                                            |
| B05_Ring_Complexity_Heteroatom      | (Viarengo-Baker, 2021)                 | MolD No.86                                                                                                  |                                   | 1. Add explicit hydrogen atoms to the molecule using `Chem.AddHs()`.**2. Identify the largest ring from `mol.GetRingInfo().AtomRings()` and treat it as the main macrocycle ring.**3. Count the carbon, nitrogen, and sulfur atoms in the main ring.**4. Count the C–H and N–H bonds on ring atoms, and detect S=O bonds using the SMARTS pattern `[#16]=O`.**5. Calculate the heteroatom-adjusted ring complexity using the following formula: `rComplxHet = [2(rC) - rCH + rN - rNH + r(S=O)] / [2(rC + rS) + rN]`.                                                                                                                                                                                                                                                 |
| B06_Macrocycle_Amide_Ratio          | (Feng et al, 2025)                                 | (Feng et al, 2025)                                                                                                                  |                                   | 1. Count free amide groups in the macrocycle using the SMARTS pattern `[Nh][CX3]=[O]`.**2. Count substituted amide groups using the SMARTS pattern `[#6](=[#8])-[#7]-[#6]`.**3. Add the free and substituted amide counts to obtain the total number of amide groups in the macrocycle, and normalize this value by the macrocycle ring size using the following formula: `Macrocycle_Amide_Ratio = Total_Amide_Count × 3 / Ring_Size`.                                                                                                                                                                                                                                                                                                                                   |
| B07_Other_Macrocycle_Count          | New in the project                                 | The macrocycles, i.e., rings with more than 12 heavy atoms, inside the macrocyclic compounds except for the maximum macrocycle ring |                                   | 1. Obtain all ring systems using `mol.GetRingInfo().BondRings()`.**2. Convert each bond ring into an atom ring by collecting the atoms from each bond.**3. Keep only rings with 12 or more atoms, which are treated as macrocycles.**4. Remove duplicate macrocycle candidates by checking ring overlap. Two rings are treated as the same macrocycle if they share at least three atoms and the shared atoms account for more than 50% of the smaller ring. This correctly handles cases where a bridged benzene ring is part of a macrocycle, thereby avoiding double counting, e.g., paths 1,2,3,4 and 1,6,5,4 in benzene.**5. Count the remaining unique macrocycles, excluding the main macrocycle: `Other_Macrocycle_Count = Number of unique macrocycles - 1`. |
| B08_Macrocycle_Exocyclic_Atom_Count | New in the project, but was inspired by Ertl, 2021 | Heavy atoms connected by multiple bonds to a ring                                                                                   |                                   | 1. Examine all bonds in the molecule using `mol.GetBonds()`.**2. For each bond, obtain the atom indices of the two bonded atoms using `GetBeginAtomIdx()` and `GetEndAtomIdx()`.**3. Keep only multiple bonds, i.e., double or triple bonds.**4. Check whether each multiple bond connects one atom inside the macrocycle ring and one atom outside the macrocycle ring.**5. Count these bonds as exocyclic multiple bonds attached to the macrocycle.                                                                                                                                                                                                                                                                                                                |

            
#### Group C: Macrocycle Ring Heteroatoms Descriptors
| MolDs ID                          | MolDs Source                       | Definition                         | Original Definition, if Different | Calculation Details                                                                                                                                                                                                                     |
| --------------------------------- | ---------------------------------- | ---------------------------------- | --------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| C01_Ring_Heteroatom_Ratio         | (Viarengo-Baker, 2021) | MolD No.22 |                                   | 1. Count the number of heteroatoms in the macrocycle ring using `Chem.rdMolDescriptors.CalcNumHeteroatoms()` in the RDKit package.**2. Divide the heteroatom count by the macrocycle ring size.                                       |
| C02_Ring_Oxygen_Ratio             | (Viarengo-Baker, 2021) | MolD No.24 |                                   | 1. Count each atom within the macrocycle ring using `atom.GetAtomicNum()` in the RDKit package. For example, `atom.GetAtomicNum() == 8`, where 8 corresponds to oxygen.**2. Divide the oxygen atom count by the macrocycle ring size. |
| C03_Ring_Nitrogen_Ratio           | (Viarengo-Baker, 2021) | MolD No.26 |                                   | Same as C02, using nitrogen atoms, e.g., `atom.GetAtomicNum() == 7`.                                                                                                                                                                                                                                         |
| C04_Ring_Sulfur_Ratio             | (Viarengo-Baker, 2021) | MolD No.32 |                                   | Same as C02, using sulfur atoms, e.g., `atom.GetAtomicNum() == 16`.                                                                                                                                                                                                                                        |
| C05_Ring_Nitrogen_to_Oxygen_Ratio | (Viarengo-Baker, 2021) | MolD No.44 |                                   | Divide the number of nitrogen atoms by the number of oxygen atoms inside the macrocycle ring. Add 1 to both the numerator and denominator to avoid division-by-zero errors.                                                             |
| C06_Free_Amide_Count              | (Feng et al, 2025)                 | (Feng et al, 2025)                 |                                   | Count free amide groups in the macrocycle using the SMARTS pattern `[Nh][CX3]=[O]`.                                                                                                                                                     |
| C07_Substituent_Amide_Count       | (Feng et al, 2025)                 | (Feng et al, 2025)                 |                                   | Count substituted amide groups using the SMARTS pattern `[#6](=[#8])-[#7]-[#6]`.                                                                                                                                                        |
| C08_Overall_Amide_Count           | (Feng et al, 2025)                 | (Feng et al, 2025)                 |                                   | Add the free and substituted amide counts.                                                                                                                                                                                              |
| C09_Macrocycle_Free_Amide_Ratio   | (Feng et al, 2025)                 | (Feng et al, 2025)                 |                                   | `Macrocycle_Free_Amide_Ratio = Free_Amide_Count × 3 / Ring_Size`                                                                                                                                                                        |

#### Group D: Macrocycle Fragment Structural Descriptors
| MolDs ID                                           | MolDs Source                       | Definition                                                                                                     | Original Definition, if Different                                                                                                                                                 | Calculation Details                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                          |
| -------------------------------------------------- | ---------------------------------- | -------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| D01_Substituent_Fsp3_Ratio                         | (Viarengo-Baker, 2021) | MolD No.64                                                                             |                                                                                                                                                                                   | 1. Identify the main macrocycle ring and select all atoms outside this ring as fragment atoms, and keep only fragments with at least 2 heavy atoms using `HeavyAtomCount`.****2. Count all carbon atoms in the substituent and the sp³ carbons using `atom.GetHybridization() == Chem.HybridizationType.SP3`, then calculate:**`Substituent Fsp3 Ratio = sp3 substituent carbons / all carbon atoms in the substituent`                                                                                                                                                                                                                                                |
| D02_Substituent_Flexibility_Ratio                  | (Viarengo-Baker, 2021) | MolD No.87                                                                             |                                                                                                                                                                                   | 1. Identify all fragment atoms outside the main macrocycle ring, then count peripheral fragments with exactly 1 heavy atom using `HeavyAtomCount`.**2. Count the molecule rotatable bonds using `Descriptors.NumRotatableBonds`, then calculate:**`Substituent Flexibility Ratio = (numRotatableBonds + 1) / (HA - ring size - peripheral fragment count + 1)`                                                                                                                                                                                                                                                                                                      |
| D03_Fragment_Rigid_Bond                            | (Viarengo-Baker, 2021), MolD No.88 | All of the bonds that link to the macrocycle ring minus the rotatable bonds                                    | (Viarengo-Baker, 2021), MolD No.88****`subRotation = subConnectionDoubleBond + numNonSpiroFusedRings + numSpiroRings`****Here we use all bonds - rotatable bonds instead. | 1. Identify the main macrocycle ring, then check every bond with `mol.GetBonds()` to find bonds directly linking ring atoms to non-ring fragment atoms.****2. Count all ring and fragment linking bonds, then count the rotatable ones as single, non-ring, non-hydrogen bonds using `bond.GetBondType()`, `bond.IsInRing()`, and `atom.GetAtomicNum()`. Calculate:**`Fragment Rigid Bond = total ring and fragment linking bonds - rotatable ring and fragment linking bonds`                                                                                                                                                                                         |
| D04_Large_Substituent_Count                        | (Viarengo-Baker, 2021) | MolD No.10                                                                             |                                                                                                                                                                                   | 1. Identify all fragment atoms outside the main macrocycle ring.****2. Count fragments by heavy-atom size, then calculate:**`Large Substituent Count = number of fragments with at least 5 heavy atoms`**`Small Substituent Count = number of fragments with 2–4 heavy atoms`                                                                                                                                                                                                                                                                                                                                                                                        |
| D05_Small_Substituent_Count                        | (Viarengo-Baker, 2021) | MolD No.11                                                                             |                                                                                                                                                                                   | 1. Identify all fragment atoms outside the main macrocycle ring.****2. Count fragments by heavy-atom size, then calculate:**`Large Substituent Count = number of fragments with at least 5 heavy atoms`**`Small Substituent Count = number of fragments with 2–4 heavy atoms`                                                                                                                                                                                                                                                                                                                                                                                        |
| D06_Normalised_Substituent_Heavy_Atom              | (Viarengo-Baker, 2021) | MolD No.12                                                                             |                                                                                                                                                                                   | Add all substituent atoms divided by all heavy atoms.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| D07_Normalised_Substituent_to_Macrocycle_Ring_Size | (Viarengo-Baker, 2021) | MolD No.13                                                                             |                                                                                                                                                                                   | The number of substituents divided by macrocycle ring size.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  |
| D08_Normalised_Peripheral_to_Macrocycle_Ring_Size  | (Viarengo-Baker, 2021) | MolD No.14                                                                             |                                                                                                                                                                                   | The number of peripheral groups divided by macrocycle ring size.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             |
| D09_Max_Substituent_Size                           | (Viarengo-Baker, 2021) | MolD No.67                                                                             |                                                                                                                                                                                   | Count the maximum, minimum, mean, standard deviation, and coefficient of variation of the substituents.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| D10_Min_Substituent_Size                           | (Viarengo-Baker, 2021) | MolD No.68                                                                             |                                                                                                                                                                                   | Count the maximum, minimum, mean, standard deviation, and coefficient of variation of the substituents.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| D11_Mean_Substituent_Size                          | (Viarengo-Baker, 2021) | MolD No.69                                                                             |                                                                                                                                                                                   | Count the maximum, minimum, mean, standard deviation, and coefficient of variation of the substituents.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| D12_Substituent_Size_Standard_Deviation            | (Viarengo-Baker, 2021) | MolD No.70                                                                             |                                                                                                                                                                                   | Count the maximum, minimum, mean, standard deviation, and coefficient of variation of the substituents.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| D13_Substituent_Size_Coefficient_of_Variation      | (Viarengo-Baker, 2021) | MolD No.71**Note that Distribution in the original paper is Coefficient_of_Variation |                                                                                                                                                                                   | Count the maximum, minimum, mean, standard deviation, and coefficient of variation of the substituents.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| D14_Max_Pair_Spacing                               | (Viarengo-Baker, 2021), MolD No.72 | The number of macrocyclic heavy atoms of each fragment pair.                                                   | Whitty's definition measures the distance between consecutive, neighboring substituents around the ring.                                                                          | 1. Identify the main macrocycle ring and fragment attachment sites, including both substituents and HA=1 peripheral groups.**2. Record the connected macrocycle atoms and remove duplicated attachment positions using `atom.GetNeighbors()` and `atom.GetIdx()`.**3. Build a graph of the macrocycle ring using ring atoms as nodes and ring bonds as edges.**4. Calculate the shortest path between every pair of attachment sites on the ring using `nx.shortest_path()`.**5. Define the gap size as the shortest-path bond distance minus 1, then calculate the maximum, minimum, mean, standard deviation, and coefficient of variation of all valid gap sizes. |
| D15_Min_Pair_Spacing                               | (Viarengo-Baker, 2021), MolD No.73 | The number of macrocyclic heavy atoms of each fragment pair.                                                   | Whitty's definition measures the distance between consecutive, neighboring substituents around the ring.                                                                          | 1. Identify the main macrocycle ring and fragment attachment sites, including both substituents and HA=1 peripheral groups.**2. Record the connected macrocycle atoms and remove duplicated attachment positions using `atom.GetNeighbors()` and `atom.GetIdx()`.**3. Build a graph of the macrocycle ring using ring atoms as nodes and ring bonds as edges.**4. Calculate the shortest path between every pair of attachment sites on the ring using `nx.shortest_path()`.**5. Define the gap size as the shortest-path bond distance minus 1, then calculate the maximum, minimum, mean, standard deviation, and coefficient of variation of all valid gap sizes. |
| D16_Mean_Pair_Spacing                              | (Viarengo-Baker, 2021), MolD No.74 | The number of macrocyclic heavy atoms of each fragment pair.                                                   | Whitty's definition measures the distance between consecutive, neighboring substituents around the ring.                                                                          | 1. Identify the main macrocycle ring and fragment attachment sites, including both substituents and HA=1 peripheral groups.**2. Record the connected macrocycle atoms and remove duplicated attachment positions using `atom.GetNeighbors()` and `atom.GetIdx()`.**3. Build a graph of the macrocycle ring using ring atoms as nodes and ring bonds as edges.**4. Calculate the shortest path between every pair of attachment sites on the ring using `nx.shortest_path()`.**5. Define the gap size as the shortest-path bond distance minus 1, then calculate the maximum, minimum, mean, standard deviation, and coefficient of variation of all valid gap sizes. |
| D17_Pair_Spacing_Standard_Deviation                | (Viarengo-Baker, 2021), MolD No.75 | The number of macrocyclic heavy atoms of each fragment pair.                                                   | Whitty's definition measures the distance between consecutive, neighboring substituents around the ring.                                                                          | 1. Identify the main macrocycle ring and fragment attachment sites, including both substituents and HA=1 peripheral groups.**2. Record the connected macrocycle atoms and remove duplicated attachment positions using `atom.GetNeighbors()` and `atom.GetIdx()`.**3. Build a graph of the macrocycle ring using ring atoms as nodes and ring bonds as edges.**4. Calculate the shortest path between every pair of attachment sites on the ring using `nx.shortest_path()`.**5. Define the gap size as the shortest-path bond distance minus 1, then calculate the maximum, minimum, mean, standard deviation, and coefficient of variation of all valid gap sizes. |
| D18_Pair_Spacing_Coefficient_of_Variation          | New in the project                 | The number of macrocyclic heavy atoms of each fragment pair.                                                   | Whitty's definition measures the distance between consecutive, neighboring substituents around the ring.                                                                          | 1. Identify the main macrocycle ring and fragment attachment sites, including both substituents and HA=1 peripheral groups.**2. Record the connected macrocycle atoms and remove duplicated attachment positions using `atom.GetNeighbors()` and `atom.GetIdx()`.**3. Build a graph of the macrocycle ring using ring atoms as nodes and ring bonds as edges.**4. Calculate the shortest path between every pair of attachment sites on the ring using `nx.shortest_path()`.**5. Define the gap size as the shortest-path bond distance minus 1, then calculate the maximum, minimum, mean, standard deviation, and coefficient of variation of all valid gap sizes. |
"""), unsafe_allow_html=True)

if pair_path.exists():
    st.image(str(pair_path), use_column_width=True)
else:
    st.error("Missing Pair_Spacing_and_Size.png")

st.markdown(_merge_markdown_tables("""

#### Group E: Macrocycle Fragment Heteroatoms Descriptors
| MolDs ID                                                   | MolDs Source                       | Definition                         | Original Definition, if Different | Calculation Details                                                                                                                                                          |
| ---------------------------------------------------------- | ---------------------------------- | ---------------------------------- | --------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| E01_Substituent_Heteroatom_to_Substituent_Heavy_Atom_Ratio | (Viarengo-Baker, 2021) | MolD No.43 |                                   | Count the substituent heteroatoms divided by total substituent heavy atoms.                                                                                                  |
| E02_Peripheral_Heteroatom_to_Peripheral_Heavy_Atom_Ratio   | (Viarengo-Baker, 2021) | MolD No.50 |                                   | Count the peripheral heteroatoms divided by total peripheral heavy atoms.                                                                                                    |
| E03_Substituent_N_to_O_Ratio                               | (Viarengo-Baker, 2021) | MolD No.15 |                                   | Divide the number of nitrogen atoms by the number of oxygen atoms inside the substituent. Add 1 to both the numerator and denominator to avoid division-by-zero errors.      |
| E04_Peripheral_N_to_O_Ratio                                | (Viarengo-Baker, 2021) | MolD No.16 |                                   | Divide the number of nitrogen atoms by the number of oxygen atoms inside the peripheral group. Add 1 to both the numerator and denominator to avoid division-by-zero errors. |
| E05_Substituent_O_to_Substituent_Heavy_Atom_Ratio          | (Viarengo-Baker, 2021) | MolD No.39 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E06_Peripheral_O_to_Peripheral_Heavy_Atom_Ratio            | (Viarengo-Baker, 2021) | MolD No.46 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E07_Substituent_N_to_Substituent_Heavy_Atom_Ratio          | (Viarengo-Baker, 2021) | MolD No.38 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E08_Peripheral_N_to_Peripheral_Heavy_Atom_Ratio            | (Viarengo-Baker, 2021) | MolD No.45 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E09_Substituent_P_to_Substituent_Heavy_Atom_Ratio          | New                                | New                                |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E10_Peripheral_P_to_Peripheral_Heavy_Atom_Ratio            | New                                | New                                |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E11_Substituent_S_to_Substituent_Heavy_Atom_Ratio          | (Viarengo-Baker, 2021) | MolD No.42 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E12_Peripheral_S_to_Peripheral_Heavy_Atom_Ratio            | (Viarengo-Baker, 2021) | MolD No.49 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E13_Substituent_F_to_Substituent_Heavy_Atom_Ratio          | (Viarengo-Baker, 2021) | MolD No.40 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E14_Peripheral_F_to_Peripheral_Heavy_Atom_Ratio            | (Viarengo-Baker, 2021) | MolD No.47 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E15_Substituent_Cl_to_Substituent_Heavy_Atom_Ratio         | (Viarengo-Baker, 2021) | MolD No.41 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |
| E16_Peripheral_Cl_to_Peripheral_Heavy_Atom_Ratio           | (Viarengo-Baker, 2021) | MolD No.48 |                                   | Count each heteroatom type in the substituent or peripheral group, then divide by the total number of substituent or peripheral heavy atoms.                                 |


#### Group F: The Ring Interactions with the MC Rings Related Molecular Descriptors
| MolDs ID                                     | MolDs Source                       | Definition                                                                                                                                                                                                                                                                                                                  | Original Definition, if Different                                                                                                                                                                                                               | Calculation Details                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       |
| -------------------------------------------- | ---------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| F01_Spiro_Atom_in_Macrocycle_Ring_Ratio      | (Viarengo-Baker, 2021), MolD No.35 | Count of ring atoms that are connected to the main MC ring via a unique atom, normalised by the macrocycle ring size                                                                                                                                                                                                        | (Viarengo-Baker, 2021) counted the number of spiro rings. But the number should be the same. The calculation result is the number, not the normalised ratio.                                                                                    | 1. Identify the main macrocycle ring and get all ring systems in the molecule using `mol.GetRingInfo().AtomRings()`.**2. For each atom in the main macrocycle ring, check which rings contain this atom.**3. If the atom belongs to two or more rings, compare each pair of these rings using `set(ring1).intersection(set(ring2))`.**4. Count the atom as a spiro atom only when two rings share exactly one atom, and this shared atom is the macrocycle atom being checked.**5. Calculate the spiro-atom ratio as:**`Spiro Atom in Macrocycle Ring Ratio = number of macrocycle spiro atoms / macrocycle ring size`                                                                                                          |
| F02_Fused_Bond_in_Macrocycle_Ring_Ratio      | (Viarengo-Baker, 2021), MolD No.36 | Count of bonds that are connected to the main MC ring via a unique bond, normalised by the macrocycle ring size                                                                                                                                                                                                             | (Viarengo-Baker, 2021) counted the number of fused rings. But the number should be the same. Different from MolD No.35, they did normalisation for fused rings.                                                                                 | 1. Identify the main macrocycle ring and get all rings in the molecule using `mol.GetRingInfo().AtomRings()`.**2. Build the set of macrocycle bonds by checking adjacent macrocycle atoms with `mol.GetBondBetweenAtoms()` and storing each bond index using `bond.GetIdx()`.**3. For each non-macrocycle ring, find the atoms it shares with the macrocycle using `set(ring).intersection(macrocycle_atoms_set)`.**4. Count a fused bond only when the non-macrocycle ring shares exactly two atoms with the macrocycle, and these two atoms are directly bonded by a macrocycle bond.**5. Calculate the fused-bond ratio as:**`Fused Bond in Macrocycle Ring Ratio = number of fused macrocycle bonds / macrocycle ring size` |
| F03_Bridgehead_Atom_in_Macrocycle_Ring_Ratio | New, directly provided by RDKit    | Number of bridgehead atoms, i.e., atoms shared between rings that share at least two bonds, within the macrocycle ring, normalised by the macrocycle ring size.**However, different from the original paper, bridge rings in MacrocycleWizard are not considered as fused ring.**                                                                                                                                                              | What (Viarengo-Baker, 2021), MolD No.37 counted, i.e., bridge, is the bond(s) that make the bridge ring. Counting the ring and atom is more suitable for the RDKit package. Therefore, the original definition is not included in this project. | 1. Calculate the total number of bridgehead atoms in the whole molecule using `rdMolDescriptors.CalcNumBridgeheadAtoms(mol)`.**2. Calculate bridgehead atoms in each fragment using `rdMolDescriptors.CalcNumBridgeheadAtoms(frag_mol)`.**3. Estimate macrocycle bridgehead atoms as:**`macrocycle bridgehead atoms = max(0, total bridgehead atoms - fragment bridgehead atoms)`**4. Calculate the bridgehead-atom ratio as:**`Bridgehead Atom in Macrocycle Ring Ratio = macrocycle bridgehead atoms / macrocycle ring size` |
| F04_Bridge_Ring_in_Macrocycle_Ring_Ratio     | New                                | Count of ring(s) that make a bridge ring with the MC, normalised by the macrocycle ring size. The condition might be:**i) A ring that has three or more atoms in common with the main ring, i.e., MC.**ii) A ring that has two atoms in common with the main ring, but the two atoms are not adjacent on the main ring. |                                                                                                                                                                                                                                                 | 1. Find chemically relevant rings in the molecule, then define the largest ring as the main macrocycle ring.**2. For each other ring, find the atoms shared with the macrocycle using `set(ring).intersection(main_ring_atoms)`.**3. Count the ring as a bridge ring if it shares three or more atoms with the macrocycle.**4. If the ring shares exactly two atoms, check whether these atoms are directly bonded using `mol.GetBonds()` and `bond.GetBeginAtomIdx()` / `bond.GetEndAtomIdx()`; count it only when the two atoms are not adjacent.**5. Calculate the bridge-ring ratio as:**`Bridge Ring in Macrocycle Ring Ratio = number of bridge rings / macrocycle ring size`                                             |
| F05_Bridge_Atom_in_Macrocycle_Ring_Ratio     | New                                | The number of atom(s) that make a bridge ring, as defined in F04                                                                                                                                                                                                                                                            |                                                                                                                                                                                                                                                 | 1. Identify bridge rings using the same rule as F04: rings sharing three or more macrocycle atoms, or sharing two non-adjacent macrocycle atoms.**2. For each bridge ring, collect all atoms that are also part of the main macrocycle using `set(ring).intersection(macrocycle_atoms)`.**3. Count these shared macrocycle atoms as bridge atoms, including bridgehead atoms.**4. Calculate the bridge-atom ratio as:**`Bridge Atom in Macrocycle Ring Ratio = number of macrocycle bridge atoms / macrocycle ring size`                                                                                                                                                                                                          |
| F06_Restricted_Bond_in_Macrocycle_Ring_Ratio | (Viarengo-Baker, 2021) | MolD No.82                                                                                                                                                                                                                                                                                          |                                                                                                                                                                                                                                                 | 1. Count bonds in the macrocycle that are rigidified:**- Bonds that are part of a ring fusion**- Bridge bonds**- Amide bonds**- Double, triple, and aromatic bonds**2. Add them together and divide by the macrocycle ring size.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                |
"""), unsafe_allow_html=True)

if interaction_path.exists():
    st.image(str(interaction_path), use_column_width=True)
else:
    st.error("Missing interaction.png")

st.markdown(_merge_markdown_tables("""


#### Group G: Macrocycle Ring Topological and Connectivity Descriptors

💡 **In this group of MolDs, we calculated the MolD by the package [PyBioMed](https://github.com/gadsbyfly/PyBioMed), the details can be found [here](https://www.researchgate.net/publication/235919348_manual_for_chemopy).**
| MolDs ID         | MolDs Source | Definition                                                                                                                                                                                                                                                                                                                | Original Definition, if Different | Calculation Details                                                                                         |
| ---------------- | ------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| G01_Weiner_Ring  | New          | The topological and connectivity values of the macrocycle ring. All of these MolDs are calculated by the PyBioMed package.The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | 1. Get the macrocycle ring structure.2. Count with the PyBioMed package: `topology.CalculateWeiner()`.  |
| G02_Harary_Ring  | New          | The topological and connectivity values of the macrocycle ring. All of these MolDs are calculated by the PyBioMed package.The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | 1. Get the macrocycle ring structure.2. Count with the PyBioMed package: `topology.CalculateHarary()`.  |
| G03_Balaban_Ring | New          | The topological and connectivity values of the macrocycle ring. All of these MolDs are calculated by the PyBioMed package.The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | 1. Get the macrocycle ring structure.2. Count with the PyBioMed package: `topology.CalculateBalaban()`. |
| G04_BertzCT_Ring | New          | The topological and connectivity values of the macrocycle ring. All of these MolDs are calculated by the PyBioMed package.The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | 1. Get the macrocycle ring structure.2. Count with the PyBioMed package: `topology.CalculateBertzCT()`. |
| G05_Xu_Ring      | New          | The topological and connectivity values of the macrocycle ring. All of these MolDs are calculated by the PyBioMed package.The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | 1. Get the macrocycle ring structure.2. Count with the PyBioMed package: `topology.CalculateXuIndex()`. |

---

### General Molecular Descriptors

#### Group H: General Macrocyclic Compound Descriptors
| MolDs ID                                                                          | MolDs Source                       | Definition                                                                                                                                                                                                                         | Original Definition, if Different | Calculation Details                                                                                                                                                                       |
| --------------------------------------------------------------------------------- | ---------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| H01_Heavy_Atom_Count                                                              | General                            | Count of non-hydrogen atoms within the whole macrocyclic compound                                                                                                                                                                  |                                   | Calculate with the RDKit package: `Descriptors.HeavyAtomCount()`.                                                                                                                         |
| H02_Carbon_Atom_Count                                                             | General                            | Count of carbon atoms within the whole macrocyclic compound                                                                                                                                                                        |                                   | Calculate with the RDKit package using `mol.GetAtoms()` and count atoms where `atom.GetSymbol() == 'C'`.                                                                                  |
| H03_Exocyclic_Atom_Count                                                          | (Ertl, 2021)               | MolD 5                                                                                                                                                                                                               |                                   | 1. Get all rings using `mol.GetRingInfo().AtomRings()`.2. For each ring, count outside atoms connected to ring atoms by double or triple bonds using `bond.GetBondType()`.            |
| H04_Atom_with_at_Least_Two_Connected_Atoms_Having_More_than_Two_Connections_Count | (Ertl, 2021)              | MolD 16                                                                                                                                                                                                              |                                   | For each atom, get its neighbours using `atom.GetNeighbors()`. Count the atom if at least two neighbouring atoms have total bond connections greater than 2.                              |
| H05_Atom_in_Conjugated_Ring_Count                                                 | (Ertl, 2021), MolD 2               | (Ertl, 2021), MolD 2A conjugated ring is defined here as:1. an aromatic ring; or2. a ring in which all ring bonds are marked as conjugated by RDKit.                                                                   |                                   | Get all rings using `mol.GetRingInfo().AtomRings()`. Count atoms that belong to aromatic rings or rings where all ring bonds are conjugated.                                              |
| H06_Bond_Count                                                                    | General                            | Count of bonds within the whole macrocyclic compound                                                                                                                                                                               |                                   | Calculate with the RDKit package: `GetNumBonds()`.                                                                                                                                        |
| H07_Bond_with_at_Least_Three_Connections_on_Both_Atoms_Count                      | (Ertl, 2021)              | MolD 22                                                                                                                                                                                                              |                                   | Loop through all bonds using `mol.GetBonds()`. Count a bond if both bonded atoms have total bond connections of at least 3.                                                               |
| H08_Ring_Count                                                                    | General                            | Count of all ring system(s) within the whole macrocyclic compound                                                                                                                                                                  |                                   | Count the total number of rings using `mol.GetRingInfo().NumRings()`.                                                                                                                     |
| H09_Aromatic_Ring_Count                                                           | General                            | Count of all aromatic system(s) within the whole macrocyclic compound                                                                                                                                                              |                                   | Get all rings using `mol.GetRingInfo().AtomRings()`. Count rings where all atoms are aromatic using `atom.GetIsAromatic()`.                                                               |
| H10_Hetero_Ring_Count                                                             | General                            | Count of all heteroring system(s) within the whole macrocyclic compound                                                                                                                                                            |                                   | Get all rings using `mol.GetRingInfo().AtomRings()`. Count rings containing at least one atom whose symbol is not C or H.                                                                 |
| H11_Simple_Ring_Count                                                             | (Ertl, 2021)              | MolD 28                                                                                                                                                                                                              |                                   | Get all rings using `mol.GetRingInfo().AtomRings()`. Count rings that do not share atoms with other rings and do not have exocyclic double or triple bonds, using the same method as H03. |
| H12_Ring_System_Count                                                             | (Ertl, 2021)              | MolD 36                                                                                                                                                                                                              |                                   | Add rings that are fused or bridged and a single ring with at least one exocyclic atom connected to the ring by a multiple bond.                                                          |
| H13_Charged_Atom_Count                                                            | General                            | Count of all charged atom(s) within the whole macrocyclic compound                                                                                                                                                                 |                                   | Calculate with the RDKit package:`sum(1 for atom in mol.GetAtoms() if atom.GetFormalCharge() != 0)`                                                                                   |
| H14_Net_Charge                                                                    | General                            | The sum charged state within the whole macrocyclic compound                                                                                                                                                                        |                                   | Calculate with the RDKit package: `rdmolops.GetFormalCharge()`.                                                                                                                           |
| H15_Carbon_SP3_Hybridisation_Ratio                                                | (Viarengo-Baker, 2021) | MolD No.66                                                                                                                                                                                                 |                                   | Count all carbon atoms and the sp³ carbons using `atom.GetHybridization() == Chem.HybridizationType.SP3`, then calculate:`Carbon Fsp3 Ratio = sp3 carbon atoms / all carbon atoms`    |
| H16_Chiral_Centre_to_Heavy_Atom_Ratio                                             | (Viarengo-Baker, 2021) | MolD No.18                                                                                                                                                                                                 |                                   | Calculate with the RDKit package using `Chem.FindMolChiralCenters()`, then divide by all heavy atoms.                                                                                     |
| H17_Degree_of_Unsaturation_Index                                                  | (Viarengo-Baker, 2021) | MolD No.62                                                                                                                                                                                                 |                                   | `moleculeUnsaturation = (numCarbons) - [(numHydrogens) / 2] - [(numHalogens) / 2] + [(numNitrogens) / 2] + [(numPhosphorus) / 2] + 1 + [(netFormalCharge) / 2]`                           |
| H18_Hydrophilic_Index                                                             | General                            | Calculated by the PyBioMed package.The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Calculate with the PyBioMed package: `molproperty.CalculateHydrophilicityFactor()`.                                                                                                       |

#### Group I: General Macrocyclic Compound Heteroatoms Descriptors
| MolDs ID                                                    | MolDs Source                       | Definition                                                                                       | Original Definition, if Different | Calculation Details                                                                                                                                                                                                                                   |
| ----------------------------------------------------------- | ---------------------------------- | ------------------------------------------------------------------------------------------------ | --------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| I01_Heteroatom_to_Heavy_Atom_Ratio                          | (Viarengo-Baker, 2021) | MolD No.23                                                               |                                   | Count each heteroatom divided by total heavy atoms, or their ratio.                                                                                                                                                                                   |
| I02_Total_N_to_O_Ratio                                      | (Viarengo-Baker, 2021) | MolD No.17                                                               |                                   | Count each heteroatom divided by total heavy atoms, or their ratio.                                                                                                                                                                                   |
| I03_Total_Oxygen_to_Heavy_Atom_Ratio                        | (Viarengo-Baker, 2021) | MolD No.25                                                               |                                   | Count each heteroatom divided by total heavy atoms, or their ratio.                                                                                                                                                                                   |
| I04_Total_Nitrogen_to_Heavy_Atom_Ratio                      | (Viarengo-Baker, 2021) | MolD No.27                                                               |                                   | Count each heteroatom divided by total heavy atoms, or their ratio.                                                                                                                                                                                   |
| I05_Total_Sulfur_to_Heavy_Atom_Ratio                        | (Viarengo-Baker, 2021) | MolD No.33                                                               |                                   | Count each heteroatom divided by total heavy atoms, or their ratio.                                                                                                                                                                                   |
| I06_Total_Phosphorus_to_Heavy_Atom_Ratio                    | New                                | Count of phosphorus atoms in the compound normalised by all heavy atoms                          |                                   | Count each heteroatom divided by total heavy atoms, or their ratio.                                                                                                                                                                                   |
| I07_Other_Heteroatom_to_Heavy_Atom_Ratio                    | New                                | Count of other heteroatoms, excluding H, C, N, O, S, P, Cl, and F, normalised by all heavy atoms |                                   | Count each heteroatom divided by total heavy atoms, or their ratio.                                                                                                                                                                                   |
| I08_Heteroatom_with_More_than_Two_Connections_Count         | (Ertl, 2021)              | MolD 14                                                                            |                                   | Loop through all atoms using `mol.GetAtoms()`. Select heteroatoms whose symbol is not C or H, then sum their bond connections using `atom.GetBonds()` and `bond.GetBondType()`. Count the heteroatom if its total connection value is greater than 2. |
| I09_Carbon_Atom_Connected_to_at_Least_Two_Heteroatoms_Count | (Ertl, 2021)              | MolD 15                                                                            |                                   | Loop through all carbon atoms using `mol.GetAtoms()` and `atom.GetSymbol() == 'C'`. For each carbon, use `atom.GetNeighbors()` to count neighbouring heteroatoms. Count the carbon if it is connected to at least two heteroatoms.                    |
| I10_Bond_Connecting_Two_Heteroatoms_Count                   | (Ertl, 2021)              | MolD 20                                                                           |                                   | Loop through all bonds using `mol.GetBonds()`. Get the two bonded atoms with `bond.GetBeginAtom()` and `bond.GetEndAtom()`, then count the bond if both atoms are heteroatoms.                                                                        |
| I11_Carbon_Carbon_Bond_Each_Carbon_with_Heteroatom_Count    | (Ertl, 2021)              | MolD 21                                                                            |                                   | Loop through all bonds using `mol.GetBonds()`. Select C–C bonds, then use `atom.GetNeighbors()` to check whether each carbon has at least one heteroatom neighbour. Count the bond only if both carbon atoms satisfy this condition.                  |

#### Group J: Number of Common Functional Groups and Rings in General Macrocyclic Compound
| MolDs ID                                      | MolDs Source                                                                                                   | Definition                                                                                                                                                                                                                                                                              | Original Definition, if Different | Calculation Details                                                           |
| --------------------------------------------- | -------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------- | ----------------------------------------------------------------------------- |
| J01_PAINS_Count                               |  (Baell et al., 2010)                                                                                   | Pan Assay Interference Compounds (PAINS) are molecules that display non-specific binding, leading to unwanted side effects and false positives in virtual screening.                                                                                                                    |                                   | Calculate with the RDKit package: `FilterCatalogParams.FilterCatalogs.PAINS`. |
| J02_Brenk_Count                               |  (Brenk et al., 2008)                                                                                   | The Brenk filter removes molecules containing substructures with undesirable pharmacokinetics or toxicity. These include sulfates and phosphates that contribute to unfavourable pharmacokinetics, nitro groups which are mutagenic, and 2-halopyridines and thiols which are reactive. |                                   | Calculate with the RDKit package: `FilterCatalogParams.FilterCatalogs.BRENK`. |
| J03_NIH_Count                                 |  (Jadhav et al., 2010)<br>and<br>(Doveston et al., 2014)                                                | The NIH filter defines a list of functional groups with undesirable properties. These are split into reactive functionalities and medicinal chemistry exclusions.                                                                                                                       |                                   | Calculate with the RDKit package: `FilterCatalogParams.FilterCatalogs.NIH`.   |
| J04_Num_Alkyl_Groups - J24_Pyranose_Count     | (Ertl et al., 2020)                                                                                            | Most frequent functional groups according to (Ertl et al., 2020).                                                                                                                                                                                                                       |                                   | Count each functional group / frequent ring system by SMARTS.                 |
| J25_Benzene_Count - J44_Tetrahydrofuran_Count | (Ertl et al., 2025)                                                                                            | Most frequent ring systems according to (Ertl et al., 2025).                                                                                                                                                                                                                            |                                   | Count each functional group / frequent ring system by SMARTS.                 |

#### Group K: Topological and Connectivity Descriptors of General Macrocyclic Compound
| MolDs ID      | MolDs Source | Definition                                                                                                                                                                                                                                                                                                                | Original Definition, if Different | Calculation Details                                               |
| ------------- | ------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------- | ----------------------------------------------------------------- |
| K01_Weiner    | New          | The topological and connectivity values of the general macrocyclic compound. All of these MolDs are calculated by the PyBioMed package.<br><br>The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`<br><br>The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Count with the PyBioMed package: `topology.CalculateWeiner()`.    |
| K02_Harary    | New          | The topological and connectivity values of the general macrocyclic compound. All of these MolDs are calculated by the PyBioMed package.<br><br>The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`<br><br>The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Count with the PyBioMed package: `topology.CalculateHarary()`.    |
| K03_Balaban   | New          | The topological and connectivity values of the general macrocyclic compound. All of these MolDs are calculated by the PyBioMed package.<br><br>The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`<br><br>The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Count with the PyBioMed package: `topology.CalculateBalaban()`.   |
| K04_BertzCT   | New          | The topological and connectivity values of the general macrocyclic compound. All of these MolDs are calculated by the PyBioMed package.<br><br>The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`<br><br>The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Count with the PyBioMed package: `topology.CalculateBertzCT()`.   |
| K05_Xu        | New          | The topological and connectivity values of the general macrocyclic compound. All of these MolDs are calculated by the PyBioMed package.<br><br>The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`<br><br>The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Count with the PyBioMed package: `topology.CalculateXuIndex()`.   |
| K06_Petitjean | New          | The topological and connectivity values of the general macrocyclic compound. All of these MolDs are calculated by the PyBioMed package.<br><br>The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`<br><br>The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Count with the PyBioMed package: `topology.CalculatePetitjean()`. |
| K07_Zagreb1   | New          | The topological and connectivity values of the general macrocyclic compound. All of these MolDs are calculated by the PyBioMed package.<br><br>The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`<br><br>The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Count with the PyBioMed package: `topology.CalculateZagreb1()`.   |
| K08_Zagreb2   | New          | The topological and connectivity values of the general macrocyclic compound. All of these MolDs are calculated by the PyBioMed package.<br><br>The molecular descriptions can be found in: `https://www.researchgate.net/publication/235919348_manual_for_chemopy`<br><br>The package is from: `https://github.com/gadsbyfly/PyBioMed` |                                   | Count with the PyBioMed package: `topology.CalculateZagreb2()`.   |

---


"""), unsafe_allow_html=True)



#st.info(
#    """
#    We introduce the **Macrocycle Onion** framework—a systematic approach that generates multiple sub-structure descriptors for macrocyclic compounds, enabling layer-by-layer structural analysis at varying molecular detail levels like peeling the onion.
#    """)
#
#if onion_path.exists():
#    st.image(str(onion_path))
#else:
#    st.error("Onion.png")
#
#st.markdown("""
#
#- `Macrocycle_Ring_SMILES` and `Macrocycle_Peripheral_SMILES`: Please check the definition of '**Ring**' and '**Peripheral**' on [Viarengo-Baker et al., 2021](https://pubs.rsc.org/en/content/articlelanding/2021/sc/d0sc05788f)
#- `Macrocycle_Ring_SMILES_Nonstripped`: Macrocycle ring and the first substitutional fragment attached to the ring, regardless if it is a peripheral atom (HA = 1) or substitution (HA >= 2)
#
#""")

#if scaffold_path.exists():
#    st.image(str(scaffold_path), use_column_width=True)
#else:
#    st.error("Missing scaffold.png")


st.markdown("---")
st.header("Key Development Tools")
st.markdown(_merge_markdown_tables("""
            
| Tools      | Version | Function|
| :---        |    :----   |          :--- |
| [RDKit](https://www.rdkit.org)      | 2023.3.2     | Molecular Descriptors Calculation   |
| [Streamlit](https://streamlit.io)  | 1.23.1      | Web App Framework   |
| [PyBioMed](https://pybiomed.readthedocs.io/en/latest/index.html)    | 1.0      | Molecular Descriptors Calculation   |
            """), unsafe_allow_html=True)
            

st.markdown("---")
st.header("Acknowledgements")
st.markdown("""
Qiushi Feng would like to thank [Saw Simeon](https://www.linkedin.com/in/sawsimeon/) for his contribution in this project.
And also thank [Chenglong Li](https://maxchenglong.github.io/) for his advice in the code refactoring in the early stage of this project.       
""")


def get_image_as_base64(image_path):
    import base64
    with open(image_path, "rb") as img_file:
        return base64.b64encode(img_file.read()).decode()

col1, col2, col3 = st.columns(3)

with col1:
    if medchem_path.exists():
        link_url = "https://www.cassmedchem.unito.it"  
        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(medchem_path))}" width="100%"></a>'
        st.markdown(html_code, unsafe_allow_html=True)
    else:
        st.error("Missing MedChemBeyond.png")

with col2:
    if mc4dd_path.exists():
        link_url = "http://www.mc4dd.com"
        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(mc4dd_path))}" width="100%"></a>'
        st.markdown(html_code, unsafe_allow_html=True)
    else:
        st.error("Missing mc4dd.jpg")
        
with col3:
    if dbmss_path.exists():
        link_url = "https://www.dmbhs.unito.it/do/home.pl"
        html_code = f'<a href="{link_url}" target="_blank"><img src="data:image/png;base64,{get_image_as_base64(str(dbmss_path))}" width="100%"></a>'
        st.markdown(html_code, unsafe_allow_html=True)
    else:
        st.error("Missing dbmss.png")

col4, col5 = st.columns([1, 3])

with col4:
    if eu_logo_path.exists():
        st.image(str(eu_logo_path), width=150)
    else:
        st.error("Missing eu-logo.jpg")

with col5:
    st.markdown("""
    <div style="display: flex; align-items: center; height: 100%;">
        <p style="margin: 0; padding: 10px; font-style: italic;">
            This project has received funding from the European Union´s HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
        </p>
    </div>
    """, unsafe_allow_html=True)