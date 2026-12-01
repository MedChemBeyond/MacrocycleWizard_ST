<p align="center">
  <img src="figures/logo.png" alt="Macrocycle Wizard Logo" width="420">
</p>

# Macrocycle Wizard Web Server 🧙 (`MacrocycleWizard_ST`)

Author: Qiushi Feng (冯秋实), [MedChem Beyond Lab](https://www.cassmedchem.unito.it), University of Turin (UniTo), Italy 🇮🇹.

## Overview

**Macrocycle Wizard Web Server** is the free, open-source Streamlit web application for **Macrocycle Wizard** — a cheminformatics toolkit dedicated to macrocyclic compounds (MCs). It provides a no-code graphical interface for:

- **🧮 MolD Calculator**: Calculate up to **151 2D molecular descriptors** organized into 3 categories (Basic, Macrocycle-Specific, and General) and 11 groups (A–K).
- **🧅 Macrocycle Onion**: Hierarchically decompose macrocyclic compounds into structural layers (Ring, Peripheral, Substituent, and Alpha Layers in both SMILES and SMARTS formats) for scaffold analysis and analogue retrieval.
- **🎨 Figure Creator**: Batch-generate publication-quality PNG or SVG 2D depictions (with optional macrocycle ring highlighting) and visualize single-molecule Macrocycle Onion layers interactively.

🌐 **Online Web Server**: [https://mcwizard.streamlit.app](https://mcwizard.streamlit.app)  
📦 **Python Package (for large-scale / automated pipelines)**: [MedChemBeyond/MacrocycleWizard](https://github.com/MedChemBeyond/MacrocycleWizard)

## Interface Overview

![Macrocycle Wizard Web Server Interface](figures/Webserver_Interface.png)

## Molecular Descriptors & Macrocycle Onion

Macrocycle Wizard computes **151 2D MolDs** (8 Basic, 62 Macrocycle-Specific, and 81 General):

![Molecular descriptor classification exemplified by enlicitide](figures/MolD_classification.png)

The **Macrocycle Onion Analyzer** decomposes each macrocycle into five standardized structural layers:

![Macrocycle Onion layer classification using telithromycin](figures/Macrocycle_Onion.png)

## Running Locally

### Option 1: Python Environment

```bash
git clone https://github.com/MedChemBeyond/MacrocycleWizard_ST.git
cd MacrocycleWizard_ST

python -m venv mcw_st_env
source mcw_st_env/bin/activate  # On Windows: mcw_st_env\Scripts\activate

pip install -r requirements.txt
streamlit run 🏠Home.py
```

### Option 2: Docker

```bash
docker build -t macrocycle-wizard-st .
docker run -p 8501:8501 macrocycle-wizard-st
```

Then open `http://localhost:8501` in your browser.

## Input Format

Upload a CSV file containing at least two columns: `ID` and `SMILES`. All molecules should be macrocycles (largest ring size ≥ 12 heavy atoms). Sample CSV files (`Test_small.csv`, `Test2.csv`, `Test3.csv`) are included in this repository.

## Contact

For questions or feedback, please contact:
- **Qiushi Feng**: qiushi.feng@unito.it
- **Giuseppe Ermondi**: giuseppe.ermondi@unito.it
- **Giulia Caron**: giulia.caron@unito.it

## Acknowledgement

🇪🇺 This project has received funding from the European Union's HORIZON-MSCA-2023-DN-01 under Grant Agreement 101168916.
