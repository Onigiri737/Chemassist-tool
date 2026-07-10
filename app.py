"""
ChemAssist — Streamlit Edition
A web toolkit for early drug discovery: PubChem lookup, RDKit descriptors,
Lipinski Rule of Five, structure rendering, and CSV export.
"""

import io
from datetime import datetime

import pandas as pd
import pubchempy as pcp
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Descriptors, Draw

# ----------------------------- Backend functions -----------------------------
# (Same logic as your notebook — unchanged, just no more print() and display())

def get_pubchem_data(identifier: str, search_type: str = "name"):
    """Fetches compound data from PubChem using name or SMILES."""
    try:
        compounds = pcp.get_compounds(identifier, search_type)
        if not compounds:
            return None
        c = compounds[0]
        syns = pcp.get_synonyms(c.cid)[0].get("Synonym", []) if c.cid else []
        return {
            "Compound Name": identifier if search_type == "name" else "Unknown",
            "IUPAC Name": c.iupac_name,
            "Molecular Formula": c.molecular_formula,
            "Molecular Weight": c.molecular_weight,
            "PubChem CID": c.cid,
            "SMILES": c.canonical_smiles,
            "Isomeric SMILES": c.isomeric_smiles,
            "InChI": c.inchi,
            "InChIKey": c.inchikey,
            "XLogP": c.xlogp,
            "Synonyms": ", ".join(syns[:10]),
        }
    except Exception as e:
        st.error(f"⚠️ PubChem Error: {e}")
        return None


def calculate_descriptors(smiles: str):
    """Calculates detailed RDKit molecular descriptors."""
    mol = Chem.MolFromSmiles(smiles)
    if not mol:
        return None, None
    stats = {
        "MolWt": round(Descriptors.MolWt(mol), 2),
        "ExactMolWt": round(Descriptors.ExactMolWt(mol), 4),
        "LogP": round(Descriptors.MolLogP(mol), 2),
        "TPSA": round(Descriptors.TPSA(mol), 2),
        "HeavyAtoms": mol.GetNumHeavyAtoms(),
        "RingCount": Descriptors.RingCount(mol),
        "RotatableBonds": Descriptors.NumRotatableBonds(mol),
        "FractionCSP3": round(Descriptors.FractionCSP3(mol), 2),
        "H-Bond Donors": Descriptors.NumHDonors(mol),
        "H-Bond Acceptors": Descriptors.NumHAcceptors(mol),
        "FormalCharge": Chem.GetFormalCharge(mol),
        "AromaticRings": Descriptors.NumAromaticRings(mol),
        "AliphaticRings": Descriptors.NumAliphaticRings(mol),
        "SaturatedRings": Descriptors.NumSaturatedRings(mol),
        "HeteroAtoms": Descriptors.NumHeteroatoms(mol),
        "ValenceElectrons": Descriptors.NumValenceElectrons(mol),
        "MolarRefractivity": round(Descriptors.MolMR(mol), 2),
        "AtomCount": mol.GetNumAtoms(),
        "BondCount": mol.GetNumBonds(),
    }
    return stats, mol


def check_lipinski(data: dict):
    """Evaluates Lipinski's Rule of Five."""
    rules = {
        "MW <= 500": data["MolWt"] <= 500,
        "LogP <= 5": data["LogP"] <= 5,
        "HBD <= 5": data["H-Bond Donors"] <= 5,
        "HBA <= 10": data["H-Bond Acceptors"] <= 10,
    }
    violations = list(rules.values()).count(False)
    status = "Drug-like" if violations <= 1 else "Not Drug-like"
    return rules, violations, status


# --------------------------------- UI layer ----------------------------------

st.set_page_config(page_title="ChemAssist", page_icon="🧪", layout="centered")

st.title("🧪 ChemAssist")
st.caption("A Python toolkit for early drug discovery — PubChem lookup, RDKit descriptors, Lipinski screening.")

with st.form("query_form"):
    col1, col2 = st.columns([1, 2])
    with col1:
        search_mode = st.radio("Search by", ["Name", "SMILES"], horizontal=False)
    with col2:
        query = st.text_input("Compound query", value="Paracetamol")
    submitted = st.form_submit_button("🚀 Analyze", use_container_width=True)

if submitted:
    if not query.strip():
        st.warning("Enter a compound name or SMILES string first.")
        st.stop()

    st.write(f"**Report generated:** {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

    with st.spinner("Querying PubChem..."):
        pubchem_info = get_pubchem_data(query, search_mode.lower())

    if not pubchem_info:
        st.error(f"❌ Could not find compound '{query}' in PubChem.")
        st.stop()

    smiles = pubchem_info["SMILES"]
    desc_data, mol_obj = calculate_descriptors(smiles)

    if not desc_data:
        st.error("❌ RDKit could not parse the SMILES string.")
        st.stop()

    # --- PART 2: PubChem Explorer ---
    st.subheader("🔹 PubChem Explorer")
    st.json(pubchem_info)

    # --- PART 3: Molecular Descriptors ---
    st.subheader("🔹 Molecular Descriptors")
    df_desc = pd.DataFrame([desc_data])
    st.dataframe(df_desc, use_container_width=True)

    # --- PART 4: Lipinski Rule of Five ---
    st.subheader("🔹 Lipinski Rule of Five")
    rules, violations, status = check_lipinski(desc_data)
    for r, passed in rules.items():
        st.write(f"{'✅' if passed else '❌'} {r}")
    st.write(f"**Total Violations:** {violations}")
    if status == "Drug-like":
        st.success(f"Result: {status} (Allowed: max 1 violation)")
    else:
        st.error(f"Result: {status} (Allowed: max 1 violation)")

    # --- PART 5: Molecular Structure ---
    st.subheader("🔹 Molecular Structure")
    img = Draw.MolToImage(mol_obj, size=(400, 400))
    st.image(img, caption=query)

    # --- Export ---
    combined_results = {**pubchem_info, **desc_data, "Lipinski Status": status, "Violations": violations}
    df_final = pd.DataFrame([combined_results])
    csv_buffer = io.StringIO()
    df_final.to_csv(csv_buffer, index=False)

    st.download_button(
        label="⬇️ Download analysis as CSV",
        data=csv_buffer.getvalue(),
        file_name=f"{query}_analysis.csv",
        mime="text/csv",
    )
