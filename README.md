🧪 ChemAssist

ChemAssist is a Streamlit-based cheminformatics application designed to simplify early-stage drug discovery. It integrates PubChem and RDKit to provide compound information retrieval, molecular descriptor calculation, drug-likeness evaluation using Lipinski's Rule of Five, and 2D molecular visualization through an intuitive web interface.

## Features

- Search compounds by name or SMILES
- Retrieve molecular data from PubChem
- Calculate key molecular descriptors using RDKit
- Evaluate drug-likeness with Lipinski's Rule of Five
- Visualize 2D molecular structures
- Export analysis results as CSV

## Tech Stack

- Python
- Streamlit
- RDKit
- PubChemPy
- Pandas

## Installation

```bash
git clone https://github.com/murtazavandeliwala/ChemAssist.git
cd ChemAssist
pip install -r requirements.txt
streamlit run app.py
```

## Future Improvements

- ADMET prediction
- PAINS filter
- Molecular similarity search
- 3D visualization
- AI-assisted compound interpretation

## License

MIT License
