# PlasmidSketcher — Streamlit Web Interface

## Run on Windows
1. Install Python 3.10 or newer.
2. Open PowerShell in this folder.
3. Run:
   `py -m pip install -r requirements.txt`
4. Run:
   `py -m streamlit run app.py`
5. Streamlit opens the app in your browser (usually http://localhost:8501).

## Features
- DNA input and FASTA upload
- DNA validation and sequence statistics
- Restriction analysis (20 enzymes)
- GC sliding-window analysis
- ORF analysis (six reading frames)
- Circular virtual digest
- Feature annotation
- Circular and linear SVG maps
- SQLite project saving/loading
- PDF and Excel report downloads

The Streamlit app reuses the original project's restriction, GC-window, digest, ORF, SQLite, PDF and Excel modules. The original Tkinter desktop application remains separate and unchanged.

## Online deployment
Push this folder to a GitHub repository and deploy `app.py` using Streamlit Community Cloud. Keep `requirements.txt` in the repository root.
