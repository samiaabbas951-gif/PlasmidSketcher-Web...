
import html
import io
import os
import tempfile
from pathlib import Path

import streamlit as st

from core.restriction import analyze_restriction, ENZYMES
from core.gc_analysis import gc_percentage, sliding_window_gc
from core.digest import digest_with_enzymes
from core.orf import find_orfs
from database.db_manager import save_project, list_projects, load_project
from exports.pdf_export import export_to_pdf
from exports.excel_export import export_to_excel

st.set_page_config(page_title="PlasmidSketcher", page_icon="🧬", layout="wide")

# Demo login (fixed credentials for academic presentation; not secure authentication)
DEMO_USERNAME = "student"
DEMO_PASSWORD = "Plasmid@2026"

if "logged_in" not in st.session_state:
    st.session_state.logged_in = False

if not st.session_state.logged_in:
    st.title("🧬 PlasmidSketcher")
    st.subheader("Login")
    with st.form("demo_login_form"):
        login_username = st.text_input("Username")
        login_password = st.text_input("Password", type="password")
        login_submitted = st.form_submit_button("Login", type="primary")
    if login_submitted:
        if login_username.strip() == DEMO_USERNAME and login_password == DEMO_PASSWORD:
            st.session_state.logged_in = True
            st.session_state.login_username = login_username.strip()
            st.rerun()
        elif login_username.strip() != DEMO_USERNAME:
            st.error("Incorrect username. Please enter the correct username.")
        else:
            st.error("Incorrect password. Please type the correct password.")
    st.stop()

st.markdown("""
<style>
.main {background: #f7f9fc;}
.block-container {padding-top: 1.6rem; max-width: 1200px;}
.hero {padding: 1.35rem 1.6rem; border-radius: 16px; background: linear-gradient(120deg,#123b5d,#176b75); color:white; margin-bottom:1rem;}
.hero h1 {color:white; margin:0; font-size:2.2rem;}
.hero p {color:#e4f1f4; margin:.35rem 0 0 0;}
div[data-testid="stMetric"] {background:white; border:1px solid #e5eaf0; padding:12px; border-radius:12px;}
</style>
<div class="hero">
<h1>🧬 PlasmidSketcher</h1>
<p>DNA Sequence Analysis &amp; Plasmid Annotation Platform</p>
</div>
""", unsafe_allow_html=True)

def clean_dna(raw):
    seq = "".join(raw.split()).upper()
    if not seq:
        raise ValueError("Please enter a DNA sequence.")
    invalid = sorted(set(seq) - set("ATGCN"))
    if invalid:
        raise ValueError("Invalid character(s): " + ", ".join(invalid))
    if len(seq) > 20000:
        raise ValueError("Sequence cannot exceed 20,000 bp.")
    return seq

if "features" not in st.session_state:
    st.session_state.features = []
if "last_sequence" not in st.session_state:
    st.session_state.last_sequence = ""

with st.sidebar:
    st.title("Navigation")
    st.caption("Logged in as: " + st.session_state.get("login_username", "User"))
    if st.button("Logout"):
        st.session_state.logged_in = False
        st.session_state.pop("login_username", None)
        st.rerun()
    page = st.radio("Open section", [
        "Dashboard", "Sequence Analysis", "Restriction Analysis",
        "GC Window Analysis", "ORF Analysis", "Virtual Digest",
        "Feature Annotation", "Plasmid Visualization", "Project & Export"
    ])
    st.divider()
    st.caption("Maximum sequence length: 20,000 bp")
    st.caption("Accepted bases: A, T, G, C, N")

st.subheader("DNA sequence input")
uploaded = st.file_uploader("Upload FASTA file (optional)", type=["fasta", "fa", "txt"])
default_seq = st.session_state.get("sequence_input", "")
if uploaded is not None:
    try:
        text = uploaded.getvalue().decode("utf-8")
        default_seq = "".join(line.strip() for line in text.splitlines() if not line.strip().startswith(">"))
    except UnicodeDecodeError:
        st.error("Could not read this file as UTF-8 text.")
sequence_text = st.text_area("Paste DNA sequence", value=default_seq, height=115,
                             placeholder="Example: ATGCGTACGTAGCTAGCTAG...")
col_a, col_b = st.columns([1, 5])
with col_a:
    validate_clicked = st.button("Validate & Use", type="primary", use_container_width=True)
with col_b:
    st.caption("Paste a raw DNA sequence or upload a FASTA file, then click Validate & Use.")

if validate_clicked:
    try:
        seq = clean_dna(sequence_text)
        if seq != st.session_state.last_sequence:
            st.session_state.features = []
        st.session_state.sequence_input = seq
        st.session_state.last_sequence = seq
        st.success(f"Valid DNA sequence loaded successfully: {len(seq):,} bp")
    except ValueError as exc:
        st.error(str(exc))

seq = st.session_state.get("last_sequence", "")
if not seq:
    st.info("Enter or upload a DNA sequence, then click **Validate & Use** to enable analysis.")
    if page == "Dashboard":
        st.markdown("### Platform modules")
        cards = st.columns(3)
        for c, name, desc in zip(cards, ["Sequence Analysis","Restriction & Digest","Annotation & Maps"],
                                 ["Length, GC%, AT% and molecular weight","20 restriction enzymes, virtual digest and ORFs","Add features and view circular/linear maps"]):
            with c:
                st.markdown(f"**{name}**")
                st.write(desc)
    st.stop()

def stats(sequence):
    n = len(sequence)
    gc = (sequence.count("G") + sequence.count("C")) * 100 / n
    at = (sequence.count("A") + sequence.count("T")) * 100 / n
    weights = {"A":313.2, "T":304.2, "G":329.2, "C":289.2}
    mw = sum(weights.get(b, 0) for b in sequence)
    return n, gc, at, mw

n, gc, at, mw = stats(seq)

if page == "Dashboard":
    st.subheader("Analysis dashboard")
    m1,m2,m3,m4 = st.columns(4)
    m1.metric("Sequence length", f"{n:,} bp")
    m2.metric("GC content", f"{gc:.2f}%")
    m3.metric("AT content", f"{at:.2f}%")
    m4.metric("Molecular weight", f"{mw:,.2f} Da")
    st.markdown("### Available analysis tools")
    c1,c2,c3 = st.columns(3)
    c1.info("**Sequence Analysis**\n\nDNA validation and sequence statistics.")
    c2.info("**Restriction Analysis**\n\nSearches 20 restriction enzyme recognition sites.")
    c3.info("**GC Window Analysis**\n\nCompares GC percentage across sequence windows.")
    c1,c2,c3 = st.columns(3)
    c1.info("**ORF Analysis**\n\nFinds open reading frames in six frames.")
    c2.info("**Virtual Digest**\n\nEstimates circular DNA fragment sizes.")
    c3.info("**Feature & Visualization**\n\nAnnotate regions and view plasmid maps.")

elif page == "Sequence Analysis":
    st.subheader("Sequence Analysis")
    a,b,c,d = st.columns(4)
    a.metric("Length", f"{n:,} bp")
    b.metric("GC content", f"{gc:.2f}%")
    c.metric("AT content", f"{at:.2f}%")
    d.metric("Molecular weight", f"{mw:,.2f} Da")
    st.write("**Validated sequence**")
    st.code(seq[:1200] + ("..." if len(seq)>1200 else ""), language=None)
    st.caption("Only A, T, G, C and N are accepted. Maximum length is 20,000 bp.")

elif page == "Restriction Analysis":
    st.subheader("Restriction Enzyme Analysis")
    selected = st.multiselect("Select enzymes (leave empty to analyze all 20)", list(ENZYMES.keys()))
    results = analyze_restriction(seq, selected if selected else None)
    st.dataframe([{"Enzyme":r["enzyme"],"Recognition site":r["recognition_site"],
                   "Positions (1-based)":", ".join(map(str,r["positions"])) or "None",
                   "Cuts":r["cuts"],"Classification":r["type"]} for r in results],
                 use_container_width=True, hide_index=True)
    st.metric("Enzymes analyzed", len(results))

elif page == "GC Window Analysis":
    st.subheader("GC Sliding-Window Analysis")
    c1,c2 = st.columns(2)
    with c1: window = st.number_input("Window size (bp)", min_value=1, max_value=n, value=min(50,n), step=1)
    with c2: step = st.number_input("Step size (bp)", min_value=1, max_value=max(1,n), value=1, step=1)
    if st.button("Run GC window analysis", type="primary"):
        try:
            rows = sliding_window_gc(seq, int(window), int(step))
            st.metric("Windows analyzed", len(rows))
            st.dataframe(rows, use_container_width=True, hide_index=True)
            if rows:
                st.line_chart({"GC %":[r["gc_percent"] for r in rows]})
        except ValueError as exc:
            st.error(str(exc))

elif page == "ORF Analysis":
    st.subheader("Open Reading Frame (ORF) Analysis")
    orfs = find_orfs(seq)
    st.metric("ORFs found", len(orfs))
    if orfs:
        st.dataframe(orfs, use_container_width=True, hide_index=True)
    else:
        st.info("No ORFs found in this sequence.")

elif page == "Virtual Digest":
    st.subheader("Virtual Restriction Digest")
    enzyme_results = analyze_restriction(seq)
    digest = digest_with_enzymes(seq, enzyme_results)
    a,b = st.columns(2)
    a.metric("Unique cut positions", digest["number_of_cuts"])
    b.metric("DNA fragments", len(digest["fragments"]))
    st.write("**Cut positions (1-based):**", digest["cut_positions"] or "No cuts found")
    st.dataframe(digest["fragments"], use_container_width=True, hide_index=True)

elif page == "Feature Annotation":
    st.subheader("Feature Annotation Manager")
    with st.form("add_feature_form", clear_on_submit=True):
        a,b,c = st.columns(3)
        name = a.text_input("Feature name")
        start = b.number_input("Start position", min_value=1, max_value=n, value=1)
        end = c.number_input("End position", min_value=1, max_value=n, value=min(n, max(1, min(10,n))))
        typ = st.selectbox("Feature type", ["Gene","Promoter","Origin","Marker","Other"])
        color = st.selectbox("Color", ["blue","green","red","orange","purple"])
        strand = st.selectbox("Strand", ["forward","reverse"])
        submitted = st.form_submit_button("Add feature")
    if submitted:
        if not name.strip():
            st.error("Enter a feature name.")
        elif int(start) >= int(end):
            st.error("Start position must be smaller than end position.")
        elif any(not (int(end)<f["start"] or int(start)>f["end"]) for f in st.session_state.features):
            st.error("This feature overlaps an existing feature.")
        else:
            st.session_state.features.append({"name":name.strip(),"start":int(start),"end":int(end),
                                               "feature_type":typ,"color":color,"strand":strand})
            st.success(f"Feature {name.strip()} added.")
    if st.session_state.features:
        st.dataframe(st.session_state.features, use_container_width=True, hide_index=True)
        names = [f["name"] for f in st.session_state.features]
        to_delete = st.selectbox("Select feature to delete", ["-- Select --"]+names)
        if st.button("Delete selected feature"):
            if to_delete != "-- Select --":
                st.session_state.features = [f for f in st.session_state.features if f["name"] != to_delete]
                st.rerun()
    else:
        st.info("No features added yet. Add a feature using positions within the DNA length.")

elif page == "Plasmid Visualization":
    st.subheader("Plasmid Visualization")
    if not st.session_state.features:
        st.info("Add features in the Feature Annotation section to display annotations on the maps.")
    safe_features = st.session_state.features
    colors = {"blue":"#2471A3","green":"#27AE60","red":"#C0392B","orange":"#E67E22","purple":"#8E44AD"}
    # SVG circular map
    cx=cy=220; radius=135
    svg=[f'<svg viewBox="0 0 440 440" width="100%" role="img" aria-label="Circular plasmid map">',
         f'<circle cx="{cx}" cy="{cy}" r="{radius}" fill="none" stroke="#2471A3" stroke-width="7"/>',
         f'<text x="{cx}" y="{cy-8}" text-anchor="middle" font-size="20" fill="currentColor">Plasmid DNA</text>',
         f'<text x="{cx}" y="{cy+18}" text-anchor="middle" font-size="15" fill="currentColor">{n} bp</text>']
    import math
    for i,f in enumerate(safe_features):
        angle=math.radians(90-((f["start"]+f["end"])/2)/n*360)
        x1=cx+radius*math.cos(angle); y1=cy-radius*math.sin(angle)
        x2=cx+(radius+35)*math.cos(angle); y2=cy-(radius+35)*math.sin(angle)
        col=colors.get(f.get("color","blue"),"#2471A3")
        svg.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{col}" stroke-width="2"/>')
        svg.append(f'<text x="{x2:.1f}" y="{y2:.1f}" font-size="11" text-anchor="middle" fill="{col}">{html.escape(f["name"])}</text>')
    svg.append("</svg>")
    st.markdown("**Circular map**")
    st.markdown("".join(svg), unsafe_allow_html=True)
    st.markdown("**Linear map**")
    width=900; left=40; right=860; y=55; line=[f'<svg viewBox="0 0 {width} 130" width="100%" role="img" aria-label="Linear plasmid map">',
        f'<line x1="{left}" y1="{y}" x2="{right}" y2="{y}" stroke="#2471A3" stroke-width="5"/>',
        f'<text x="{left}" y="90" font-size="12" fill="currentColor">1 bp</text>',
        f'<text x="{right}" y="90" text-anchor="end" font-size="12" fill="currentColor">{n} bp</text>']
    for f in safe_features:
        x1=left+(f["start"]-1)/n*(right-left); x2=left+f["end"]/n*(right-left)
        col=colors.get(f.get("color","blue"),"#2471A3")
        line.append(f'<line x1="{x1:.1f}" y1="{y-12}" x2="{x2:.1f}" y2="{y-12}" stroke="{col}" stroke-width="8"/>')
        line.append(f'<text x="{(x1+x2)/2:.1f}" y="28" text-anchor="middle" font-size="12" fill="{col}">{html.escape(f["name"])}</text>')
    line.append("</svg>")
    st.markdown("".join(line), unsafe_allow_html=True)

elif page == "Project & Export":
    st.subheader("Save Project & Export Reports")
    project_name = st.text_input("Project name", value="My Plasmid Project")
    st.write(f"Current sequence: **{n:,} bp** | Features: **{len(st.session_state.features)}**")
    if st.button("Save project to database", type="primary"):
        try:
            pid = save_project(project_name.strip() or "Unnamed Project", seq, st.session_state.features)
            st.success(f"Project saved successfully. Project ID: {pid}")
        except Exception as exc:
            st.error(f"Could not save project: {exc}")
    st.markdown("### Export current project")
    project = {"id":"Current","name":project_name,"sequence":seq,"features":st.session_state.features}
    with tempfile.TemporaryDirectory() as tmp:
        pdf_path = os.path.join(tmp,"PlasmidSketcher_Report.pdf")
        xlsx_path = os.path.join(tmp,"PlasmidSketcher_Report.xlsx")
        try:
            export_to_pdf(project,pdf_path)
            with open(pdf_path,"rb") as f:
                st.download_button("Download PDF report",f.read(),file_name="PlasmidSketcher_Report.pdf",mime="application/pdf")
        except Exception as exc:
            st.warning(f"PDF export unavailable: {exc}")
        try:
            export_to_excel(project,xlsx_path)
            with open(xlsx_path,"rb") as f:
                st.download_button("Download Excel report",f.read(),file_name="PlasmidSketcher_Report.xlsx",mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
        except Exception as exc:
            st.warning(f"Excel export unavailable: {exc}")
    st.markdown("### Saved projects")
    try:
        saved = list_projects()
        if saved:
            st.dataframe(saved,use_container_width=True,hide_index=True)
            ids = [p["id"] for p in saved]
            chosen = st.selectbox("Choose a saved project ID",ids)
            if st.button("Load selected project"):
                loaded=load_project(chosen)
                if loaded:
                    st.session_state.sequence_input=loaded["sequence"]
                    st.session_state.last_sequence=loaded["sequence"]
                    st.session_state.features=loaded["features"]
                    st.success("Project loaded. The sequence is now active.")
                    st.rerun()
        else:
            st.caption("No saved projects yet.")
    except Exception as exc:
        st.warning(f"Could not read saved projects: {exc}")

st.divider()
st.caption("PlasmidSketcher | Academic demonstration software | Local browser application")
