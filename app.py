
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
        "Sequence Analysis", "Restriction Analysis",
        "GC Window Analysis", "ORF Analysis", "Virtual Digest",
        "Feature Annotation", "Plasmid Visualization", "Project & Export"
    ])
    st.divider()
    st.caption("Maximum sequence length: 20,000 bp")
    st.caption("Accepted bases: A, T, G, C, N")

st.subheader("DNA sequence input")
st.caption("Maximum sequence length: 20,000 bp.")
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
    st.info("Enter or upload a DNA sequence above, then click **Validate & Use** to enable the analysis modules.")
    st.stop()

def stats(sequence):
    n = len(sequence)
    gc = (sequence.count("G") + sequence.count("C")) * 100 / n
    at = (sequence.count("A") + sequence.count("T")) * 100 / n
    weights = {"A":313.2, "T":304.2, "G":329.2, "C":289.2}
    mw = sum(weights.get(b, 0) for b in sequence)
    return n, gc, at, mw

n, gc, at, mw = stats(seq)

if page == "Sequence Analysis":
    st.subheader("Sequence Analysis")
    a,b,c,d = st.columns(4)
    a.metric("Length", f"{n:,} bp")
    b.metric("GC content", f"{gc:.2f}%")
    c.metric("AT content", f"{at:.2f}%")
    d.metric("Molecular weight", f"{mw:,.2f} Da")
    st.write("**Validated sequence**")
    st.code(seq[:1200] + ("..." if len(seq)>1200 else ""), language=None)
    st.caption("Only A, T, G, C and N are accepted. Maximum length is 20,000 bp.")
    st.markdown("**Sequence composition**")
    st.bar_chart({"Percentage": {"GC": gc, "AT": at}})

elif page == "Restriction Analysis":
    st.subheader("Restriction Enzyme Analysis")
    st.write("A restriction enzyme recognizes a specific short DNA sequence (recognition site). The software searches the input DNA for exact matches and reports their positions.")
    with st.expander("Choose restriction enzymes", expanded=True):
        selected = []
        enzyme_names = list(ENZYMES.keys())
        enzyme_cols = st.columns(4)
        for i, enzyme_name in enumerate(enzyme_names):
            with enzyme_cols[i % 4]:
                if st.checkbox(enzyme_name, key="enzyme_" + enzyme_name):
                    selected.append(enzyme_name)
    if not selected:
        st.info("Select at least one enzyme to run the analysis.")
    else:
        results = analyze_restriction(seq, selected)
        st.dataframe([{"Enzyme":r["enzyme"],"Recognition site":r["recognition_site"],
                       "Positions (1-based)":", ".join(map(str,r["positions"])) or "None",
                       "Cuts":r["cuts"],"Classification":r["type"]} for r in results],
                     use_container_width=True, hide_index=True)
        st.metric("Enzymes analyzed", len(results))
        st.markdown("**Restriction-site count graph**")
        st.bar_chart({r["enzyme"]: r["cuts"] for r in results})
        st.caption("The graph compares how many recognition sites were found for each selected enzyme.")

elif page == "GC Window Analysis":
    st.subheader("GC Sliding-Window Analysis")
    st.write("This tool moves a smaller section of DNA across the full sequence and calculates GC% in each section.")
    st.info("Formula: GC% = ((number of G + number of C) / window length) × 100.")
    st.caption("Window length = number of bases included in each calculation. Step size = number of bases the window moves forward each time.")
    c1,c2 = st.columns(2)
    with c1:
        window = st.number_input("Window length (bp)", min_value=1, max_value=n, value=min(50,n), step=1,
                                 help="For example, 50 means calculate GC% for each 50-base section.")
    with c2:
        step = st.number_input("Movement step (bp)", min_value=1, max_value=n, value=1, step=1,
                               help="For example, 1 means move forward by one base for the next window.")
    if st.button("Run GC window analysis", type="primary"):
        try:
            rows = sliding_window_gc(seq, int(window), int(step))
            st.metric("Windows analyzed", len(rows))
            st.dataframe(rows, use_container_width=True, hide_index=True)
            if rows:
                st.markdown("**GC percentage across DNA positions**")
                st.line_chart({"GC %": {str(r["start"]): r["gc_percent"] for r in rows}})
                st.caption("Each point represents the GC percentage in one window, plotted at its start position.")
        except ValueError as exc:
            st.error(str(exc))

elif page == "ORF Analysis":
    st.subheader("Open Reading Frame (ORF) Analysis")
    st.write("The software searches all six reading frames for a start codon (ATG) followed by an in-frame stop codon (TAA, TAG or TGA).")
    orfs = find_orfs(seq)
    st.metric("ORFs found", len(orfs))
    if orfs:
        st.dataframe(orfs, use_container_width=True, hide_index=True)
        st.markdown("**ORF length graph**")
        st.bar_chart({f"ORF {i+1} ({o['strand']}{o['frame']})": o["length_bp"] for i,o in enumerate(orfs)})
        st.caption("Bar height shows the length in base pairs of each detected ORF.")
    else:
        st.info("No ORFs found in this sequence.")

elif page == "Virtual Digest":
    st.subheader("Virtual Restriction Digest")
    st.write("This tool predicts DNA fragment sizes for a circular plasmid using the recognition sites found in the sequence.")
    enzyme_results = analyze_restriction(seq)
    digest = digest_with_enzymes(seq, enzyme_results)
    site_rows = []
    for result in enzyme_results:
        for pos in result["positions"]:
            site_rows.append({
                "Enzyme": result["enzyme"],
                "Recognition sequence": result["recognition_site"],
                "Site start position (1-based bp)": pos,
                "Matched sequence": seq[pos-1:pos-1+len(result["recognition_site"])]
            })
    st.markdown("#### Recognition sites found in your sequence")
    if site_rows:
        st.dataframe(site_rows, use_container_width=True, hide_index=True)
    else:
        st.info("No recognition sites were found for the 20 listed enzymes.")
    st.caption("The position is the first base of the matching recognition sequence. The current enzyme data does not store the exact cleavage offset, so this table does not claim an exact chemical cut coordinate.")
    a,b = st.columns(2)
    a.metric("Unique recognition-site start positions", digest["number_of_cuts"])
    b.metric("Predicted DNA fragments", len(digest["fragments"]))
    st.markdown("#### Predicted fragment intervals")
    fragment_rows = []
    for r in digest["fragments"]:
        fragment_rows.append({
            "Fragment": r["fragment"],
            "Start reference position": r["start_cut"] if r["start_cut"] is not None else "Whole plasmid",
            "Next reference position": r["end_cut"] if r["end_cut"] is not None else "Whole plasmid",
            "Predicted size (bp)": r["size_bp"]
        })
    st.dataframe(fragment_rows, use_container_width=True, hide_index=True)
    st.caption("For circular DNA, the final interval wraps from the last listed reference position back to the first. Sizes are calculated from the sorted unique recognition-site start positions.")
    st.markdown("#### Fragment-size graph")
    st.bar_chart({f"Fragment {r['fragment']}": r["size_bp"] for r in digest["fragments"]})

elif page == "Feature Annotation":
    st.subheader("Feature Annotation Manager")
    with st.form("add_feature_form", clear_on_submit=True):
        a,b,c = st.columns(3)
        name_choice = a.selectbox("Feature name", ["GFP", "AmpR", "ori", "Promoter", "CDS", "Gene", "Terminator", "Primer binding site", "Restriction site", "Custom name"])
        name = a.text_input("Custom feature name") if name_choice == "Custom name" else name_choice
        start = b.number_input("Start position", min_value=1, max_value=n, value=1)
        end = c.number_input("End position", min_value=1, max_value=n, value=min(n, max(1, min(10,n))))
        feature_options = ["Gene", "Promoter", "Origin of replication", "Antibiotic resistance marker",
                           "Restriction site", "Protein/DNA binding site", "Primer binding site", "Terminator", "Other"]
        typ = st.selectbox("Feature type (choose from list)", feature_options,
                           help="Choose the biological feature you want to mark on the plasmid.")
        color_map = {"Gene":"blue", "Promoter":"green", "Origin of replication":"orange",
                     "Antibiotic resistance marker":"red", "Restriction site":"purple",
                     "Protein/DNA binding site":"orange", "Primer binding site":"green",
                     "Terminator":"purple", "Other":"blue"}
        color = color_map[typ]
        strand = st.selectbox("Strand", ["forward","reverse"])
        description = st.text_input("Feature description (optional)", placeholder="Example: Green fluorescent protein coding region")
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
                                               "feature_type":typ,"color":color,"strand":strand,"description":description.strip()})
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
    st.write("Annotated features are shown at their sequence positions. Select a feature marker on the map or use the details selector below.")
    features = st.session_state.features
    if not features:
        st.info("No features are annotated yet. Open Feature Annotation, add GFP, AmpR, ori, Promoter or another feature, then return to this page.")
    else:
        import math
        import plotly.graph_objects as go
        palette = {"blue":"#2471A3","green":"#27AE60","red":"#C0392B",
                   "orange":"#E67E22","purple":"#8E44AD"}
        names = [f["name"] for f in features]
        st.markdown("#### Circular plasmid map")
        circular = go.Figure()
        circular.add_trace(go.Scatter(x=[0], y=[0], mode="text",
                                      text=[f"{n:,} bp"], textfont=dict(size=18),
                                      showlegend=False, hoverinfo="skip"))
        for f in features:
            midpoint = (f["start"] + f["end"]) / 2
            angle = 2 * math.pi * midpoint / n
            x = 10 * math.cos(angle)
            y = 10 * math.sin(angle)
            color = palette.get(f.get("color","blue"), "#2471A3")
            circular.add_trace(go.Scatter(
                x=[x], y=[y], mode="markers+text",
                marker=dict(size=19, color=color, line=dict(color="white", width=1)),
                text=[f["name"]], textposition="top center",
                customdata=[[f["name"], f["feature_type"], f["start"], f["end"],
                             f["end"]-f["start"]+1, f["strand"], f.get("description","")]],
                hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<br>Start: %{customdata[2]} bp<br>End: %{customdata[3]} bp<br>Length: %{customdata[4]} bp<br>Strand: %{customdata[5]}<extra>Feature</extra>",
                showlegend=False
            ))
        circular.update_layout(height=520, xaxis=dict(visible=False, scaleanchor="y", range=[-15,15]),
                               yaxis=dict(visible=False, range=[-15,15]),
                               margin=dict(l=20,r=20,t=20,b=20))
        circular_event = st.plotly_chart(circular, use_container_width=True, on_select="rerun",
                                           selection_mode="points", key="circular_feature_plot")
        clicked_feature_name = None
        try:
            selected_points = circular_event.selection.points
            if selected_points:
                clicked_feature_name = selected_points[0].get("customdata", [None])[0]
        except (AttributeError, IndexError, TypeError):
            pass
        st.markdown("#### Linear DNA map")
        linear = go.Figure()
        linear.add_shape(type="line", x0=1, x1=n, y0=0, y1=0,
                         line=dict(color="#aab4bf", width=8))
        for i, f in enumerate(features):
            color = palette.get(f.get("color","blue"), "#2471A3")
            y = (i % 5) * 0.22
            linear.add_trace(go.Scatter(
                x=[(f["start"]+f["end"])/2], y=[y], mode="markers+text",
                marker=dict(size=17, color=color),
                text=[f["name"]], textposition="top center",
                customdata=[[f["name"], f["feature_type"], f["start"], f["end"],
                             f["end"]-f["start"]+1, f["strand"], f.get("description","")]],
                hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<br>Start: %{customdata[2]} bp<br>End: %{customdata[3]} bp<br>Length: %{customdata[4]} bp<extra>Feature</extra>",
                showlegend=False
            ))
            linear.add_shape(type="line", x0=f["start"], x1=f["end"], y0=y, y1=y,
                             line=dict(color=color, width=12))
        linear.update_layout(height=330, xaxis=dict(title="DNA position (bp)", range=[0,n+1]),
                             yaxis=dict(visible=False), margin=dict(l=20,r=20,t=20,b=40))
        linear_event = st.plotly_chart(linear, use_container_width=True, on_select="rerun",
                                         selection_mode="points", key="linear_feature_plot")
        try:
            selected_points = linear_event.selection.points
            if selected_points:
                clicked_feature_name = selected_points[0].get("customdata", [None])[0]
        except (AttributeError, IndexError, TypeError):
            pass
        st.markdown("#### Feature details")
        default_index = names.index(clicked_feature_name) if clicked_feature_name in names else 0
        chosen = st.selectbox("Select feature", names, index=default_index)
        selected = next(f for f in features if f["name"] == chosen)
        st.info(f"**{selected['name']}** | {selected['feature_type']} | Start: {selected['start']} bp | End: {selected['end']} bp | Length: {selected['end']-selected['start']+1} bp | Strand: {selected['strand']}\n\n{selected.get('description','No description provided.')}")
        st.caption("Map markers are placed at the midpoint of each annotated region. Hover over a marker for its coordinates; use the feature selector for the full description.")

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
