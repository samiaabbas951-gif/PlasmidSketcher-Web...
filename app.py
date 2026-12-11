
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
from core.auto_annotation import detect_features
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
    invalid = sorted(set(seq) - set("ATGC"))
    if invalid:
        raise ValueError("Invalid character(s): " + ", ".join(invalid))
    if len(seq) > 20000:
        raise ValueError("Sequence cannot exceed 20,000 bp.")
    return seq

if "features" not in st.session_state:
    st.session_state.features = []
if "last_sequence" not in st.session_state:
    st.session_state.last_sequence = ""

AUTO_FEATURE_PALETTE = [
    "#2563EB", "#DC2626", "#16A34A", "#9333EA", "#EA580C",
    "#0891B2", "#BE185D", "#4D7C0F", "#7C3AED", "#B45309",
    "#0F766E", "#C026D3", "#475569", "#65A30D", "#0369A1"
]

def colour_detected_features(items):
    for index, item in enumerate(items):
        item["color"] = AUTO_FEATURE_PALETTE[index % len(AUTO_FEATURE_PALETTE)]
    return items


with st.sidebar:
    st.title("Navigation")
    st.caption("Logged in as: " + st.session_state.get("login_username", "User"))
    page = st.radio("Open section", [
        "Sequence Analysis", "Restriction Analysis",
        "GC Window Analysis", "ORF Analysis", "Virtual Digest",
        "Feature Annotation", "Plasmid Visualization", "Project & Export"
    ])
    st.divider()
    st.caption("Maximum sequence length: 20,000 bp")
    st.divider()
    if st.button("Logout", use_container_width=True):
        st.session_state.logged_in = False
        st.session_state.pop("login_username", None)
        st.rerun()
    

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
            st.session_state.features = colour_detected_features(detect_features(seq))
        st.session_state.sequence_input = seq
        st.session_state.last_sequence = seq
        st.success(f"Valid DNA sequence loaded successfully: {len(seq):,} bp")
        st.info(f"Automatic annotation found {len(st.session_state.features)} candidate features. Review their evidence and coordinates in Feature Annotation.")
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
    st.caption("Only A, T, G and C are accepted. Maximum length is 20,000 bp.")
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
        st.dataframe([{
            "Enzyme":r["enzyme"],
            "Recognition site":r["recognition_site"],
            "Site starts at (bp)":", ".join(map(str,r["positions"])) or "None",
            "Cleavage boundary (after bp)":", ".join(map(str,r.get("cut_positions", []))) or "None",
            "Cut offset from site start (bp)":r.get("cut_offset"),
            "Recognition sites found":r["cuts"],
            "Classification":r["type"]
        } for r in results], use_container_width=True, hide_index=True)
        st.metric("Enzymes analyzed", len(results))
        st.markdown("**Restriction-site count graph**")
        import plotly.express as px
        graph_rows = sorted(
            [{"Enzyme": r["enzyme"], "Recognition sites": r["cuts"]} for r in results],
            key=lambda item: item["Recognition sites"], reverse=True
        )
        restriction_fig = px.bar(
            graph_rows, x="Recognition sites", y="Enzyme", orientation="h",
            text="Recognition sites", title="Recognition sites per selected enzyme"
        )
        restriction_fig.update_layout(
            height=max(320, 42 * len(graph_rows)),
            xaxis_title="Number of matching sites",
            yaxis_title="Restriction enzyme",
            yaxis={"categoryorder":"total ascending"},
            margin=dict(l=25,r=25,t=55,b=35)
        )
        restriction_fig.update_traces(textposition="outside", cliponaxis=False)
        st.plotly_chart(restriction_fig, use_container_width=True)
        st.caption("Each bar shows the number of exact recognition-sequence matches found in the DNA.")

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
                import plotly.express as px
                gc_fig = px.line(
                    x=[r["start"] for r in rows],
                    y=[r["gc_percent"] for r in rows],
                    labels={"x":"Window start position (bp)", "y":"GC content (%)"},
                    title="GC content along the DNA sequence"
                )
                gc_fig.update_traces(mode="lines+markers", marker=dict(size=5),
                                     hovertemplate="Window starts at %{x} bp<br>GC: %{y:.2f}%<extra></extra>")
                gc_fig.update_layout(
                    height=430, xaxis=dict(type="linear", rangemode="tozero"),
                    yaxis=dict(range=[0,100], ticksuffix="%"),
                    margin=dict(l=25,r=25,t=55,b=50)
                )
                st.plotly_chart(gc_fig, use_container_width=True)
                st.caption("The horizontal axis is the numeric DNA start position (bp), not text labels. Each point is the GC% of one window.")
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
        import plotly.express as px
        orf_rows = [{"ORF":f"ORF {i+1} ({o['strand']}{o['frame']})",
                     "Length (bp)":o["length_bp"]} for i,o in enumerate(orfs)]
        orf_fig = px.bar(orf_rows, x="ORF", y="Length (bp)", text="Length (bp)",
                         title="Length of detected open reading frames")
        orf_fig.update_layout(height=420, xaxis_title="Detected ORF",
                              yaxis_title="Length (bp)", margin=dict(l=25,r=25,t=55,b=55))
        orf_fig.update_traces(textposition="outside", cliponaxis=False)
        st.plotly_chart(orf_fig, use_container_width=True)
        st.caption("Each bar represents one detected ORF; the label identifies its strand and reading frame.")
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
                "Cleavage boundary (after bp)": (
                    (pos + result.get("cut_offset", 1) - 2) % len(seq)
                ) + 1,
                "Matched sequence": seq[pos-1:pos-1+len(result["recognition_site"])]
            })
    st.markdown("#### Recognition sites found in your sequence")
    if site_rows:
        st.dataframe(site_rows, use_container_width=True, hide_index=True)
    else:
        st.info("No recognition sites were found for the 20 listed enzymes.")
    st.caption("Site start is the first base of the recognition sequence. Cleavage boundary is calculated using the stored enzyme-specific cut offset and is reported as the base position immediately before the cut.")
    a,b = st.columns(2)
    a.metric("Unique cleavage boundaries", digest["number_of_cuts"])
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
    st.caption("Fragment sizes are calculated from the sorted unique enzyme cleavage boundaries. The final fragment wraps around the circular plasmid from the last boundary to the first.")
    st.markdown("#### Fragment-size graph")
    import plotly.express as px
    digest_rows = [{"Fragment":f"Fragment {r['fragment']}",
                    "Size (bp)":r["size_bp"]} for r in digest["fragments"]]
    digest_fig = px.bar(digest_rows, x="Fragment", y="Size (bp)", text="Size (bp)",
                        title="Predicted DNA fragment sizes")
    digest_fig.update_layout(height=420, xaxis_title="Predicted fragment",
                             yaxis_title="Size (bp)", margin=dict(l=25,r=25,t=55,b=50))
    digest_fig.update_traces(texttemplate="%{text} bp", textposition="outside", cliponaxis=False)
    st.plotly_chart(digest_fig, use_container_width=True)

elif page == "Feature Annotation":
    st.subheader("Automatic Feature Annotation")
    st.write("PlasmidSketcher scans the complete DNA sequence and automatically adds candidate coding regions, exact restriction sites, and GC-rich windows. No manual start/end coordinates are required.")
    st.caption("Important: ORFs are predicted coding-region candidates, not confirmed protein names. A sequence-only scan cannot reliably label a region as GFP, AmpR, or another named protein without matching it to a reference database.")
    if st.button("Scan sequence and refresh all detected features", type="primary"):
        st.session_state.features = colour_detected_features(detect_features(seq))
        st.success(f"Scan complete: {len(st.session_state.features)} candidate features detected.")
        st.rerun()

    features = st.session_state.features
    if features:
        st.markdown("#### Automatically detected feature table")
        feature_rows = [{
            "Feature": item["name"],
            "Type": item["feature_type"],
            "Start (bp)": item["start"],
            "End (bp)": item["end"],
            "Length (bp)": item["end"] - item["start"] + 1,
            "Strand": item["strand"],
            "Evidence": item.get("evidence", ""),
            "Description": item.get("description", "")
        } for item in sorted(features, key=lambda x: (x["start"], x["end"]))]
        st.dataframe(feature_rows, use_container_width=True, hide_index=True)

        st.markdown("#### Full-sequence feature map")
        st.caption(f"All detected features are positioned against the entire DNA sequence, from 1 to {n:,} bp. Hover over a coloured mark to inspect its coordinates and evidence.")
        import plotly.graph_objects as go
        overview = go.Figure()
        overview.add_shape(type="line", x0=1, x1=n, y0=0, y1=0,
                           line=dict(color="#AAB7B8", width=7))
        ordered = sorted(features, key=lambda x: (x["start"], x["end"]))
        for i, item in enumerate(ordered):
            colour = item["color"]
            meta = [item["name"], item["feature_type"], item["start"], item["end"],
                    item["end"]-item["start"]+1, item["strand"], item.get("evidence","")]
            overview.add_trace(go.Scatter(
                x=[item["start"], item["end"]], y=[0, 0],
                mode="lines+markers",
                line=dict(color=colour, width=19),
                marker=dict(size=10, color=colour),
                customdata=[meta, meta],
                hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<br>Start: %{customdata[2]} bp<br>End: %{customdata[3]} bp<br>Length: %{customdata[4]} bp<br>Strand: %{customdata[5]}<br>Evidence: %{customdata[6]}<extra>Full DNA sequence</extra>",
                showlegend=False
            ))
            overview.add_annotation(
                x=(item["start"]+item["end"])/2, y=0.18+(i%3)*0.11,
                text=f"<b>{html.escape(item['name'])}</b><br>{item['start']}-{item['end']} bp",
                showarrow=True, arrowhead=2, ax=0, ay=-35-(i%3)*8,
                font=dict(size=9, color=colour), bgcolor="white",
                bordercolor=colour, borderwidth=1
            )
        overview.update_layout(
            height=360, xaxis=dict(title="Complete DNA sequence position (bp)", range=[0,n+1], showgrid=True),
            yaxis=dict(visible=False, range=[-0.3,0.85]),
            margin=dict(l=25,r=25,t=45,b=55), plot_bgcolor="white"
        )
        st.plotly_chart(overview, use_container_width=True)

        st.markdown("#### Feature colour legend")
        for item in ordered:
            st.markdown(
                f"<span style='color:{item['color']}'>●</span> **{html.escape(item['name'])}** — "
                f"{html.escape(item['feature_type'])} ({item['start']}-{item['end']} bp)",
                unsafe_allow_html=True
            )

        feature_names = [f"{item['name']} [{item['start']}-{item['end']} bp]" for item in ordered]
        selected_label = st.selectbox("Inspect detected feature", feature_names)
        selected_index = feature_names.index(selected_label)
        selected = ordered[selected_index]
        st.info(
            f"{selected['name']} | {selected['feature_type']} | "
            f"Start: {selected['start']} bp | End: {selected['end']} bp | "
            f"Length: {selected['end']-selected['start']+1} bp | "
            f"Strand: {selected['strand']} | Evidence: {selected.get('evidence','')}\n\n"
            f"{selected.get('description','')}"
        )
    else:
        st.warning("No candidate features were detected by the current built-in methods. The sequence is still available for the other analysis modules.")

elif page == "Plasmid Visualization":
    st.subheader("Plasmid Visualization")
    st.write("The maps show the annotated DNA regions according to their start and end coordinates.")
    features = st.session_state.features
    if not features:
        st.info("No features are annotated yet. Add features in Feature Annotation first.")
    else:
        import math
        import plotly.graph_objects as go
        palette = {"blue":"#2471A3","green":"#239B56","red":"#C0392B",
                   "orange":"#D68910","purple":"#7D3C98","teal":"#148F77"}
        def feature_color(feature):
            return feature.get("color") if str(feature.get("color","")).startswith("#") else palette.get(feature.get("color","blue"), "#2471A3")
        names = [f["name"] for f in features]
        st.markdown("#### Feature positions across the complete DNA sequence")
        overview_rows = [{
            "Feature": f["name"],
            "Type": f["feature_type"],
            "Start (bp)": f["start"],
            "End (bp)": f["end"],
            "Length (bp)": f["end"] - f["start"] + 1,
            "Start (% of sequence)": round((f["start"] - 1) * 100 / n, 2),
            "End (% of sequence)": round(f["end"] * 100 / n, 2),
            "Strand": f["strand"]
        } for f in sorted(features, key=lambda item: item["start"])]
        st.dataframe(overview_rows, use_container_width=True, hide_index=True)
        st.caption(f"Both maps use the complete DNA sequence as their reference: positions 1 to {n:,} bp. Each feature is shown at its actual coordinates, not as a separate cropped sequence.")

        st.markdown("#### Circular plasmid map")
        st.caption(f"The grey ring is the complete {n:,} bp plasmid. Coloured arcs show features at their true proportional positions; the expanded coordinate view below makes short regions readable without changing their real locations.")
        circular = go.Figure()
        theta = [2 * math.pi * i / 360 for i in range(361)]
        circular.add_trace(go.Scatter(
            x=[10*math.cos(t) for t in theta], y=[10*math.sin(t) for t in theta],
            mode="lines", line=dict(color="#c5cdd5", width=3),
            hoverinfo="skip", showlegend=False
        ))
        for f in features:
            start_angle = 2 * math.pi * (f["start"] - 1) / n
            end_angle = 2 * math.pi * f["end"] / n
            arc_count = max(12, int((end_angle-start_angle) * 80))
            arc_angles = [start_angle + (end_angle-start_angle)*j/arc_count
                          for j in range(arc_count+1)]
            radius = 10
            custom = [[f["name"], f["feature_type"], f["start"], f["end"],
                       f["end"]-f["start"]+1, f["strand"], f.get("description","")]] * len(arc_angles)
            circular.add_trace(go.Scatter(
                x=[radius*math.cos(t) for t in arc_angles],
                y=[radius*math.sin(t) for t in arc_angles],
                mode="lines", line=dict(color=feature_color(f), width=25),
                customdata=custom,
                hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<br>Start: %{customdata[2]} bp<br>End: %{customdata[3]} bp<br>Length: %{customdata[4]} bp<br>Strand: %{customdata[5]}<extra>Annotated feature</extra>",
                showlegend=False
            ))
            mid = (start_angle + end_angle) / 2
            circular.add_trace(go.Scatter(
                x=[11.35*math.cos(mid)], y=[11.35*math.sin(mid)],
                mode="markers+text",
                marker=dict(size=15, color=feature_color(f), line=dict(color="white",width=1)),
                text=[f["name"]], textposition="middle center",
                textfont=dict(size=14, color="#17202A"),
                customdata=[custom[0]],
                hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<br>%{customdata[2]}-%{customdata[3]} bp<extra>Select feature below for details</extra>",
                showlegend=False
            ))
        circular.add_annotation(x=0,y=0,text=f"<b>{n:,} bp</b><br>Plasmid",
                                showarrow=False, font=dict(size=17,color="#263746"))
        circular.update_layout(
            height=680, autosize=True, paper_bgcolor="white", plot_bgcolor="white",
            xaxis=dict(visible=False, range=[-14,14], scaleanchor="y", scaleratio=1),
            yaxis=dict(visible=False, range=[-14,14]),
            margin=dict(l=30,r=30,t=25,b=25), showlegend=False
        )
        circular_event = st.plotly_chart(
            circular, use_container_width=True, on_select="rerun",
            selection_mode="points", key="circular_feature_plot",
            config={"displayModeBar":True, "scrollZoom":True}
        )
        clicked_feature_name = None
        try:
            selected_points = circular_event.selection.points
            if selected_points:
                clicked_feature_name = selected_points[0].get("customdata", [None])[0]
        except (AttributeError, IndexError, TypeError):
            pass

        st.markdown("#### Linear DNA map")
        st.caption("Each coloured block spans the feature's start and end positions on the DNA sequence.")
        linear = go.Figure()
        linear.add_shape(type="line", x0=1, x1=n, y0=0, y1=0,
                         line=dict(color="#b7c1ca", width=5))
        for i, f in enumerate(features):
            y = 0.16 + (i % 4) * 0.20
            color = feature_color(f)
            linear.add_shape(
                type="rect", x0=f["start"], x1=f["end"], y0=y-0.055, y1=y+0.055,
                fillcolor=color, opacity=0.88, line=dict(color=color,width=1)
            )
            linear.add_trace(go.Scatter(
                x=[(f["start"]+f["end"])/2], y=[y+0.09],
                mode="markers+text", marker=dict(size=8,color=color),
                text=[f["name"]], textposition="top center",
                textfont=dict(size=13,color="#17202A"),
                customdata=[[f["name"],f["feature_type"],f["start"],f["end"],
                             f["end"]-f["start"]+1,f["strand"],f.get("description","")]],
                hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<br>Start: %{customdata[2]} bp<br>End: %{customdata[3]} bp<br>Length: %{customdata[4]} bp<br>Strand: %{customdata[5]}<extra>Annotated feature</extra>",
                showlegend=False
            ))
        linear.update_layout(
            height=440, autosize=True, paper_bgcolor="white", plot_bgcolor="white",
            xaxis=dict(title="DNA sequence position (bp)", range=[0,n+1], showgrid=True,
                       zeroline=False, tickformat=",d"),
            yaxis=dict(visible=False, range=[-0.12,1.05]),
            margin=dict(l=30,r=30,t=25,b=55), showlegend=False
        )
        linear_event = st.plotly_chart(
            linear, use_container_width=True, on_select="rerun",
            selection_mode="points", key="linear_feature_plot",
            config={"displayModeBar":True, "scrollZoom":True}
        )
        try:
            selected_points = linear_event.selection.points
            if selected_points:
                clicked_feature_name = selected_points[0].get("customdata", [None])[0]
        except (AttributeError, IndexError, TypeError):
            pass
        st.markdown("#### Expanded feature coordinate view")
        st.caption("Zoomed coordinate axis for reading short features. Coordinates remain the original base-pair positions from the complete sequence.")
        expanded = go.Figure()
        ordered_for_detail = sorted(features, key=lambda item: item["start"])
        for i, feature in enumerate(ordered_for_detail):
            colour = feature_color(feature)
            expanded.add_trace(go.Scatter(
                x=[feature["start"], feature["end"]], y=[i, i],
                mode="lines+markers+text",
                line=dict(color=colour, width=20),
                marker=dict(size=11, color=colour),
                text=[feature["name"] + " (" + str(feature["start"]) + "–" + str(feature["end"]) + " bp)", ""],
                textposition="top center",
                customdata=[[feature["name"], feature["feature_type"], feature["start"],
                             feature["end"], feature["end"]-feature["start"]+1, feature["strand"]]] * 2,
                hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<br>Actual coordinates: %{customdata[2]}–%{customdata[3]} bp<br>Length: %{customdata[4]} bp<br>Strand: %{customdata[5]}<extra>Expanded feature view</extra>",
                showlegend=False
            ))
        detail_min = max(1, min(x["start"] for x in ordered_for_detail)-5)
        detail_max = min(n, max(x["end"] for x in ordered_for_detail)+5)
        if detail_min == detail_max:
            detail_max = min(n, detail_min+1)
        expanded.update_layout(
            height=max(250, 100*len(ordered_for_detail)),
            xaxis=dict(title="Original DNA base-pair coordinates (zoomed view)",
                       range=[detail_min, detail_max], showgrid=True, zeroline=False),
            yaxis=dict(visible=False, range=[-1, len(ordered_for_detail)]),
            margin=dict(l=30,r=30,t=45,b=55), plot_bgcolor="white"
        )
        st.plotly_chart(expanded, use_container_width=True)

        st.markdown("#### Feature details")
        default_index = names.index(clicked_feature_name) if clicked_feature_name in names else 0
        chosen = st.selectbox("Choose a feature", names, index=default_index)
        selected = next(f for f in features if f["name"] == chosen)
        st.info(f"**{selected['name']}** | {selected['feature_type']} | Start: {selected['start']} bp | End: {selected['end']} bp | Length: {selected['end']-selected['start']+1} bp | Strand: {selected['strand']}\n\n{selected.get('description','No description provided.')}")
        st.markdown("**Feature colour key**")
        for f in features:
            st.markdown(f"<span style='color:{feature_color(f)}'>●</span> **{html.escape(f['name'])}** — {html.escape(f['feature_type'])}", unsafe_allow_html=True)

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
    # Build a complete, ordered report from all analysis modules.
    report_restriction = analyze_restriction(seq)
    report_gc_windows = sliding_window_gc(seq, min(50, n), min(10, max(1, n)))
    report_orfs = find_orfs(seq)
    report_digest = digest_with_enzymes(seq, report_restriction)
    report_features = colour_detected_features(detect_features(seq))
    report_stats = {"length_bp": n, "gc_percent": round(gc, 2),
                    "at_percent": round(at, 2), "molecular_weight_da": round(mw, 2)}
    project = {
        "id": "Current", "name": project_name, "sequence": seq,
        "features": report_features, "stats": report_stats,
        "restriction_results": report_restriction,
        "gc_window_settings": {"window_size_bp": min(50, n), "step_bp": min(10, max(1, n))},
        "gc_windows": report_gc_windows, "orfs": report_orfs,
        "digest": report_digest
    }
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
st.caption("PlasmidSketcher | Academic demonstration software | Browser-based application")
