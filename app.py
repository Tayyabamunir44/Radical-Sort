"""RadicalSort - educational explorer for photochemical Ni radical cross-coupling.
Based on: Chattapadhyay, Liu, Diaz, Maity, Bratten, Michaudel. Chem 2026, 12, 102716
(DOI 10.1016/j.chempr.2025.102716). Educational tool: no outcome prediction,
no quantum chemistry. Only verified data are in VERIFIED below."""
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdChemReactions, rdMolDescriptors

st.set_page_config(page_title="RadicalSort", page_icon="⚛️", layout="wide")
st.markdown("""<style>
h1,h2,h3{color:#12263F}
[data-testid="stSidebar"]{background:#EEF3F8;border-right:3px solid #0F8B8D}
.banner{background:linear-gradient(90deg,#12263F,#0F8B8D);color:#fff;padding:1.2rem 1.5rem;
border-radius:10px;margin-bottom:1rem}</style>""", unsafe_allow_html=True)

NV = "Not verified"

# ---- Verified data only (from the paper's text). Add more rows from the paper. ----
VERIFIED = pd.DataFrame([
    dict(Entry="Product 8a (optimized)", Type="yield", ArylBromide="4-bromoacetophenone",
         Photocatalyst="Ir-1 (1 mol%)", Nickel="NiBr2•(di-OMe-bpy), 15 mol%", Reductant="Zn",
         Solvent="MeCN:DMAc 95:5", Light="Blue light (wavelength " + NV + ")",
         Temp="Room temperature", Time=NV, Yield=88.0, Min=None, Max=None),
    dict(Entry="Control: no photocatalyst, blue light", Type="control", ArylBromide="4-bromoacetophenone",
         Photocatalyst="None", Nickel="Ni-1", Reductant="Zn", Solvent="MeCN:DMAc 95:5",
         Light="Blue light", Temp="Room temperature", Time=NV, Yield=0.0, Min=None, Max=None),
    dict(Entry="Control: no photocatalyst, 300 nm UV", Type="control", ArylBromide="4-bromoacetophenone",
         Photocatalyst="None", Nickel="Ni-1", Reductant="Zn", Solvent="MeCN:DMAc 95:5",
         Light="UV 300 nm", Temp="Room temperature", Time=NV, Yield=0.0, Min=None, Max=None),
    dict(Entry="Products 8q-u (range only)", Type="range", ArylBromide=NV, Photocatalyst=NV,
         Nickel=NV, Reductant=NV, Solvent=NV, Light=NV, Temp=NV, Time=NV,
         Yield=None, Min=45.0, Max=81.0),
])

FG = {"Primary amine": "[NX3;H2][CX4]", "Aryl bromide": "c[Br]", "Ketone": "[#6][CX3](=O)[#6]",
      "Aromatic ring": "a1aaaaa1", "Diazene (N=N)": "[#6]N=N[#6]", "Sulfamide": "NS(=O)(=O)N",
      "Carboxylic acid": "C(=O)[OH]", "Ester": "[#6]C(=O)O[#6]", "Alcohol": "[CX4][OH]",
      "Nitrile": "C#N", "Alkene": "C=C"}

def mol(smi):
    return Chem.MolFromSmiles(smi.strip()) if smi and smi.strip() else None

def radicals(m):
    return [a.GetIdx() for a in m.GetAtoms() if a.GetNumRadicalElectrons() > 0]

def draw(m, size=(380, 280)):
    hl = radicals(m)
    return Draw.MolToImage(m, size=size, highlightAtoms=hl,
                           highlightAtomColors={i: (0.06, 0.55, 0.55) for i in hl})

def groups(m):
    return [n for n, s in FG.items() if m.HasSubstructMatch(Chem.MolFromSmarts(s))]

# ------------------------------------------------------------------ pages
def home():
    st.markdown('<div class="banner"><h1 style="color:#fff;margin:0">RadicalSort</h1>'
                'Exploring photochemical radical coupling with Python and RDKit</div>',
                unsafe_allow_html=True)
    st.markdown("""
**Radicals** are species with an unpaired electron, useful for forming bonds. **Photoredox + nickel
dual catalysis** uses visible light and Ni to couple alkyl radicals with aryl halides (C(sp³)–C(sp²)).
**Deaminative coupling** swaps a C–N bond for a C–C bond.

This app follows *Radical sorting as a general framework for deaminative C(sp³)–C(sp²) cross-coupling*
(Chem 2026): primary amines become unsymmetrical 1,2-dialkyldiazenes, blue light plus an Ir
photocatalyst expels N₂ to give a radical pair, and nickel 'sorts' the desired radical into coupling.

It is an **educational explorer**; it does not predict outcomes. Use the sidebar.""")

def reaction_explorer():
    st.header("Reaction Explorer")
    st.info("Published scheme: amine → SuFEx click → sulfamide → aza-Ramberg–Bäcklund → diazene → "
            "Ir photosensitization (blue light) → N₂ loss → radical pair → Ni radical sorting → aryl coupling.")
    st.subheader("Illustration of the reaction type")
    st.caption("Educational illustration only, not a specific entry or yield from the paper.")
    rxn = rdChemReactions.ReactionFromSmarts(
        "NCCc1ccccc1.CC(=O)c1ccc(Br)cc1>>CC(=O)c1ccc(CCc2ccccc2)cc1", useSmiles=True)
    st.image(Draw.ReactionToImage(rxn, subImgSize=(260, 240)))
    st.subheader("Published aryl bromide")
    m = mol("CC(=O)c1ccc(Br)cc1")
    c1, c2 = st.columns(2)
    c1.image(draw(m), caption="4-bromoacetophenone")
    c2.write("**Functional groups:** " + ", ".join(groups(m)))

RADICALS = {
    "Cumyl (tertiary benzylic)": ("C[C](C)c1ccccc1", "Tertiary benzylic radical; cumyl-based diazenes are described in the follow-up JACS study."),
    "2-Phenylethyl (primary)": ("[CH2]Cc1ccccc1", "Primary radical, as from phenethylamine."),
    "Isopropyl (secondary)": ("C[CH]C", "Secondary alkyl radical (illustration)."),
    "tert-Butyl (tertiary)": ("C[C](C)C", "Tertiary alkyl radical (illustration)."),
}

def radical_visualizer():
    st.header("Radical Visualizer")
    st.warning("Educational only. This app does not measure or predict radical selectivity.")
    name = st.selectbox("Carbon-centred radical", list(RADICALS))
    smi, note = RADICALS[name]
    m = mol(smi)
    c1, c2 = st.columns(2)
    c1.image(draw(m, (400, 300)), caption="Teal = radical carbon")
    c2.code(smi)
    c2.write(f"Radical centres (RDKit): **{len(radicals(m))}**. {note}")
    for t, d in [("1. Diazene formation", "Primary amine → unsymmetrical 1,2-dialkyldiazene (SuFEx + aza-Ramberg–Bäcklund), with a sacrificial tertiary alkyl group."),
                 ("2. Photosensitization", "Blue light + Ir photocatalyst excite the diazene, likely via a triplet pathway."),
                 ("3. Fragmentation", "N₂ is expelled, giving a geminate pair of two different alkyl radicals."),
                 ("4. Radical sorting", "Nickel selectively engages the desired radical for C(sp³)–C(sp²) coupling.")]:
        with st.expander(t):
            st.write(d)

def photocatalysis():
    st.header("Photocatalysis Explorer")
    st.markdown("**Reported conditions:** Ir-1 (1 mol%), Ni-1 = NiBr₂•(di-OMe-bpy) (15 mol%), Zn, "
                "MeCN/DMAc 95:5, blue light, room temperature. Without Ir-1, no product 8a was isolated "
                "under blue or 300 nm light.")
    labels = ["Blue light", "Ir photocatalyst", "Diazene", "Radical pair + N₂", "Ni catalyst",
              "Aryl bromide", "C(sp³)–C(sp²) product"]
    fig = go.Figure(go.Sankey(node=dict(label=labels, color="#0F8B8D", pad=18, thickness=16),
                              link=dict(source=[0, 1, 2, 3, 5, 4], target=[1, 2, 3, 4, 4, 6],
                                        value=[1] * 6, color="#C9D6E3")))
    fig.update_layout(height=380, margin=dict(l=5, r=5, t=5, b=5))
    st.plotly_chart(fig, use_container_width=True)
    st.caption("Simplified schematic. Energy transfer is described as 'likely' by the authors; "
               "the exact Ni oxidation-state cycle is not asserted here.")

def conditions():
    st.header("Reaction Condition Analyzer")
    st.caption("Verified values only. Gaps are labelled, never filled.")
    types = st.multiselect("Entry type", ["yield", "control", "range"], default=["yield", "control", "range"])
    df = VERIFIED[VERIFIED.Type.isin(types)]
    st.dataframe(df.fillna(NV), use_container_width=True)
    y = df.dropna(subset=["Yield"])
    if len(y):
        fig = px.bar(y, x="Entry", y="Yield", color="Photocatalyst",
                     color_discrete_sequence=["#12263F", "#0F8B8D"])
        fig.update_layout(yaxis_range=[0, 100], height=360, yaxis_title="Yield (%)")
        st.plotly_chart(fig, use_container_width=True)

def molecular_lab():
    st.header("Molecular Analysis Laboratory")
    st.caption("RDKit cheminformatics only; no quantum-chemical calculations.")
    smi = st.text_input("SMILES", "CC(=O)c1ccc(Br)cc1")
    m = mol(smi)
    if m is None:
        st.error("Invalid or empty SMILES.")
        return
    c1, c2 = st.columns(2)
    c1.image(draw(m, (420, 320)))
    counts = {}
    for a in Chem.AddHs(m).GetAtoms():
        counts[a.GetSymbol()] = counts.get(a.GetSymbol(), 0) + 1
    props = {"Formula": rdMolDescriptors.CalcMolFormula(m),
             "Molecular weight": round(Descriptors.MolWt(m), 3),
             "Heavy atoms": m.GetNumHeavyAtoms(),
             "Rings": rdMolDescriptors.CalcNumRings(m),
             "H-bond donors": rdMolDescriptors.CalcNumHBD(m),
             "H-bond acceptors": rdMolDescriptors.CalcNumHBA(m),
             "TPSA": round(rdMolDescriptors.CalcTPSA(m), 2),
             "Crippen logP": round(Crippen.MolLogP(m), 2),
             "Radical centres": len(radicals(m))}
    c2.table(pd.Series(props, name="Value").astype(str))
    st.write("**Atom counts (with H):** " + ", ".join(f"{k}: {v}" for k, v in sorted(counts.items())))
    st.write("**Features:** " + (", ".join(groups(m)) or "none of the listed groups"))

def dashboard():
    st.header("Scope & Data Dashboard")
    st.warning("Verified-only and intentionally small; no demo data. Add more rows to VERIFIED in app.py.")
    a, b, c = st.columns(3)
    a.metric("Records", len(VERIFIED))
    b.metric("Single yields", int(VERIFIED.Yield.notna().sum()))
    c.metric("Range-only", int(VERIFIED.Min.notna().sum()))
    if VERIFIED.Yield.notna().sum() >= 5:
        st.plotly_chart(px.histogram(VERIFIED.dropna(subset=["Yield"]), x="Yield"), use_container_width=True)
    else:
        st.info("Yield histogram appears once at least 5 single yields are added.")

KB = {"What are organic radicals?": "Species with an unpaired electron, usually reactive and short-lived, useful for forming bonds.",
      "What is photoredox catalysis?": "A photocatalyst absorbs visible light and transfers an electron or energy to a substrate, creating reactive intermediates under mild conditions.",
      "What is nickel catalysis?": "Nickel catalysts capture radicals and couple them with aryl halides to form C(sp³)–C(sp²) bonds.",
      "What is deaminative cross-coupling?": "Replacing a C–N bond (e.g. of a primary amine) with a C–C bond. In the paper, amines become diazene radical precursors.",
      "What is radical sorting?": "Nickel selectively engages the desired radical from a geminate pair, avoiding side products from the sacrificial radical.",
      "Why are C–C bond-forming reactions important?": "They build the carbon skeletons of drugs and materials, so new routes from abundant amines expand what can be made."}

def assistant():
    st.header("Research Learning Assistant")
    st.caption("Built-in knowledge base; no paid API needed.")
    q = st.selectbox("Question", list(KB))
    st.success(KB[q])

def references():
    st.header("References & Limitations")
    st.markdown("""
1. Chattapadhyay, D.; Liu, E.-C.; Diaz, M. J.; Maity, A.; Bratten, B. A.; Michaudel, Q. *Radical Sorting as a General Framework for Deaminative C(sp³)–C(sp²) Cross-Coupling.* Chem **2026**, 12, 102716. DOI 10.1016/j.chempr.2025.102716.
2. Scriven, J. et al. *Triplet Energy Transfer as a Handle to Tune 1,2-Dialkyldiazene Fragmentation…* J. Am. Chem. Soc. (DOI 10.1021/jacs.5c22244).

**Limitations:** small verified dataset; illustrations are not paper entries; RDKit is 2D cheminformatics
only; no prediction of yields or selectivity.""")

PAGES = {"Home": home, "Reaction Explorer": reaction_explorer, "Radical Visualizer": radical_visualizer,
         "Photocatalysis": photocatalysis, "Condition Analyzer": conditions, "Molecular Lab": molecular_lab,
         "Scope Dashboard": dashboard, "Learning Assistant": assistant, "References": references}
st.sidebar.title("⚛️ RadicalSort")
PAGES[st.sidebar.radio("Navigate", list(PAGES))]()
