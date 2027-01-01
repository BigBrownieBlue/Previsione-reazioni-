import streamlit as st
from rdkit import Chem
from rdkit.Chem import Draw
from streamlit_ketcher import st_ketcher
import pandas as pd
import engine
import db

st.set_page_config(page_title="Previsione reazioni", layout="wide")
st.title("Previsione di reazioni organiche")

# --- Editor di molecole separato dalla pagina (touch) ---
# 1) Gli editor di disegno catturano sempre il tocco: niente scorrimento della pagina sopra di loro.
st.markdown("""
<style>
iframe[title*="ketcher" i] { touch-action: none !important; overscroll-behavior: contain; }
/* Interruttore sempre visibile in alto a destra */
.st-key-modo_disegno {
    position: fixed; top: 3.6rem; right: 0.8rem; z-index: 999999;
    background: rgba(128,128,128,0.25); backdrop-filter: blur(8px);
    padding: 0.35rem 0.8rem; border-radius: 0.7rem;
}
</style>
""", unsafe_allow_html=True)

# 2) Modalità disegno: blocca del tutto lo scorrimento della pagina mentre disegni.
modo_disegno = st.toggle("✏️ Modalità disegno (blocca la pagina)", key="modo_disegno")
if modo_disegno:
    st.markdown("""
    <style>
    html, body, [data-testid="stApp"], [data-testid="stAppViewContainer"],
    [data-testid="stMain"], section.main, .stMain {
        overflow: hidden !important; overscroll-behavior: none !important;
        touch-action: none !important;
    }
    </style>
    """, unsafe_allow_html=True)

REAGENTI_COMUNI = {
    "— nessuno —": "",
    "Acqua": "O",
    "Acido cloridrico (HCl)": "Cl",
    "Acido bromidrico (HBr)": "Br",
    "Acido iodidrico (HI)": "I",
    "Ammoniaca": "N",
    "Metilammina": "CN",
    "Etanolo": "CCO",
    "Acido acetico": "CC(=O)O",
}


def immagine(smiles, dim=(280, 220)):
    m = Chem.MolFromSmiles(smiles)
    return Draw.MolToImage(m, size=dim) if m else None


def editor(titolo, chiave):
    st.subheader(titolo)
    iniziale = st.text_input("Importa da SMILES (facoltativo)", key=f"in_{chiave}",
                             placeholder="es. CC(=O)O")
    smi = st_ketcher(iniziale, key=f"ket_{chiave}", height=420)
    st.caption("Disegna, poi tocca «Apply» in alto nell'editor per confermare.")
    if smi:
        if Chem.MolFromSmiles(smi) is None:
            st.error("Molecola non valida.")
        else:
            st.code(smi)
    return smi


tab_prevedi, tab_db, tab_info = st.tabs(["Prevedi", "Il mio database", "Informazioni"])

with tab_prevedi:
    col1, col2 = st.columns(2)
    with col1:
        smi_a = editor("Molecola A", "a")
    with col2:
        smi_b = editor("Molecola B (facoltativa)", "b")
    reag = st.selectbox("Reagente comune (facoltativo)", list(REAGENTI_COMUNI))
    smi_r = REAGENTI_COMUNI[reag]

    if st.button("Prevedi le reazioni", type="primary"):
        molecole = [s for s in (smi_a, smi_b, smi_r) if s]
        if not molecole:
            st.warning("Disegna almeno una molecola.")
        else:
            st.session_state["input"] = molecole
            st.session_state["risultati"] = engine.prevedi(molecole)

    if "risultati" in st.session_state:
        st.divider()
        st.header("Risultati")
        trovate = db.cerca(st.session_state["input"])
        if not trovate.empty:
            st.subheader("Dal tuo database")
            for _, r in trovate.iterrows():
                st.markdown(f"**{r['reagenti']} → {r['prodotti']}**  \n"
                            f"Condizioni: {r['condizioni'] or '—'}  \n"
                            f"Fonte: {r['fonte'] or '—'}  \n{r['note'] or ''}")
        risultati = st.session_state["risultati"]
        st.subheader("Previsioni da regole")
        if not risultati:
            st.info("Nessuna regola nota si applica a queste molecole.")
        for i, r in enumerate(risultati):
            with st.container(border=True):
                st.markdown(f"**{r['nome']}**")
                st.caption(f"Condizioni: {r['condizioni']}")
                if r["nota"]:
                    st.caption(r["nota"])
                cols = st.columns(max(1, len(r["prodotti"])))
                for c, p in zip(cols, r["prodotti"]):
                    img = immagine(p)
                    if img:
                        c.image(img)
                    c.code(p)
                if st.button("Salva nel mio database", key=f"salva_{i}"):
                    db.aggiungi(".".join(r["reagenti"]), ".".join(r["prodotti"]),
                                r["condizioni"], r["nota"], "Previsione da regole")
                    st.success("Salvata.")

with tab_db:
    st.header("Il mio database")
    st.subheader("Aggiungi una reazione")
    with st.form("nuova"):
        f_r = st.text_input("Reagenti (SMILES, separati da un punto)", placeholder="CC(=O)O.CCO")
        f_p = st.text_input("Prodotti (SMILES, separati da un punto)", placeholder="CC(=O)OCC.O")
        f_c = st.text_input("Condizioni")
        f_f = st.text_input("Fonte")
        f_n = st.text_area("Note")
        if st.form_submit_button("Salva"):
            try:
                db.aggiungi(f_r, f_p, f_c, f_n, f_f)
                st.success("Reazione salvata.")
            except ValueError as e:
                st.error(str(e))
    st.subheader("Reazioni salvate")
    df = db.tutte()
    if df.empty:
        st.info("Ancora nessuna reazione salvata.")
    else:
        st.dataframe(df, use_container_width=True, hide_index=True)
        st.download_button("Scarica il database (CSV)", df.to_csv(index=False).encode("utf-8"),
                           "reazioni.csv", "text/csv")
        da_eliminare = st.number_input("ID da eliminare", min_value=0, step=1)
        if st.button("Elimina"):
            db.elimina(da_eliminare)
            st.rerun()
    st.subheader("Ripristina da un CSV")
    up = st.file_uploader("Carica un CSV scaricato in precedenza", type="csv")
    if up is not None and st.button("Importa"):
        agg, scart = db.importa(pd.read_csv(up))
        st.success(f"Aggiunte {agg} reazioni, scartate {scart}.")

with tab_info:
    st.markdown("""
**Importante: salvataggio dei dati.** Su Streamlit Community Cloud i file dell'app
possono azzerarsi quando l'app si riavvia. Scarica il CSV dalla scheda «Il mio database»
ogni volta che aggiungi reazioni, e ricaricalo se i dati spariscono.

**Come si legge una previsione.** Le previsioni vengono da regole generali di chimica organica:
indicano ciò che è *possibile* in condizioni adatte, non una garanzia di resa o selettività.
""")
