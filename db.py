"""Database personale delle reazioni (SQLite)."""
import sqlite3
import pandas as pd
from rdkit import Chem

DB_FILE = "reazioni.db"
COLONNE = ["reagenti", "prodotti", "condizioni", "note", "fonte", "dominio"]


def _conn():
    c = sqlite3.connect(DB_FILE)
    c.execute("""CREATE TABLE IF NOT EXISTS reazioni (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        reagenti TEXT, prodotti TEXT, condizioni TEXT,
        note TEXT, fonte TEXT, dominio TEXT)""")
    return c


def canonico(smiles_con_punti):
    """Mette in forma canonica e ordinata una serie di molecole separate da '.'."""
    pezzi = []
    for s in smiles_con_punti.replace(" ", "").split("."):
        if not s:
            continue
        m = Chem.MolFromSmiles(s)
        if m is None:
            raise ValueError(f"SMILES non valido: {s}")
        pezzi.append(Chem.MolToSmiles(m))
    return ".".join(sorted(pezzi))


def aggiungi(reagenti, prodotti, condizioni="", note="", fonte="", dominio="organica_generale"):
    r, p = canonico(reagenti), canonico(prodotti)
    with _conn() as c:
        c.execute("INSERT INTO reazioni (reagenti,prodotti,condizioni,note,fonte,dominio) VALUES (?,?,?,?,?,?)",
                  (r, p, condizioni, note, fonte, dominio))


def tutte():
    with _conn() as c:
        return pd.read_sql_query("SELECT * FROM reazioni ORDER BY id DESC", c)


def elimina(id_):
    with _conn() as c:
        c.execute("DELETE FROM reazioni WHERE id=?", (int(id_),))


def cerca(lista_smiles):
    """Reazioni salvate i cui reagenti sono tutti tra le molecole date."""
    dati = set()
    for s in lista_smiles:
        if s and s.strip():
            m = Chem.MolFromSmiles(s.strip())
            if m is not None:
                dati.add(Chem.MolToSmiles(m))
    if not dati:
        return pd.DataFrame()
    df = tutte()
    if df.empty:
        return df
    ok = df["reagenti"].apply(lambda r: set(r.split(".")) <= dati)
    return df[ok]


def importa(df):
    """Aggiunge righe da un CSV; ignora quelle non valide. Restituisce (aggiunte, scartate)."""
    agg = scart = 0
    for _, riga in df.iterrows():
        try:
            aggiungi(str(riga.get("reagenti", "")), str(riga.get("prodotti", "")),
                     str(riga.get("condizioni", "") or ""), str(riga.get("note", "") or ""),
                     str(riga.get("fonte", "") or ""),
                     str(riga.get("dominio", "") or "organica_generale"))
            agg += 1
        except Exception:
            scart += 1
    return agg, scart
