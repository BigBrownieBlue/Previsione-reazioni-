"""Motore di previsione: applica template di reazione (SMARTS) con RDKit."""
from itertools import permutations
from rdkit import Chem
from rdkit.Chem import AllChem

# Ogni template: nome, SMARTS, condizioni tipiche, nota, dominio.
# Per aggiungere una nuova branca basta aggiungere template con un nuovo "dominio".
TEMPLATES = [
    dict(nome="Esterificazione di Fischer",
         smarts="[CX3:1](=[O:2])[OX2H1].[CX4:4][OX2H1:5]>>[CX3:1](=[O:2])[O:5][C:4]",
         condizioni="Catalisi acida (H2SO4), calore",
         nota="Acido carbossilico + alcol → estere + acqua. Reazione di equilibrio.",
         dominio="organica_generale"),
    dict(nome="Idrolisi di un estere",
         smarts="[CX3:1](=[O:2])[OX2:3][CX4:4]>>[CX3:1](=[O:2])O.[CX4:4][O:3]",
         condizioni="Acqua con acido o base, calore",
         nota="Estere → acido carbossilico + alcol.",
         dominio="organica_generale"),
    dict(nome="Formazione di un'ammide",
         smarts="[CX3:1](=[O:2])[OX2H1].[NX3;H2,H1;!$(N-C=O):3]>>[CX3:1](=[O:2])[N:3]",
         condizioni="Agente di accoppiamento (DCC, EDC) o passaggio dal cloruro acilico",
         nota="Acido carbossilico + ammina → ammide + acqua. Senza attivazione l'acido e l'ammina formano solo un sale.",
         dominio="organica_generale"),
    dict(nome="Sostituzione nucleofila (alogenuro + ammina)",
         smarts="[CX4:1][Cl,Br,I].[NX3;H2,H1;!$(N-C=O);!$(N-a):2]>>[CX4:1][N:2]",
         condizioni="Solvente polare aprotico, eventuale base",
         nota="SN2 su un alogenuro alchilico. Possibile sovralchilazione.",
         dominio="organica_generale"),
    dict(nome="Addizione di HX a un alchene",
         smarts="[CX3:1]=[CX3:2].[Cl,Br,I;H1:3]>>[C:1][C:2][*:3]",
         condizioni="HX (HCl, HBr, HI), temperatura ambiente",
         nota="Regola di Markovnikov: il prodotto principale ha l'alogeno sul carbonio più sostituito. Vengono mostrati entrambi i regioisomeri.",
         dominio="organica_generale"),
    dict(nome="Idratazione di un alchene",
         smarts="[CX3:1]=[CX3:2].[OX2H2:3]>>[C:1][C:2][O:3]",
         condizioni="Acqua con catalisi acida (H2SO4 diluito)",
         nota="Regola di Markovnikov: l'OH va sul carbonio più sostituito. Vengono mostrati entrambi i regioisomeri.",
         dominio="organica_generale"),
    dict(nome="Ossidazione di un alcol primario ad aldeide",
         smarts="[CX4;H2:1][OX2H1:2]>>[CX3:1]=[O:2]",
         condizioni="Ossidante blando (PCC, Dess-Martin)",
         nota="Con ossidanti forti (KMnO4, acido cromico) si arriva all'acido carbossilico.",
         dominio="organica_generale"),
    dict(nome="Ossidazione di un alcol secondario a chetone",
         smarts="[CX4;H1:1]([#6])([#6])[OX2H1:2]>>[CX3:1]=[O:2]",
         condizioni="Ossidante (PCC, acido cromico, Dess-Martin)",
         nota="",
         dominio="organica_generale"),
    dict(nome="Riduzione di aldeide o chetone ad alcol",
         smarts="[CX3;!$(C-[O,N]):1]=[O:2]>>[CX4:1][O:2]",
         condizioni="NaBH4 (o LiAlH4) in solvente adatto",
         nota="",
         dominio="organica_generale"),
    dict(nome="Idrogenazione di un alchene",
         smarts="[CX3:1]=[CX3:2]>>[C:1][C:2]",
         condizioni="H2, catalizzatore Pd/C",
         nota="",
         dominio="organica_generale"),
    dict(nome="Formazione di un'immina",
         smarts="[CX3;!$(C-[O,N]):1]=[O:2].[NX3;H2;!$(N-C=O):3]>>[C:1]=[N:3]",
         condizioni="Ammina primaria, catalisi acida lieve, rimozione di acqua",
         nota="Aldeide o chetone + ammina primaria → immina + acqua.",
         dominio="organica_generale"),
    dict(nome="Disidratazione di un alcol ad alchene",
         smarts="[CX4;!H0:1][CX4:2][OX2H1]>>[C:1]=[C:2]",
         condizioni="H2SO4 concentrato, calore",
         nota="Se possibile più di un alchene, il principale è il più sostituito (regola di Zaitsev).",
         dominio="organica_generale"),
    dict(nome="Alcol → alogenuro alchilico (con HX)",
         smarts="[CX4:1][OX2H1].[Cl,Br,I;H1:2]>>[C:1][*:2]",
         condizioni="HX concentrato",
         nota="",
         dominio="organica_generale"),
]


def smiles_to_mol(smi):
    if not smi or not smi.strip():
        return None
    return Chem.MolFromSmiles(smi.strip())


def _esegui(rxn, reagenti):
    prodotti_trovati = set()
    try:
        risultati = rxn.RunReactants(reagenti)
    except Exception:
        return []
    for prodotti in risultati:
        smi = []
        for p in prodotti:
            try:
                Chem.SanitizeMol(p)
                smi.append(Chem.MolToSmiles(p))
            except Exception:
                smi = None
                break
        if smi:
            prodotti_trovati.add(tuple(sorted(smi)))
    return sorted(prodotti_trovati)


def prevedi(lista_smiles, domini=("organica_generale",)):
    """Restituisce le reazioni possibili tra le molecole date."""
    mols = [m for m in (smiles_to_mol(s) for s in lista_smiles) if m is not None]
    risultati = []
    visti = set()
    for t in TEMPLATES:
        if t["dominio"] not in domini:
            continue
        rxn = AllChem.ReactionFromSmarts(t["smarts"])
        n = rxn.GetNumReactantTemplates()
        if n == 1:
            combinazioni = [(m,) for m in mols]
        elif n == 2:
            combinazioni = list(permutations(mols, 2))
        else:
            continue
        for comb in combinazioni:
            reagenti_smi = tuple(Chem.MolToSmiles(m) for m in comb)
            for prodotti in _esegui(rxn, comb):
                chiave = (t["nome"], reagenti_smi, prodotti)
                if chiave in visti:
                    continue
                visti.add(chiave)
                risultati.append(dict(nome=t["nome"], condizioni=t["condizioni"],
                                      nota=t["nota"], reagenti=list(reagenti_smi),
                                      prodotti=list(prodotti), dominio=t["dominio"]))
    return risultati
