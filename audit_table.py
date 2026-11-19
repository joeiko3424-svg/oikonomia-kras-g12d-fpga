import json
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, QED

MRTX1133_SMI = "CN1CCC[C@H]1COC2=NC3=C(CCN(C3)C4=CC=CC5=C4C(=CC=C5)C#C)C(=N2)N6CC7CCC(C6)N7C8=C(F)C=CC(=C8)O"
ref_fp = AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(MRTX1133_SMI), 2, nBits=2048)

with open("/home/ubuntu/kras_g12d_biorxiv/biorxiv_kras_g12d_summary.json") as f:
    summary = json.load(f)

print("=== HARDWARE & CONTROL AUDIT ===")
print(json.dumps(summary, indent=2))

df = pd.read_csv("/home/ubuntu/kras_g12d_biorxiv/top_kras_g12d_hits.csv")
qeds, tanimotos = [], []
for smi in df["SMILES"]:
    m = Chem.MolFromSmiles(smi)
    qeds.append(round(QED.qed(m), 3) if m else None)
    fp = AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048) if m else None
    tanimotos.append(round(DataStructs.TanimotoSimilarity(ref_fp, fp), 3) if fp else None)

df["QED"] = qeds
df["Tanimoto_to_MRTX1133"] = tanimotos
df.to_csv("/home/ubuntu/kras_g12d_biorxiv/top_kras_g12d_hits_audited.csv", index=False)

print("\n=== FINAL AUDITED BIORXIV HIT TABLE ===")
print(df.head(10).to_string(index=False))
