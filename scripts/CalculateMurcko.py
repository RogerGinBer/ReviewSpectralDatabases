from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem import rdFingerprintGenerator, RemoveStereochemistry
from rdkit import DataStructs
import pandas as pd

# Generate ECFP4 fingerprints (Morgan radius 2)
fp_generator = rdFingerprintGenerator.GetMorganGenerator(
    radius=2,
    fpSize=2048
)
df_spec = pd.read_csv("../results/database_identifiers.csv")

spec_murcko = []
spec_ecfp4 = []
for idx in range(len(df_spec)):
    smiles = df_spec["SMILES"].iloc[idx]
    if pd.isna(smiles): 
        spec_murcko.append("NA")
        spec_ecfp4.append("NA")
        continue
    #print(smiles)
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        spec_murcko.append("NA")
        spec_ecfp4.append("NA")
        continue
    
    flat_m = m
    Chem.RemoveStereochemistry(flat_m)
    core = MurckoScaffold.GetScaffoldForMol(flat_m)
    spec_murcko.append(Chem.MolToSmiles(core))
    
    # ECFP4 fingerprint
    fp = fp_generator.GetFingerprint(m)

    #Convert to hexadecimal
    fp_string = DataStructs.BitVectToBinaryText(fp).hex()
    spec_ecfp4.append(fp_string)

out_spec = pd.Series(spec_murcko)
out_spec.to_csv("../results/murcko_spectra_flat.csv")

# Save ECFP4 fingerprints
pd.Series(spec_ecfp4, name="ECFP4").to_csv(
    "../results/ecfp4_spectra.csv",
    index=False
)
