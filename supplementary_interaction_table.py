import os, glob
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH

protein_file = "/content/pdrfree.pdbqt"
HYDROPHOBIC_RES = {"ALA","VAL","LEU","ILE","MET","PRO","PHE","TRP","CYS","TYR"}
AROMATIC_RING_ATOMS = {
    "PHE": ["CG","CD1","CD2","CE1","CE2","CZ"],
    "TYR": ["CG","CD1","CD2","CE1","CE2","CZ"],
    "HIS": ["CG","ND1","CD2","CE1","NE2"],
    "TRP": ["CD2","CE2","CE3","CZ2","CZ3","CH2"],
}

COMPOUND_MAP = {
    "1": {"sdf_token": "1", "pdbqt_token": "1s"},
    "2": {"sdf_token": "2", "pdbqt_token": "2s"},
    "3": {"sdf_token": "3", "pdbqt_token": "3s"},
    "4": {"sdf_token": "4", "pdbqt_token": "4s"},
    "6": {"sdf_token": "6", "pdbqt_token": "6s"},
    "7": {"sdf_token": "7", "pdbqt_token": "7s"},
    "8": {"sdf_token": "8", "pdbqt_token": "8s"},
    "9": {"sdf_token": "9", "pdbqt_token": "9s"},
    "10": {"sdf_token": "10", "pdbqt_token": "10s"},
    "12": {"sdf_token": "12", "pdbqt_token": "12s"},
    "13": {"sdf_token": "13", "pdbqt_token": "13s"},
    "1KZN": {"sdf_token": "1KZN", "pdbqt_token": "dru"},
}


def find_file(token, ext):
    exact = f"/content/{token}.{ext}"
    if os.path.exists(exact):
        return exact
    all_files = glob.glob(f"/content/*.{ext}")
    for f in all_files:
        basename = os.path.basename(f)
        prefix = basename.split("_")[0].split(".")[0]
        if prefix.lower() == token.lower():
            return f
    return None


def parse_pdbqt_atoms(path):
    atoms = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            try:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                name = line[12:16].strip()
                resname = line[17:20].strip()
                resnum = line[22:26].strip()
                chain = line[21].strip()
                element = line[76:78].strip() or name[0]
                atoms.append({"name": name, "elem": element, "xyz": np.array([x, y, z]),
                              "resname": resname, "resnum": resnum, "chain": chain})
            except Exception:
                continue
    return atoms


def get_energy(pdbqt_path):
    for line in open(pdbqt_path):
        if "VINA RESULT" in line:
            return float(line.split()[3])
    return float("nan")


def ring_centroid_normal(coords):
    coords = np.array(coords)
    centroid = coords.mean(axis=0)
    _, _, vh = np.linalg.svd(coords - centroid)
    return centroid, vh[2]


def get_receptor_aromatic_rings(protein_atoms):
    rings = {}
    by_res = {}
    for a in protein_atoms:
        key = (a["resname"], a["resnum"], a["chain"])
        by_res.setdefault(key, []).append(a)
    for key, atoms_ in by_res.items():
        resname = key[0]
        if resname not in AROMATIC_RING_ATOMS:
            continue
        needed = AROMATIC_RING_ATOMS[resname]
        coords = [a["xyz"] for a in atoms_ if a["name"] in needed]
        if len(coords) >= 4:
            rings[key] = ring_centroid_normal(coords)
    return rings


def get_fixed_ligand_mol(pdbqt_path, correct_sdf_path):
    docked_pdb = pdbqt_path.replace(".pdbqt", "_docked.pdb")
    os.system(f"obabel -ipdbqt '{pdbqt_path}' -opdb -O '{docked_pdb}' 2>/dev/null")
    docked_mol = Chem.MolFromPDBFile(docked_pdb, removeHs=True)
    template_mol = Chem.MolFromMolFile(correct_sdf_path, removeHs=True)
    if docked_mol is None or template_mol is None:
        return None
    try:
        return AllChem.AssignBondOrdersFromTemplate(template_mol, docked_mol)
    except Exception as e:
        print(f"  [WARN] فشل دمج التركيب مع الوضعية: {e}")
        return None


def get_ligand_aromatic_rings_from_mol(mol):
    rings = []
    if mol is None or mol.GetNumConformers() == 0:
        return rings
    ring_info = mol.GetRingInfo()
    conf = mol.GetConformer()
    for ring in ring_info.AtomRings():
        if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            coords = [np.array(conf.GetAtomPosition(i)) for i in ring]
            rings.append(ring_centroid_normal(coords))
    return rings


def get_ligand_atoms_from_mol(mol):
    atoms = []
    conf = mol.GetConformer()
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        atoms.append({"elem": atom.GetSymbol(), "xyz": np.array([pos.x, pos.y, pos.z])})
    return atoms


def classify_contacts_full(protein_atoms, ligand_atoms, protein_rings, ligand_rings):
    """يرجع قائمة تفصيلية: كل تفاعل واحد لوحده (بدون تجميع)"""
    rows = []

    for res_key, (p_center, p_normal) in protein_rings.items():
        res_label = f"{res_key[0]}{res_key[1]}:{res_key[2]}"
        for l_center, l_normal in ligand_rings:
            d = np.linalg.norm(p_center - l_center)
            if d <= 6.0:
                angle = np.degrees(np.arccos(np.clip(abs(np.dot(p_normal, l_normal)), -1, 1)))
                if angle <= 35:
                    itype = "Pi-Pi Stacked"
                elif angle >= 55:
                    itype = "Pi-Pi T-shaped"
                else:
                    itype = "Pi-Alkyl"
                rows.append({"residue": res_label, "type": itype, "dist": round(d, 2)})

    for l_center, _ in ligand_rings:
        for patom in protein_atoms:
            if patom["resname"] in HYDROPHOBIC_RES and patom["elem"] == "C":
                d = np.linalg.norm(l_center - patom["xyz"])
                if d <= 5.0:
                    res_label = f"{patom['resname']}{patom['resnum']}:{patom['chain']}"
                    rows.append({"residue": res_label, "type": "Pi-Alkyl", "dist": round(d, 2)})

    for latom in ligand_atoms:
        for patom in protein_atoms:
            d = np.linalg.norm(latom["xyz"] - patom["xyz"])
            if d > 4.5:
                continue
            res_label = f"{patom['resname']}{patom['resnum']}:{patom['chain']}"
            itype = None
            if latom["elem"] in ("N", "O") and patom["elem"] in ("N", "O") and d <= 3.5:
                itype = "Conventional H-Bond"
            elif latom["elem"] == "C" and patom["elem"] in ("N", "O") and d <= 4.0:
                itype = "Carbon H-Bond"
            elif latom["elem"] == "C" and patom["elem"] == "C" and patom["resname"] in HYDROPHOBIC_RES:
                itype = "Alkyl"
            else:
                itype = "Van der Waals"
            rows.append({"residue": res_label, "type": itype, "dist": round(d, 2)})

    return rows


# ============ التشغيل على كل المركبات ============
protein_atoms = parse_pdbqt_atoms(protein_file)
protein_rings = get_receptor_aromatic_rings(protein_atoms)

supplementary_rows = []
for label, tokens in COMPOUND_MAP.items():
    sdf_path = find_file(tokens["sdf_token"], "sdf")
    pdbqt_path = find_file(tokens["pdbqt_token"], "pdbqt")
    if sdf_path is None or pdbqt_path is None:
        print(f"[ERROR] ملفات ناقصة للمركب {label}")
        continue

    fixed_mol = get_fixed_ligand_mol(pdbqt_path, sdf_path)
    if fixed_mol is None:
        print(f"[ERROR] فشل دمج التركيب للمركب {label}")
        continue

    energy = get_energy(pdbqt_path)
    ligand_atoms = get_ligand_atoms_from_mol(fixed_mol)
    ligand_rings = get_ligand_aromatic_rings_from_mol(fixed_mol)
    rows = classify_contacts_full(protein_atoms, ligand_atoms, protein_rings, ligand_rings)

    for r in rows:
        supplementary_rows.append({
            "compound": label,
            "energy": energy,
            "residue": r["residue"],
            "type": r["type"],
            "dist": r["dist"],
        })
    print(f"[OK] المركب {label}: {len(rows)} تفاعل تفصيلي")

# ============ بناء ملف Word ============
doc = Document()
doc.add_heading("Supplementary Data: Detailed Ligand-Residue Interaction Table", level=1)

table = doc.add_table(rows=1, cols=5)
table.style = "Table Grid"
headers = ["Compd. No.", "Score (Kcal/mol)", "Type of interaction", "Amino acid residue", "Distance (\u00c5)"]
hdr = table.rows[0].cells
for i, h in enumerate(headers):
    hdr[i].text = h
    for p in hdr[i].paragraphs:
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        for r in p.runs:
            r.font.bold = True
            r.font.size = Pt(10)

for r in supplementary_rows:
    row = table.add_row().cells
    row[0].text = r["compound"]
    row[1].text = f"{r['energy']:.2f}" if not np.isnan(r["energy"]) else "N/A"
    row[2].text = r["type"]
    row[3].text = r["residue"].split(":")[0]
    row[4].text = str(r["dist"])
    for c in row:
        for p in c.paragraphs:
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            for run in p.runs:
                run.font.size = Pt(9)

word_path = "/content/Supplementary_Interaction_Table.docx"
doc.save(word_path)
print(f"\nتم حفظ الملف: {word_path}")
print(f"إجمالي عدد الصفوف: {len(supplementary_rows)}")

from google.colab import files
files.download(word_path)
