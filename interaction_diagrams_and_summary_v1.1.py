import os, glob, shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from rdkit import Chem
from rdkit.Chem import AllChem, rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from PIL import Image as PILImage
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH

# ============================================================
# الإعدادات العامة
# ============================================================
protein_file = "/content/pdrfree.pdbqt"
work_dir = "/content/final_diagrams"
os.makedirs(work_dir, exist_ok=True)

HYDROPHOBIC_RES = {"ALA","VAL","LEU","ILE","MET","PRO","PHE","TRP","CYS","TYR"}
AROMATIC_RING_ATOMS = {
    "PHE": ["CG","CD1","CD2","CE1","CE2","CZ"],
    "TYR": ["CG","CD1","CD2","CE1","CE2","CZ"],
    "HIS": ["CG","ND1","CD2","CE1","NE2"],
    "TRP": ["CD2","CE2","CE3","CZ2","CZ3","CH2"],
}
DS_COLORS = {
    "Conventional H-Bond": "#2ECC71",
    "Carbon H-Bond": "#A8E6A1",
    "Pi-Pi Stacked": "#8E44AD",
    "Pi-Pi T-shaped": "#BB8FCE",
    "Pi-Alkyl": "#F1948A",
    "Alkyl": "#F5B7B1",
    "Van der Waals": "#A9DFBF",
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


# ============================================================
# دوال مساعدة عامة
# ============================================================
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
    """يدمج التركيب الصحيح من ChemDraw مع إحداثيات وضعية الدوكينج الحقيقية"""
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


def classify_contacts(protein_atoms, ligand_atoms, protein_rings, ligand_rings):
    contacts = {}

    def add(res_key, itype, dist):
        c = contacts.setdefault(res_key, {"types": set(), "dist": dist})
        c["types"].add(itype)
        c["dist"] = min(c["dist"], dist)

    for res_key, (p_center, p_normal) in protein_rings.items():
        res_label = f"{res_key[0]}{res_key[1]}:{res_key[2]}"
        for l_center, l_normal in ligand_rings:
            d = np.linalg.norm(p_center - l_center)
            if d <= 6.0:
                angle = np.degrees(np.arccos(np.clip(abs(np.dot(p_normal, l_normal)), -1, 1)))
                if angle <= 35:
                    add(res_label, "Pi-Pi Stacked", d)
                elif angle >= 55:
                    add(res_label, "Pi-Pi T-shaped", d)
                else:
                    add(res_label, "Pi-Alkyl", d)

    for l_center, _ in ligand_rings:
        for patom in protein_atoms:
            if patom["resname"] in HYDROPHOBIC_RES and patom["elem"] == "C":
                d = np.linalg.norm(l_center - patom["xyz"])
                if d <= 5.0:
                    res_label = f"{patom['resname']}{patom['resnum']}:{patom['chain']}"
                    add(res_label, "Pi-Alkyl", d)

    for latom in ligand_atoms:
        for patom in protein_atoms:
            d = np.linalg.norm(latom["xyz"] - patom["xyz"])
            if d > 4.5:
                continue
            res_label = f"{patom['resname']}{patom['resnum']}:{patom['chain']}"
            if latom["elem"] in ("N", "O") and patom["elem"] in ("N", "O") and d <= 3.5:
                add(res_label, "Conventional H-Bond", d)
            elif latom["elem"] == "C" and patom["elem"] in ("N", "O") and d <= 4.0:
                add(res_label, "Carbon H-Bond", d)
            elif latom["elem"] == "C" and patom["elem"] == "C" and patom["resname"] in HYDROPHOBIC_RES:
                add(res_label, "Alkyl", d)
            else:
                add(res_label, "Van der Waals", d)
    return contacts


def draw_ds_style_diagram(label, mol, contacts, energy, save_path):
    mol_2d = Chem.Mol(mol)
    rdCoordGen.AddCoords(mol_2d)

    drawer = rdMolDraw2D.MolDraw2DCairo(500, 500)
    drawer.drawOptions().bondLineWidth = 2
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol_2d)
    drawer.FinishDrawing()
    temp_png = save_path.replace(".png", "_struct_temp.png")
    with open(temp_png, "wb") as fh:
        fh.write(drawer.GetDrawingText())
    mol_img = PILImage.open(temp_png)

    fig, ax = plt.subplots(figsize=(9, 9))
    ax.set_xlim(-12, 12)
    ax.set_ylim(-12, 12)
    ax.axis("off")

    image_box = OffsetImage(mol_img, zoom=0.55)
    ab = AnnotationBbox(image_box, (0, 0), frameon=False, zorder=2)
    ax.add_artist(ab)

    n = max(len(contacts), 1)
    for i, (res, info) in enumerate(contacts.items()):
        angle = 2 * np.pi * i / n
        x, y = 9.5 * np.cos(angle), 9.5 * np.sin(angle)
        main_type = sorted(info["types"])[0]
        color = DS_COLORS.get(main_type, "#BDC3C7")
        linestyle = "--" if ("Pi" in main_type or "Alkyl" in main_type) else ":"
        ax.plot([3.2 * np.cos(angle), x], [3.2 * np.sin(angle), y],
                color=color, linewidth=1.6, linestyle=linestyle, zorder=1)
        ax.add_patch(plt.Circle((x, y), 0.85, color=color, alpha=0.55, zorder=3))
        residue_name = res.split(":")[0]
        ax.text(x, y + 0.15, residue_name[:3], ha="center", va="center",
                fontsize=9, fontweight="bold", zorder=4)
        ax.text(x, y - 0.25, residue_name[3:], ha="center", va="center", fontsize=8, zorder=4)

    used_types = set()
    for info in contacts.values():
        used_types.update(info["types"])
    for t in sorted(used_types):
        ax.plot([], [], color=DS_COLORS.get(t, "#BDC3C7"), linewidth=3, label=t)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.05), ncol=3, fontsize=8, framealpha=0.9)

    title = f"Compound {label}"
    if not np.isnan(energy):
        title += f"  (\u0394G = {energy:.2f} kcal/mol)"
    ax.set_title(title, fontsize=13, fontweight="bold")

    plt.tight_layout()
    plt.savefig(save_path, dpi=220, bbox_inches="tight")
    plt.show()
    plt.close(fig)
    os.remove(temp_png)


def describe_ligand_moiety(mol, atom_idx):
    atom = mol.GetAtomWithIdx(atom_idx)
    symbol = atom.GetSymbol()

    if atom.GetIsAromatic():
        ring_info = mol.GetRingInfo()
        for ring in ring_info.AtomRings():
            if atom_idx in ring and len(ring) == 6:
                return "Phenyl/aromatic ring"
        return "Aromatic ring atom"

    if symbol == "O":
        for n in atom.GetNeighbors():
            bond = mol.GetBondBetweenAtoms(atom_idx, n.GetIdx())
            if bond is not None and bond.GetBondTypeAsDouble() == 2.0:
                return "Carbonyl oxygen (C=O)"
        if atom.GetTotalNumHs() > 0:
            return "Hydroxyl group (OH)"
        return "Ether/ester oxygen"

    if symbol == "N":
        if atom.GetTotalNumHs() >= 1:
            return "NH group"
        return "Nitrogen atom"

    if symbol == "C":
        n_h = atom.GetTotalNumHs()
        if n_h == 3:
            return "CH3 group"
        if n_h == 2:
            return "CH2 group"
        if n_h == 1:
            return "CH group"
        return "Carbon atom"

    if symbol in ("F", "Cl", "Br", "I"):
        return f"Halogen ({symbol})"

    return f"{symbol} atom"


def build_detailed_rows(mol, protein_atoms, hbond_cut=3.5, carbon_hbond_cut=4.0, hydrophobic_cut=4.5):
    rows = []
    conf = mol.GetConformer()
    for latom_idx in range(mol.GetNumAtoms()):
        l_elem = mol.GetAtomWithIdx(latom_idx).GetSymbol()
        l_xyz = np.array(conf.GetAtomPosition(latom_idx))
        for patom in protein_atoms:
            d = np.linalg.norm(l_xyz - patom["xyz"])
            if d > hydrophobic_cut:
                continue
            res_label = f"{patom['resname']}{patom['resnum']}"
            itype = None
            if l_elem in ("N", "O") and patom["elem"] in ("N", "O") and d <= hbond_cut:
                itype = "Conventional hydrogen bond"
            elif l_elem == "C" and patom["elem"] in ("N", "O") and d <= carbon_hbond_cut:
                itype = "Carbon hydrogen bond"
            elif l_elem == "C" and patom["elem"] == "C" and patom["resname"] in HYDROPHOBIC_RES:
                itype = "Hydrophobic (Alkyl)"
            if itype:
                rows.append({"residue": res_label, "interaction": itype, "dist": round(d, 2)})
    return rows


# ============================================================
# التشغيل الرئيسي: مركب واحد -> رسمة + بيانات الجدول، لكل المركبات
# ============================================================
protein_atoms = parse_pdbqt_atoms(protein_file)
protein_rings = get_receptor_aromatic_rings(protein_atoms)
print(f"عدد ذرات البروتين: {len(protein_atoms)} | عدد الحلقات الأروماتية: {len(protein_rings)}")

all_compound_data = []
success_count = 0

for label, tokens in COMPOUND_MAP.items():
    print(f"\n--- المركب {label} ---")
    sdf_path = find_file(tokens["sdf_token"], "sdf")
    pdbqt_path = find_file(tokens["pdbqt_token"], "pdbqt")

    if sdf_path is None or pdbqt_path is None:
        print(f"  [ERROR] لم يتم العثور على الملفات: sdf={sdf_path}, pdbqt={pdbqt_path}")
        continue

    fixed_mol = get_fixed_ligand_mol(pdbqt_path, sdf_path)
    if fixed_mol is None:
        print(f"  [ERROR] فشل دمج التركيب مع الوضعية للمركب {label}")
        continue

    energy = get_energy(pdbqt_path)
    ligand_atoms = get_ligand_atoms_from_mol(fixed_mol)
    ligand_rings = get_ligand_aromatic_rings_from_mol(fixed_mol)
    contacts = classify_contacts(protein_atoms, ligand_atoms, protein_rings, ligand_rings)

    save_path = f"{work_dir}/{label}.png"
    try:
        draw_ds_style_diagram(label, fixed_mol, contacts, energy, save_path)
        success_count += 1
        print(f"  [OK] تم إنشاء الرسمة، عدد التفاعلات: {len(contacts)}")
    except Exception as e:
        print(f"  [ERROR] فشل رسم المركب {label}: {e}")

    detailed_rows = build_detailed_rows(fixed_mol, protein_atoms)
    all_compound_data.append({"label": label, "energy": energy, "rows": detailed_rows})

print(f"\nإجمالي الصور الناجحة: {success_count} / {len(COMPOUND_MAP)}")

# ============================================================
# بناء جدول Word (صف واحد لكل نوع تفاعل، خانة مدموجة للمركب)
# ============================================================
doc = Document()
doc.add_heading("Molecular Docking Interaction Results", level=1)

table = doc.add_table(rows=1, cols=4)
table.style = "Table Grid"
hdr = table.rows[0].cells
headers = ["Compd. No.", "Score\n(Kcal/mol)", "Type of interaction", "Amino acid residues"]
for i, h in enumerate(headers):
    hdr[i].text = h
    for p in hdr[i].paragraphs:
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        for r in p.runs:
            r.font.bold = True
            r.font.size = Pt(10)

for compound in all_compound_data:
    rows = compound["rows"]
    start_row_idx = len(table.rows)

    grouped = {}
    for r in rows:
        grouped.setdefault(r["interaction"], []).append(r["residue"])
    for itype in grouped:
        grouped[itype] = sorted(set(grouped[itype]))

    if not grouped:
        row = table.add_row().cells
        row[0].text = compound["label"]
        row[1].text = "-"
        row[2].text = "-"
        row[3].text = "No interactions detected"
    else:
        for itype, residues in grouped.items():
            row = table.add_row().cells
            row[0].text = ""
            row[1].text = ""
            row[2].text = itype
            row[3].text = ", ".join(residues)
            for c in row:
                for p in c.paragraphs:
                    for run in p.runs:
                        run.font.size = Pt(9)

    end_row_idx = len(table.rows) - 1
    energy_val = compound["energy"]
    energy_str = f"{energy_val:.2f}" if not np.isnan(energy_val) else "N/A"
    table.cell(start_row_idx, 0).text = compound["label"]
    table.cell(start_row_idx, 1).text = energy_str

    if end_row_idx > start_row_idx:
        table.cell(start_row_idx, 0).merge(table.cell(end_row_idx, 0))
        table.cell(start_row_idx, 1).merge(table.cell(end_row_idx, 1))

word_path = "/content/Docking_Interaction_Table.docx"
doc.save(word_path)
print(f"تم حفظ ملف Word: {word_path}")

# ============================================================
# هيت ماب لطاقة الارتباط فقط
# ============================================================
df_energy = pd.DataFrame([{"Compound": c["label"], "Binding Energy": c["energy"]}
                          for c in all_compound_data])

order = [k for k in COMPOUND_MAP.keys() if k in df_energy["Compound"].values]
df_energy["Compound"] = pd.Categorical(df_energy["Compound"], categories=order, ordered=True)
df_energy = df_energy.sort_values("Compound").set_index("Compound")

plt.figure(figsize=(4, max(5, len(df_energy) * 0.5)))
sns.heatmap(df_energy[["Binding Energy"]], annot=True, fmt=".2f", cmap="RdYlGn_r",
            linewidths=0.7, cbar_kws={"label": "Binding Energy (kcal/mol)"})
plt.title("Binding Energy per Compound")
plt.ylabel("Compound")
plt.xlabel("")
plt.tight_layout()
heatmap_path = "/content/binding_energy_heatmap.png"
plt.savefig(heatmap_path, dpi=200, bbox_inches="tight")
plt.show()

doc.add_page_break()
doc.add_heading("Binding Energy Heatmap", level=2)
doc.add_picture(heatmap_path, width=Inches(4))
doc.save(word_path)
print(f"تم تحديث ملف Word ليشمل الهيت ماب: {word_path}")

# ============================================================
# تحميل كل النواتج (الصور + ملف الوورد + صورة الهيت ماب)
# ============================================================
shutil.make_archive(work_dir, 'zip', work_dir)

from google.colab import files
files.download(f"{work_dir}.zip")
files.download(word_path)
files.download(heatmap_path)
