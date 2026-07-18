"""
protein_ligand_interaction_classifier.py

Geometric Classification of Protein-Ligand Non-Covalent Interactions
from AutoDock Vina Docking Poses (PDBQT format).

------------------------------------------------------------------------------
DESCRIPTION
------------------------------------------------------------------------------
This script performs an in-house geometric analysis of non-covalent
interactions between a set of docked small-molecule ligands (in PDBQT format,
as output by AutoDock Vina / PyRx) and a target protein receptor (PDBQT
format, ligand-free).

For each docked pose, the script:
    1. Parses atomic coordinates directly from the PDBQT files.
    2. Detects aromatic ring systems in both the receptor (canonical
       aromatic residues: PHE, TYR, HIS, TRP) and the ligand (via RDKit).
    3. Classifies non-covalent contacts between ligand and receptor atoms
       into the following categories, based on distance and (for ring-based
       interactions) angular criteria between ring-plane normal vectors:
            - Conventional hydrogen bond   (polar-polar, d <= 3.5 A)
            - Carbon-hydrogen bond         (ligand C - receptor N/O, d <= 4.0 A)
            - Alkyl interaction            (C-C, receptor residue hydrophobic, d <= 4.5 A)
            - Pi-Alkyl interaction         (ligand aromatic ring - hydrophobic
                                             side chain / non-coplanar receptor ring)
            - Pi-Pi stacked                (ring-ring, interplanar angle <= 35 deg)
            - Pi-Pi T-shaped               (ring-ring, interplanar angle >= 55 deg)
            - Van der Waals contact        (any other atom pair, d <= 4.5 A)
    4. Extracts the Vina binding affinity (kcal/mol) reported in each PDBQT
       pose file (REMARK VINA RESULT line).
    5. Generates a 2D interaction diagram per compound (ligand structure
       rendered with RDKit, surrounded by colour-coded interacting residues).
    6. Produces a per-compound summary table and a compact interaction-type
       heatmap.
    7. Exports a formatted Word (.docx) report containing the summary table
       and heatmap.

------------------------------------------------------------------------------
IMPORTANT METHODOLOGICAL NOTE
------------------------------------------------------------------------------
This script implements a custom, distance/angle-based geometric heuristic and
is NOT a validated, peer-reviewed interaction-profiling tool. It is intended
as a fast, transparent, and fully reproducible supplementary analysis. For
the primary, citable interaction analysis, results should be cross-validated
against an established tool such as:

    - PLIP (Protein-Ligand Interaction Profiler):
      Adasme MF, Linnemann KL, Bolz SN, et al. "PLIP 2021: expanding the
      scope of the protein-ligand interaction profiler to DNA and RNA."
      Nucleic Acids Res. 2021;49(W1):W530-W534.
      https://doi.org/10.1093/nar/gkab294

    - PoseView:
      Stierand K, Rarey M. "Drawing the PDB: Protein-ligand complexes in
      two dimensions." ACS Med Chem Lett. 2010;1(9):540-545.
      https://doi.org/10.1021/ml100164p

The distance and angle cutoffs used below follow common conventions in the
molecular recognition literature (e.g., hydrogen bond donor-acceptor
distance <= 3.5 A) but are heuristic thresholds rather than a fitted or
benchmarked statistical model. Users adapting this script for their own
systems should review and, if necessary, adjust these cutoffs
(see the CONFIGURATION section below) to match the specifics of their
target and should explicitly state in their Methods section that
classification was performed by this custom script.

------------------------------------------------------------------------------
DEPENDENCIES
------------------------------------------------------------------------------
    - Open Babel (command-line `obabel`)
        O'Boyle NM, Banck M, James CA, et al. "Open Babel: An open chemical
        toolbox." J Cheminform. 2011;3:33. https://doi.org/10.1186/1758-2946-3-33
    - RDKit (https://www.rdkit.org)
    - numpy, pandas, matplotlib, seaborn
    - python-docx (Word report generation)

------------------------------------------------------------------------------
USAGE
------------------------------------------------------------------------------
    python protein_ligand_interaction_classifier.py \\
        --protein receptor.pdbqt \\
        --ligands_dir ./docked_poses \\
        --outdir ./results

Where `--ligands_dir` contains one PDBQT file per docked compound (as output
by AutoDock Vina / PyRx), each containing a `REMARK VINA RESULT:` line with
the binding affinity of the top-ranked pose.

------------------------------------------------------------------------------
LICENSE
------------------------------------------------------------------------------
Released under the MIT License. See LICENSE file for details.
"""

import os
import re
import glob
import shutil
import argparse
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from PIL import Image as PILImage

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

from docx import Document
from docx.shared import Inches, Pt


# ==============================================================================
# CONFIGURATION — adjust cutoffs here if adapting this script to another system
# ==============================================================================

HYDROPHOBIC_RESIDUES = {
    "ALA", "VAL", "LEU", "ILE", "MET", "PRO", "PHE", "TRP", "CYS", "TYR"
}

AROMATIC_RING_ATOMS = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
    "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
}

CUTOFFS = {
    "hydrogen_bond_max_dist": 3.5,      # Angstrom, polar-polar
    "carbon_hbond_max_dist": 4.0,       # Angstrom, ligand C - receptor N/O
    "alkyl_max_dist": 4.5,              # Angstrom, C-C hydrophobic contact
    "van_der_waals_max_dist": 4.5,      # Angstrom, generic fallback contact
    "ring_ring_max_dist": 6.0,          # Angstrom, ring centroid to centroid
    "ring_hydrophobic_max_dist": 5.0,   # Angstrom, ligand ring to receptor C
    "pi_stacked_max_angle": 35.0,       # degrees, near-parallel rings
    "pi_t_shaped_min_angle": 55.0,      # degrees, near-perpendicular rings
}

INTERACTION_TYPES_ORDER = [
    "Conventional H-Bond",
    "Carbon H-Bond",
    "Pi-Pi Stacked",
    "Pi-Pi T-shaped",
    "Pi-Alkyl",
    "Alkyl",
    "Van der Waals",
]

INTERACTION_COLORS = {
    "Conventional H-Bond": "#2ECC71",
    "Carbon H-Bond": "#A8E6A1",
    "Pi-Pi Stacked": "#8E44AD",
    "Pi-Pi T-shaped": "#BB8FCE",
    "Pi-Alkyl": "#F1948A",
    "Alkyl": "#F5B7B1",
    "Van der Waals": "#A9DFBF",
}


# ==============================================================================
# PDBQT PARSING
# ==============================================================================

def parse_pdbqt_atoms(path: str) -> List[Dict]:
    """
    Parse ATOM/HETATM records from a PDBQT file.

    Returns a list of dictionaries, one per atom, with keys:
        name, elem, xyz (numpy array), resname, resnum, chain
    """
    atoms = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    name = line[12:16].strip()
                    resname = line[17:20].strip()
                    resnum = line[22:26].strip()
                    chain = line[21].strip()
                    element = line[76:78].strip() or name[0]
                    atoms.append({
                        "name": name, "elem": element,
                        "xyz": np.array([x, y, z]),
                        "resname": resname, "resnum": resnum, "chain": chain,
                    })
                except (ValueError, IndexError):
                    continue
    return atoms


def get_vina_binding_energy(pdbqt_path: str) -> float:
    """
    Extract the top-pose binding affinity (kcal/mol) from a Vina PDBQT
    output file, i.e. the value on the first `REMARK VINA RESULT:` line.
    """
    with open(pdbqt_path) as fh:
        for line in fh:
            if "VINA RESULT" in line:
                return float(line.split()[3])
    return float("nan")


def get_compound_label(filename: str) -> str:
    """
    Derive a clean compound label from a PDBQT filename.

    Files beginning with a number are labelled by that number; a file
    beginning with 'dru' (reference/co-crystallized drug) is labelled
    'Reference'. Adjust this regex to match your own naming convention.
    """
    base = os.path.basename(filename)
    match = re.match(r"^(dru|\d+)", base, re.IGNORECASE)
    if match:
        token = match.group(1)
        return "Reference" if token.lower() == "dru" else token
    return os.path.splitext(base)[0]


# ==============================================================================
# AROMATIC RING GEOMETRY
# ==============================================================================

def ring_centroid_and_normal(coords: List[np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute the centroid and plane-normal vector of a ring given its
    constituent atom coordinates, via singular value decomposition.
    """
    coords = np.array(coords)
    centroid = coords.mean(axis=0)
    _, _, vh = np.linalg.svd(coords - centroid)
    normal = vh[2]
    return centroid, normal


def get_receptor_aromatic_rings(protein_atoms: List[Dict]) -> Dict[Tuple, Tuple]:
    """
    Identify aromatic ring systems (PHE, TYR, HIS, TRP) in the receptor
    and return their centroid/normal, keyed by (resname, resnum, chain).
    """
    rings = {}
    residues: Dict[Tuple, List[Dict]] = {}
    for atom in protein_atoms:
        key = (atom["resname"], atom["resnum"], atom["chain"])
        residues.setdefault(key, []).append(atom)

    for key, atoms in residues.items():
        resname = key[0]
        if resname not in AROMATIC_RING_ATOMS:
            continue
        required_names = AROMATIC_RING_ATOMS[resname]
        ring_coords = [a["xyz"] for a in atoms if a["name"] in required_names]
        if len(ring_coords) >= 4:
            rings[key] = ring_centroid_and_normal(ring_coords)
    return rings


def get_ligand_aromatic_rings(sdf_path: str) -> List[Tuple]:
    """
    Identify aromatic rings in the ligand (via RDKit) and return their
    centroid/normal vectors. Sanitization is relaxed to tolerate imperfect
    bond-order perception during PDBQT -> SDF conversion.
    """
    mol = Chem.MolFromMolFile(sdf_path, removeHs=False, sanitize=False)
    if mol is None:
        return []
    try:
        Chem.SanitizeMol(
            mol,
            sanitizeOps=Chem.SANITIZE_ALL ^ Chem.SANITIZE_KEKULIZE ^ Chem.SANITIZE_PROPERTIES,
        )
    except Exception:
        return []

    rings = []
    ring_info = mol.GetRingInfo()
    conformer = mol.GetConformer()
    for ring in ring_info.AtomRings():
        try:
            if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                coords = [np.array(conformer.GetAtomPosition(i)) for i in ring]
                rings.append(ring_centroid_and_normal(coords))
        except Exception:
            continue
    return rings


# ==============================================================================
# INTERACTION CLASSIFICATION
# ==============================================================================

def classify_interactions(
    protein_atoms: List[Dict],
    ligand_atoms: List[Dict],
    protein_rings: Dict[Tuple, Tuple],
    ligand_rings: List[Tuple],
) -> Dict[str, Dict]:
    """
    Classify non-covalent interactions between a docked ligand pose and the
    receptor, using the distance/angle cutoffs defined in CUTOFFS.

    Returns a dictionary keyed by receptor residue label
    (e.g. "PHE120:A"), each mapping to {"types": set(...), "dist": float}
    (the minimum contact distance observed for that residue).
    """
    contacts: Dict[str, Dict] = {}

    def register(residue_label: str, interaction_type: str, distance: float) -> None:
        entry = contacts.setdefault(residue_label, {"types": set(), "dist": distance})
        entry["types"].add(interaction_type)
        entry["dist"] = min(entry["dist"], distance)

    # --- Ring-ring interactions (Pi-Pi stacked / T-shaped / Pi-Alkyl) -------
    for res_key, (p_centroid, p_normal) in protein_rings.items():
        residue_label = f"{res_key[0]}{res_key[1]}:{res_key[2]}"
        for l_centroid, l_normal in ligand_rings:
            distance = np.linalg.norm(p_centroid - l_centroid)
            if distance <= CUTOFFS["ring_ring_max_dist"]:
                cos_angle = np.clip(abs(np.dot(p_normal, l_normal)), -1, 1)
                angle = np.degrees(np.arccos(cos_angle))
                if angle <= CUTOFFS["pi_stacked_max_angle"]:
                    register(residue_label, "Pi-Pi Stacked", distance)
                elif angle >= CUTOFFS["pi_t_shaped_min_angle"]:
                    register(residue_label, "Pi-Pi T-shaped", distance)
                else:
                    register(residue_label, "Pi-Alkyl", distance)

    # --- Ligand aromatic ring to receptor hydrophobic side chain (Pi-Alkyl) -
    for l_centroid, _ in ligand_rings:
        for atom in protein_atoms:
            if atom["resname"] in HYDROPHOBIC_RESIDUES and atom["elem"] == "C":
                distance = np.linalg.norm(l_centroid - atom["xyz"])
                if distance <= CUTOFFS["ring_hydrophobic_max_dist"]:
                    residue_label = f"{atom['resname']}{atom['resnum']}:{atom['chain']}"
                    register(residue_label, "Pi-Alkyl", distance)

    # --- Atom-atom contacts (H-bonds, carbon H-bonds, alkyl, van der Waals) -
    for l_atom in ligand_atoms:
        for p_atom in protein_atoms:
            distance = np.linalg.norm(l_atom["xyz"] - p_atom["xyz"])
            if distance > CUTOFFS["van_der_waals_max_dist"]:
                continue
            residue_label = f"{p_atom['resname']}{p_atom['resnum']}:{p_atom['chain']}"

            if (l_atom["elem"] in ("N", "O") and p_atom["elem"] in ("N", "O")
                    and distance <= CUTOFFS["hydrogen_bond_max_dist"]):
                register(residue_label, "Conventional H-Bond", distance)
            elif (l_atom["elem"] == "C" and p_atom["elem"] in ("N", "O")
                    and distance <= CUTOFFS["carbon_hbond_max_dist"]):
                register(residue_label, "Carbon H-Bond", distance)
            elif (l_atom["elem"] == "C" and p_atom["elem"] == "C"
                    and p_atom["resname"] in HYDROPHOBIC_RESIDUES
                    and distance <= CUTOFFS["alkyl_max_dist"]):
                register(residue_label, "Alkyl", distance)
            else:
                register(residue_label, "Van der Waals", distance)

    return contacts


# ==============================================================================
# VISUALIZATION
# ==============================================================================

def render_interaction_diagram(
    compound_label: str,
    ligand_sdf_path: str,
    contacts: Dict[str, Dict],
    binding_energy: float,
    output_path: str,
) -> bool:
    """
    Render a 2D interaction diagram: the ligand's 2D chemical structure
    (via RDKit) surrounded by colour-coded interacting residues, connected
    by lines whose colour indicates the interaction type.

    Returns True on success, False if the ligand structure could not be
    parsed or rendered.
    """
    mol = Chem.MolFromMolFile(ligand_sdf_path, removeHs=True, sanitize=False)
    if mol is None:
        print(f"[WARN] Could not read ligand structure for compound {compound_label}")
        return False
    try:
        Chem.SanitizeMol(
            mol,
            sanitizeOps=Chem.SANITIZE_ALL ^ Chem.SANITIZE_KEKULIZE ^ Chem.SANITIZE_PROPERTIES,
        )
    except Exception as exc:
        print(f"[WARN] Partial sanitization for {compound_label}: {exc}")

    try:
        AllChem.Compute2DCoords(mol)
    except Exception as exc:
        print(f"[ERROR] 2D coordinate generation failed for {compound_label}: {exc}")
        return False

    drawer = rdMolDraw2D.MolDraw2DCairo(500, 500)
    drawer.drawOptions().bondLineWidth = 2
    try:
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    except Exception as exc:
        print(f"[ERROR] Structure rendering failed for {compound_label}: {exc}")
        return False
    drawer.FinishDrawing()

    temp_png = output_path.replace(".png", "_structure_temp.png")
    with open(temp_png, "wb") as fh:
        fh.write(drawer.GetDrawingText())
    structure_image = PILImage.open(temp_png)

    fig, ax = plt.subplots(figsize=(9, 9))
    ax.set_xlim(-12, 12)
    ax.set_ylim(-12, 12)
    ax.axis("off")

    image_box = OffsetImage(structure_image, zoom=0.55)
    annotation = AnnotationBbox(image_box, (0, 0), frameon=False, zorder=2)
    ax.add_artist(annotation)

    n_residues = max(len(contacts), 1)
    for i, (residue, info) in enumerate(contacts.items()):
        angle = 2 * np.pi * i / n_residues
        x, y = 9.5 * np.cos(angle), 9.5 * np.sin(angle)
        primary_type = sorted(info["types"])[0]
        color = INTERACTION_COLORS.get(primary_type, "#BDC3C7")
        linestyle = "--" if ("Pi" in primary_type or "Alkyl" in primary_type) else ":"

        ax.plot([3.2 * np.cos(angle), x], [3.2 * np.sin(angle), y],
                color=color, linewidth=1.6, linestyle=linestyle, zorder=1)
        ax.add_patch(plt.Circle((x, y), 0.85, color=color, alpha=0.55, zorder=3))

        residue_name = residue.split(":")[0]
        ax.text(x, y + 0.15, residue_name[:3], ha="center", va="center",
                fontsize=9, fontweight="bold", zorder=4)
        ax.text(x, y - 0.25, residue_name[3:], ha="center", va="center",
                fontsize=8, zorder=4)

    used_types = set()
    for info in contacts.values():
        used_types.update(info["types"])
    for interaction_type in sorted(used_types):
        ax.plot([], [], color=INTERACTION_COLORS.get(interaction_type, "#BDC3C7"),
                linewidth=3, label=interaction_type)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.05), ncol=3,
              fontsize=8, framealpha=0.9)

    title = f"Compound {compound_label}"
    if not np.isnan(binding_energy):
        title += f"  (\u0394G = {binding_energy:.2f} kcal/mol)"
    ax.set_title(title, fontsize=13, fontweight="bold")

    plt.tight_layout()
    plt.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    os.remove(temp_png)
    return True


# ==============================================================================
# REPORTING (summary table, heatmap, Word document)
# ==============================================================================

def build_summary_table(
    per_compound_contacts: Dict[str, Dict],
    per_compound_energy: Dict[str, float],
    compound_order: List[str],
) -> pd.DataFrame:
    """
    Build a one-row-per-compound summary table: binding energy plus, for
    each interaction type, the (de-duplicated) list of residues involved.
    """
    rows = []
    for label in compound_order:
        contacts = per_compound_contacts.get(label, {})
        residues_by_type = {t: [] for t in INTERACTION_TYPES_ORDER}
        for residue, info in contacts.items():
            for interaction_type in info["types"]:
                if interaction_type in residues_by_type:
                    residues_by_type[interaction_type].append(residue.split(":")[0])

        row = {
            "Compound": label,
            "Binding_Energy_kcal_mol": per_compound_energy.get(label, float("nan")),
        }
        for interaction_type in INTERACTION_TYPES_ORDER:
            unique_residues = sorted(set(residues_by_type[interaction_type]))
            row[interaction_type] = ", ".join(unique_residues) if unique_residues else "-"
            row[f"{interaction_type}_count"] = len(unique_residues)
        rows.append(row)

    return pd.DataFrame(rows)


def plot_interaction_heatmap(df_summary: pd.DataFrame, output_path: str) -> None:
    """
    Render a compact heatmap: compounds (rows) x interaction types
    (columns), coloured by the number of distinct residues involved.
    """
    heatmap_data = df_summary.set_index("Compound")[
        [f"{t}_count" for t in INTERACTION_TYPES_ORDER]
    ]
    heatmap_data.columns = INTERACTION_TYPES_ORDER

    plt.figure(figsize=(9, max(5, len(heatmap_data) * 0.5)))
    sns.heatmap(heatmap_data, annot=True, fmt="g", cmap="YlOrRd", linewidths=0.7,
                cbar_kws={"label": "Number of distinct residues"})
    plt.title("Interaction-Type Summary per Compound")
    plt.xlabel("Interaction Type")
    plt.ylabel("Compound")
    plt.xticks(rotation=30, ha="right")
    plt.tight_layout()
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()


def write_word_report(df_summary: pd.DataFrame, heatmap_path: str, output_path: str) -> None:
    """
    Assemble a Word (.docx) report containing the per-compound summary
    table and the interaction-type heatmap.
    """
    document = Document()
    document.add_heading("Protein-Ligand Interaction Summary Report", level=1)

    document.add_heading("1. Compound Interaction Summary", level=2)
    columns = ["Compound", "Binding Energy (kcal/mol)"] + INTERACTION_TYPES_ORDER
    table = document.add_table(rows=1, cols=len(columns))
    table.style = "Light Grid Accent 1"
    header_cells = table.rows[0].cells
    for i, column_name in enumerate(columns):
        header_cells[i].text = column_name
        run = header_cells[i].paragraphs[0].runs[0]
        run.font.size = Pt(8)
        run.font.bold = True

    for _, row in df_summary.iterrows():
        cells = table.add_row().cells
        cells[0].text = str(row["Compound"])
        cells[1].text = f"{row['Binding_Energy_kcal_mol']:.2f}" \
            if not np.isnan(row["Binding_Energy_kcal_mol"]) else "N/A"
        for i, interaction_type in enumerate(INTERACTION_TYPES_ORDER):
            cells[2 + i].text = str(row[interaction_type])
            for paragraph in cells[2 + i].paragraphs:
                for run in paragraph.runs:
                    run.font.size = Pt(8)

    document.add_page_break()
    document.add_heading("2. Interaction-Type Heatmap", level=2)
    document.add_picture(heatmap_path, width=Inches(6.5))

    document.save(output_path)


# ==============================================================================
# MAIN PIPELINE
# ==============================================================================

def run_pipeline(protein_pdbqt: str, ligands_dir: str, outdir: str) -> None:
    os.makedirs(outdir, exist_ok=True)
    sdf_dir = os.path.join(outdir, "ligand_sdf")
    diagrams_dir = os.path.join(outdir, "interaction_diagrams")
    os.makedirs(sdf_dir, exist_ok=True)
    os.makedirs(diagrams_dir, exist_ok=True)

    protein_atoms = parse_pdbqt_atoms(protein_pdbqt)
    protein_rings = get_receptor_aromatic_rings(protein_atoms)
    print(f"Receptor atoms: {len(protein_atoms)} | Aromatic ring systems detected: {len(protein_rings)}")

    ligand_files = sorted(
        glob.glob(os.path.join(ligands_dir, "*.pdbqt")),
        key=lambda f: (
            get_compound_label(f) == "Reference",
            int(get_compound_label(f)) if get_compound_label(f).isdigit() else 999,
        ),
    )

    per_compound_contacts: Dict[str, Dict] = {}
    per_compound_energy: Dict[str, float] = {}
    compound_order: List[str] = []

    for ligand_pdbqt in ligand_files:
        label = get_compound_label(ligand_pdbqt)
        compound_order.append(label)

        sdf_path = os.path.join(sdf_dir, f"{label}.sdf")
        os.system(f"obabel -ipdbqt '{ligand_pdbqt}' -osdf -O '{sdf_path}' 2>/dev/null")

        ligand_atoms = parse_pdbqt_atoms(ligand_pdbqt)
        ligand_rings = get_ligand_aromatic_rings(sdf_path)
        binding_energy = get_vina_binding_energy(ligand_pdbqt)

        contacts = classify_interactions(protein_atoms, ligand_atoms, protein_rings, ligand_rings)
        per_compound_contacts[label] = contacts
        per_compound_energy[label] = binding_energy

        diagram_path = os.path.join(diagrams_dir, f"{label}.png")
        success = render_interaction_diagram(label, sdf_path, contacts, binding_energy, diagram_path)
        status = "OK" if success else "FAILED"
        print(f"[{status}] Compound {label}: {len(contacts)} interacting residues, "
              f"binding energy = {binding_energy:.2f} kcal/mol")

    df_summary = build_summary_table(per_compound_contacts, per_compound_energy, compound_order)
    summary_csv_path = os.path.join(outdir, "interaction_summary.csv")
    df_summary.to_csv(summary_csv_path, index=False)
    print(f"Summary table written to: {summary_csv_path}")

    heatmap_path = os.path.join(outdir, "interaction_heatmap.png")
    plot_interaction_heatmap(df_summary, heatmap_path)
    print(f"Heatmap written to: {heatmap_path}")

    report_path = os.path.join(outdir, "Interaction_Report.docx")
    write_word_report(df_summary, heatmap_path, report_path)
    print(f"Word report written to: {report_path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Geometric classification of protein-ligand interactions "
                    "from AutoDock Vina PDBQT docking poses."
    )
    parser.add_argument("--protein", required=True,
                        help="Path to the ligand-free receptor PDBQT file.")
    parser.add_argument("--ligands_dir", required=True,
                        help="Directory containing one PDBQT file per docked compound.")
    parser.add_argument("--outdir", default="./results",
                        help="Output directory for diagrams, tables, and the Word report.")
    args = parser.parse_args()

    run_pipeline(args.protein, args.ligands_dir, args.outdir)


if __name__ == "__main__":
    main()
