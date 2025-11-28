#!/usr/bin/env python3
"""
Compute backbone RMSD vs model_0 for AlphaFold models in each variant folder,
plot the values, and print average RMSD.

Requirements:
    pip install biopython matplotlib
"""

import os
import re
import sys
import matplotlib.pyplot as plt
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import Superimposer
from Bio.PDB.Polypeptide import is_aa


def get_backbone_atoms(model):
    """Extract backbone atoms (N, CA, C, O)."""
    backbone = []
    for chain in model:
        for residue in chain:
            if not is_aa(residue, standard=False):
                continue
            for atom_name in ("N", "CA", "C", "O"):
                if atom_name in residue:
                    backbone.append(residue[atom_name])
    return backbone


def get_variant_name_from_files(filenames):
    for fn in filenames:
        m = re.match(r"fold_(.+?)_model_\d+\.cif$", fn)
        if m:
            return m.group(1)
    return None


def choose_reference_model(files):
    """Prefer model_0; otherwise use first sorted file."""
    for f in files:
        if re.search(r"model_0\.cif$", f):
            return f
    return sorted(files)[0]


def process_variant_folder(folder_path):
    parser = MMCIFParser(QUIET=True)

    cif_files = [f for f in os.listdir(folder_path) if f.endswith(".cif")]
    if len(cif_files) < 2:
        return

    cif_files.sort()
    variant_name = get_variant_name_from_files(cif_files)
    if variant_name is None:
        variant_name = os.path.basename(folder_path)

    # Parse CIFs
    backbones = {}
    for cif in cif_files:
        struct = parser.get_structure(cif, os.path.join(folder_path, cif))
        model = struct[0]
        bb = get_backbone_atoms(model)
        if bb:
            backbones[cif] = bb

    if len(backbones) < 2:
        return

    # Reference = model_0
    ref_file = choose_reference_model(list(backbones.keys()))
    ref_atoms = backbones[ref_file]

    sup = Superimposer()
    rmsd_results = []

    print(f"\nVariant: {variant_name}")
    print(f"Folder : {folder_path}")
    print(f"Reference model: {ref_file}")
    print("Backbone RMSD vs reference (Å):")

    # Compute RMSD
    for f in sorted(backbones.keys()):
        if f == ref_file:
            continue

        mob_atoms = backbones[f]
        n = min(len(ref_atoms), len(mob_atoms))

        sup.set_atoms(ref_atoms[:n], mob_atoms[:n])
        rmsd = sup.rms
        rmsd_results.append((f, rmsd))
        print(f"  {f}: {rmsd:.3f}")

    # 🟩 Print mean RMSD
    rmsd_values = [v for _, v in rmsd_results]
    avg_rmsd = sum(rmsd_values) / len(rmsd_values)
    print(f"\nAverage RMSD across models (excluding {ref_file}): {avg_rmsd:.3f} Å")

    # Plot RMSD
    labels = [os.path.splitext(f)[0] for f, _ in rmsd_results]

    plt.figure(figsize=(6, 4))
    plt.bar(labels, rmsd_values)
    plt.ylabel("Backbone RMSD vs reference (Å)")
    plt.xticks(rotation=45, ha="right")
    plt.title(f"RMSD vs {os.path.splitext(ref_file)[0]} ({variant_name})")
    plt.tight_layout()

    out_png = os.path.join(folder_path, f"rmsd_{variant_name}.png")
    plt.savefig(out_png, dpi=150)
    plt.close()

    print(f"Plot saved to: {out_png}")


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else "."
    root = os.path.abspath(root)
    print(f"Scanning root directory: {root}")

    for entry in sorted(os.listdir(root)):
        path = os.path.join(root, entry)
        if os.path.isdir(path):
            process_variant_folder(path)


if __name__ == "__main__":
    main()

