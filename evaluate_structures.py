"""Compare corresponding C4' atoms after global rigid-body superposition."""
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFIO, MMCIFParser
from Bio.SVDSuperimposer import SVDSuperimposer

DATA = Path("data")
RESULTS = Path("results/standalone")
EXPECTED = 101
SITE_INDEX = 50


def load_structure(path):
    parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    structure = parser.get_structure(Path(path).stem, str(path))
    chains = [[r for r in chain if "C4'" in r] for chain in structure[0]]
    chains = [residues for residues in chains if residues]
    if len(chains) != 1:
        raise ValueError(f"{path}: expected one RNA chain with C4' atoms.")
    residues = sorted(chains[0], key=lambda r: r.id[1])
    if len(residues) != EXPECTED:
        raise ValueError(f"{path}: expected 101 C4' atoms, found {len(residues)}")
    if not np.all(np.diff([r.id[1] for r in residues]) == 1):
        raise ValueError(f"{path}: non-contiguous label residue numbering.")
    coords = np.array([r["C4'"].coord for r in residues], dtype=float)
    return structure, coords


def compare(reference, prediction):
    if reference.shape != prediction.shape:
        raise ValueError("Coordinate arrays have different shapes.")
    sup = SVDSuperimposer()
    sup.set(reference, prediction)
    sup.run()
    deviations = np.linalg.norm(reference - sup.get_transformed(), axis=1)
    return {
        "global_RMSD": float(sup.get_rms()),
        "substitution_site_deviation": float(deviations[SITE_INDEX]),
        "local_RMSD": float(np.sqrt(np.mean(deviations[45:56] ** 2)))
    }, sup.get_rotran(), deviations


def main():
    _, reference = load_structure(DATA / "experimental_motif.cif")
    print("Experimental self-comparison:", compare(reference, reference)[0])

    results = []
    per_residue = []
    for variant in ("historical", "corrected"):
        for path in sorted((RESULTS / variant).glob("structure_*.cif")):
            structure, prediction = load_structure(path)
            metrics, (rotation, translation), deviations = compare(reference, prediction)
            results.append({"variant": variant, "structure": path.name, **metrics})
            for i, dev in enumerate(deviations):
                per_residue.append({
                    "variant": variant, "structure": path.name,
                    "reference_position": 1897 + i, "deviation_A": float(dev)
                })

            # Save in the experimental coordinate frame for overlays.
            for atom in structure.get_atoms():
                atom.transform(rotation, translation)
            io = MMCIFIO()
            io.set_structure(structure)
            io.save(str(path.with_name("aligned_" + path.name)))

    if not results:
        print("Waiting for Boltz-2 predictions.")
        return

    table = pd.DataFrame(results)
    table.to_csv(RESULTS / "structural_comparison.csv", index=False)
    pd.DataFrame(per_residue).to_csv(RESULTS / "per_nucleotide_deviations.csv", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
