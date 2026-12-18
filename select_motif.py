"""Screen gap-free RNA windows and extract the verified 1897-1997 fragment."""
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFIO, MMCIFParser, Select

from align_sequences import position_map, read_alignment, read_fasta

DATA = Path("data")
START, END, SITE = 1897, 1997, 1947
LENGTHS = [31, 41, 61, 81, 101]


def contact_fraction(ids, coordinates):
    """Share of modeled within-chain C4' neighbors inside the window.

    Contacts are counted from each window residue, at <12 A and sequence
    separation >3; this is a screening heuristic, not a folding measure.
    """
    all_ids = np.array(list(coordinates))
    all_coords = np.array(list(coordinates.values()))
    window_ids = np.array(ids)
    window_coords = np.array([coordinates[i] for i in ids])
    distances = np.linalg.norm(
        window_coords[:, None] - all_coords[None, :], axis=2
    )
    separation = np.abs(window_ids[:, None] - all_ids[None, :])
    contacts = (distances < 12) & (separation > 3)
    internal = contacts[:, np.isin(all_ids, window_ids)].sum()
    return float(internal / contacts.sum()) if contacts.any() else 0.0


def screen_window(start, end, historical_map, experimental_map, c4):
    positions = range(start, end + 1)
    if not all(p in historical_map and p in experimental_map for p in positions):
        return "contains gaps", None
    h_ids = [historical_map[p] for p in positions]
    e_ids = [experimental_map[p] for p in positions]
    if not all(i in c4 for i in e_ids):
        return "missing coordinates", None
    if not (np.all(np.diff(h_ids) == 1) and np.all(np.diff(e_ids) == 1)):
        return "non-contiguous", None
    return "ok", contact_fraction(e_ids, c4)


def main():
    historical_map = position_map(*read_alignment(
        DATA / "aligned.fasta", "OryCun2.0_28S", "6P5I_28S"
    ))
    experimental_map = position_map(*read_alignment(
        DATA / "benchmark_aligned.fasta", "OryCun2.0_28S", "6GZ5_28S"
    ))

    parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    structure = parser.get_structure("6GZ5", DATA / "6GZ5.cif")
    chain = structure[0]["A"]  # label chain A; author chain A2
    c4 = {r.id[1]: r["C4'"].coord for r in chain if "C4'" in r}

    agreed = pd.read_csv(DATA / "agreed_substitutions.csv")
    windows = set()
    for pos in agreed["reference_position"]:
        for length in LENGTHS:
            start = pos - length // 2
            windows.add((start, start + length - 1))

    results = []
    for start, end in sorted(windows):
        status, fraction = screen_window(
            start, end, historical_map, experimental_map, c4
        )
        results.append({
            "start": start, "end": end, "length": end - start + 1,
            "status": status, "internal_contact_fraction": fraction
        })

    table = pd.DataFrame(results).sort_values(
        "internal_contact_fraction", ascending=False
    )
    table.to_csv(DATA / "candidate_screen.csv", index=False)
    print(table[table["status"] == "ok"].head(10).to_string(index=False))

    # Preserve the previously chosen experimental candidate, not a new optimum.
    status, fraction = screen_window(
        START, END, historical_map, experimental_map, c4
    )
    if status != "ok":
        raise ValueError(f"Selected fragment {START}-{END}: {status}")
    print(f"Selected {START}-{END}; internal contact fraction: {fraction:.2%}")

    reference = read_fasta(DATA / "reference.fasta")
    historical = read_fasta(DATA / "historical_6p5i.fasta")
    experimental = read_fasta(DATA / "experimental.fasta")
    positions = list(range(START, END + 1))

    corrected = reference[START - 1:END]
    old = "".join(historical[historical_map[p] - 1] for p in positions)
    observed = "".join(experimental[experimental_map[p] - 1] for p in positions)

    if corrected != observed:
        raise ValueError("Experimental fragment does not match the reference.")
    differences = [(START + i, h, c)
                   for i, (h, c) in enumerate(zip(old, corrected)) if h != c]
    if len(old) != len(corrected) or differences != [(SITE, "U", "C")]:
        raise ValueError(f"Unexpected fragment substitutions: {differences}")

    print("Corrected:   ", corrected)
    print("Historical:  ", old)
    print("Experimental:", observed)
    print("Experimental matches reference:", observed == corrected)
    print("Position 1947: historical U -> corrected C")

    (DATA / "corrected_motif.fasta").write_text(f">corrected_motif\n{corrected}\n")
    (DATA / "historical_motif.fasta").write_text(f">historical_motif\n{old}\n")
    selected = {experimental_map[p] for p in positions}

    class FragmentSelect(Select):
        def accept_model(self, model):
            return model.id == 0

        def accept_chain(self, chain):
            return chain.id == "A"

        def accept_residue(self, residue):
            return residue.id[1] in selected

    io = MMCIFIO()
    io.set_structure(structure)
    io.save(str(DATA / "experimental_motif.cif"), FragmentSelect())

    pd.DataFrame({
        "fragment_position": range(1, len(positions) + 1),
        "reference_position": positions,
        "historical_position": [historical_map[p] for p in positions],
        "experimental_label_position": [experimental_map[p] for p in positions],
        "reference_base": list(corrected),
        "historical_base": list(old)
    }).to_csv(DATA / "motif_mapping.csv", index=False)
    print("Experimental motif saved!")


if __name__ == "__main__":
    main()
