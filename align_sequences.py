"""Compare the reference and 6P5I using Biopython and Clustal Omega.

Also align the reference to 6GZ5 for structural coordinate mapping.
"""
import subprocess
from pathlib import Path

import pandas as pd
from Bio import Align, SeqIO

DATA = Path("data")
COLUMNS = [
    "reference_position", "historical_position",
    "reference_base", "historical_base"
]


def read_fasta(path):
    return str(SeqIO.read(path, "fasta").seq)


def aligned_columns(reference, target):
    """Yield corresponding 1-based positions and bases, excluding gaps."""
    if len(reference) != len(target):
        raise ValueError("Alignment lengths differ.")
    ref_pos = target_pos = 0
    for r, t in zip(reference, target):
        if r != "-":
            ref_pos += 1
        if t != "-":
            target_pos += 1
        if r != "-" and t != "-":
            yield ref_pos, target_pos, r, t


def find_substitutions(reference, historical):
    rows = [(rp, hp, r, h)
            for rp, hp, r, h in aligned_columns(reference, historical)
            if r != h]
    return pd.DataFrame(rows, columns=COLUMNS)


def read_alignment(path, reference_id, target_id):
    records = SeqIO.to_dict(SeqIO.parse(path, "fasta"))
    return str(records[reference_id].seq), str(records[target_id].seq)


def position_map(reference, target):
    return {rp: tp for rp, tp, _, _ in aligned_columns(reference, target)}


def clustal_align(target_file, input_file, output_file):
    input_file.write_text(
        (DATA / "reference.fasta").read_text().rstrip() + "\n"
        + target_file.read_text().rstrip() + "\n"
    )
    subprocess.run([
        "clustalo", "-i", str(input_file), "-o", str(output_file),
        "--outfmt=fasta", "--force"
    ], check=True)


def main():
    reference = read_fasta(DATA / "reference.fasta")
    historical = read_fasta(DATA / "historical_6p5i.fasta")

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -8
    aligner.extend_gap_score = -0.5

    alignment = aligner.align(reference, historical)[0]
    biopython = find_substitutions(alignment[0], alignment[1])
    biopython.to_csv(DATA / "discrepancies_6p5i.csv", index=False)

    clustal_align(DATA / "historical_6p5i.fasta", DATA / "input.fasta",
                  DATA / "aligned.fasta")
    clustal = find_substitutions(*read_alignment(
        DATA / "aligned.fasta", "OryCun2.0_28S", "6P5I_28S"
    ))
    clustal.to_csv(DATA / "discrepancies_clustal.csv", index=False)

    agreed = biopython.merge(clustal, on=COLUMNS)
    agreed.to_csv(DATA / "agreed_substitutions.csv", index=False)

    clustal_align(DATA / "experimental.fasta", DATA / "benchmark_input.fasta",
                  DATA / "benchmark_aligned.fasta")

    print("Biopython substitutions:", len(biopython))
    print("Clustal Omega substitutions:", len(clustal))
    print("Agreed substitutions:", len(agreed))
    print(agreed.to_string(index=False))


if __name__ == "__main__":
    main()
