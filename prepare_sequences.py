"""Download the two sequence variants and the experimental 6GZ5 model."""
import gzip
from pathlib import Path

import requests

DATA = Path("data")
DATA.mkdir(exist_ok=True)


def clean(sequence):
    return "".join(sequence.split()).upper().replace("T", "U")


def pdb_sequence(pdb_id, entity_id):
    response = requests.get(
        f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}",
        timeout=60,
    )
    response.raise_for_status()
    return clean(response.json()["entity_poly"]["pdbx_seq_one_letter_code_can"])


def write_fasta(path, name, sequence):
    path.write_text(f">{name}\n{sequence}\n")


def main():
    historical = pdb_sequence("6P5I", 36)
    experimental = pdb_sequence("6GZ5", 1)

    response = requests.get(
        "https://rnacentral.org/api/v1/rna/URS00009AB771/", timeout=60
    )
    response.raise_for_status()
    reference = clean(response.json()["sequence"])

    write_fasta(DATA / "historical_6p5i.fasta", "6P5I_28S", historical)
    write_fasta(DATA / "reference.fasta", "OryCun2.0_28S", reference)
    write_fasta(DATA / "experimental.fasta", "6GZ5_28S", experimental)

    cif_path = DATA / "6GZ5.cif"
    if not cif_path.exists():
        response = requests.get(
            "https://files.rcsb.org/download/6GZ5.cif.gz", timeout=120
        )
        response.raise_for_status()
        cif_path.write_bytes(gzip.decompress(response.content))

    print("Historical length:", len(historical))
    print("Reference length:", len(reference))
    print("Experimental length:", len(experimental))
    print("Experimental structure:", cif_path)


if __name__ == "__main__":
    main()
