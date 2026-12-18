"""Predict the two RNA fragments with NVIDIA's hosted Boltz-2 NIM.

Use --smoke-test for a synthetic 12-nt RNA, --check-endpoint for diagnostics,
or run without arguments to predict the actual historical/corrected pair.
"""
import argparse
import asyncio
import json
import os
import time
from pathlib import Path

import requests
from boltz2_client import Boltz2Client, Polymer, PredictionRequest
from dotenv import load_dotenv

from align_sequences import read_fasta

ROOT = Path(__file__).resolve().parent
URL = "https://health.api.nvidia.com/v1/biology/mit/boltz2/predict"
SMOKE_TEST = "GGGCGAAAGCCC"
SAMPLES = 1  # Increase to 3 or more for repeated predictions after testing.


def validate_fragments(historical, corrected):
    if len(historical) != 101 or len(corrected) != 101:
        raise ValueError("Expected two 101-nt fragments.")
    if set(historical + corrected) - set("ACGU"):
        raise ValueError("RNA sequences must contain only A, C, G, U.")
    differences = [(i, h, c)
                   for i, (h, c) in enumerate(zip(historical, corrected))
                   if h != c]
    if differences != [(50, "U", "C")]:
        raise ValueError(f"Unexpected sequence differences: {differences}")


def check_endpoint(key):
    response = requests.post(
        URL,
        headers={
            "Authorization": f"Bearer {key}",
            "Content-Type": "application/json",
            "NVCF-POLL-SECONDS": "300"
        },
        json={
            "polymers": [{"id": "A", "molecule_type": "rna", "sequence": SMOKE_TEST}],
            "diffusion_samples": 1
        },
        timeout=400
    )
    print("Status:", response.status_code)
    for header in ("NVCF-REQID", "NVCF-STATUS", "NVCF-ERROR-SOURCE"):
        print(header, response.headers.get(header))
    print(response.text.replace(key, "[REDACTED]")[:500])


async def predict(client, variant, sequence, output_dir):
    if list(output_dir.glob("structure_*.cif")):
        raise SystemExit(
            f"{output_dir} already contains structures. Archive it before rerunning."
        )
    output_dir.mkdir(parents=True, exist_ok=True)

    samples = 1 if variant == "test" else SAMPLES
    request = PredictionRequest(
        polymers=[Polymer(id="A", molecule_type="rna", sequence=sequence)],
        recycling_steps=3, sampling_steps=50, diffusion_samples=samples
    )
    print(f"Predicting {variant} ({len(sequence)} nt)...", flush=True)
    start = time.perf_counter()
    result = await client.predict(request, output_dir=output_dir)
    elapsed = time.perf_counter() - start
    confidence = [float(s) for s in result.confidence_scores]
    summary = {
        "variant": variant,
        "backend": "NVIDIA BioNeMo Boltz-2 NIM (hosted)",
        "sequence": sequence,
        "recycling_steps": 3, "sampling_steps": 50,
        "diffusion_samples": samples,
        "wall_time_seconds": elapsed,
        "confidence_scores": confidence
    }
    (output_dir / "run_summary.json").write_text(json.dumps(summary, indent=2))
    print("Confidence:", confidence)
    print(f"Wall time: {elapsed:.1f} s")


async def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--smoke-test", action="store_true")
    mode.add_argument("--check-endpoint", action="store_true")
    mode.add_argument("--variant", choices=["historical", "corrected"])
    args = parser.parse_args()

    load_dotenv(ROOT / ".env")
    key = os.getenv("NVIDIA_API_KEY", "").strip()
    if not key:
        raise SystemExit("Set NVIDIA_API_KEY in .env or your shell environment.")

    if args.check_endpoint:
        check_endpoint(key)
        return

    client = Boltz2Client(endpoint_type="nvidia_hosted", api_key=key, timeout=600)
    if args.smoke_test:
        await predict(client, "test", SMOKE_TEST, ROOT / "results/test")
        return

    sequences = {v: read_fasta(ROOT / "data" / f"{v}_motif.fasta")
                 for v in ("historical", "corrected")}
    validate_fragments(sequences["historical"], sequences["corrected"])
    for variant in [args.variant] if args.variant else sequences:
        await predict(client, variant, sequences[variant], ROOT / "results" / variant)


if __name__ == "__main__":
    asyncio.run(main())
