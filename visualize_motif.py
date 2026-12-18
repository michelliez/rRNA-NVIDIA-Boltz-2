"""Create an interactive browser viewer for the experimental RNA and overlays."""
from pathlib import Path

import py3Dmol

experimental = Path("data/experimental_motif.cif")
view = py3Dmol.view(width=800, height=600)
view.addModel(experimental.read_text(), "cif")
view.setStyle({"model": 0}, {"cartoon": {"color": "spectrum"}})

# If evaluation has run, include the first aligned sample of each variant.
index = 1
for variant, color in [("historical", "orange"), ("corrected", "green")]:
    paths = sorted((Path("results") / variant).glob("aligned_structure_*.cif"))
    if paths:
        view.addModel(paths[0].read_text(), "cif")
        view.setStyle({"model": index}, {"cartoon": {"color": color}})
        index += 1

view.setBackgroundColor("white")
view.zoomTo()
view.write_html("experimental_motif.html")
print("Open experimental_motif.html in your browser.")
