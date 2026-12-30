# Organic World

**A logarithmic map of life.** One carbon atom sits at the centre, and each ring outward is ten times larger. The finished poster will show one whole cell. The first five rings are drawn so far.

**[Open the zoomable map](https://cuneytinan.github.io/organic-world/)**

[![The map so far: a carbon atom in the middle, then small molecules, a DNA double helix, a chromatin fibre, and the edge of the cell nucleus](assets/preview.jpg)](https://cuneytinan.github.io/organic-world/)

<p>
  <img src="assets/closeup-atom.jpg" width="32%" alt="The central carbon atom and the small molecules around it">
  <img src="assets/closeup-dna.jpg" width="32%" alt="DNA double helix, the PCNA clamp and the chromatin fibre">
  <img src="assets/closeup-envelope.jpg" width="32%" alt="Nuclear pores in the double membrane, ribosomes and the tip of a mitochondrion">
</p>

## What the rings show

| Scale | Ring | Drawn |
|---|---|---|
| up to 0.1 nm | One carbon atom in the backbone of a DNA strand, its four bonds and its neighbours | yes |
| 0.1 to 1 nm | Small molecules: amino acids, glucose, a fatty acid, nucleotides, ATP, water and ions | yes |
| 1 to 10 nm | Proteins and DNA: a double helix around the ring, histones, PCNA, TBP, tRNA and others | yes |
| 10 to 100 nm | The chromatin fibre and the machines of the nucleus: replisome, RNA polymerase II, spliceosome, proteasome | yes |
| 100 nm to 1 µm | The edge of the nucleus: chromatin domains, nucleolus, pores, rough ER, mitochondrion tip | yes |
| 1 to 10 µm | The rest of the cell: the whole nucleus, organelles and the cell membrane | next |

Two lines connect the rings. The purple one is DNA: it starts at the central carbon atom, passes a nucleotide, becomes a double helix, winds into chromatin and ends under the nuclear envelope. The pink one is RNA: it leaves RNA polymerase II and goes out through a nuclear pore.

## How it is made

Python code places every dot, about 240,000 of them, and writes one SVG file. No image generator is involved.

- **Molecules:** identities from ChEBI, 3D geometry computed with RDKit. The dots on each atom follow its number of electrons.
- **The central carbon:** the C5′ atom of a nucleotide in a B-DNA crystal structure (PDB 1BNA), drawn with the nucleotides before and after it.
- **Proteins and complexes:** built from 23 Protein Data Bank entries, reduced to coarser beads as the scale grows.
- **Membranes, pores and organelles:** built from published measurements, listed in `src/owl_r4_sources.json`.
- **Location check:** proteins drawn inside the nucleus were checked against UniProt, Gene Ontology and the Human Protein Atlas (`src/owl_locations.json`).

What is simplified: within a ring, small objects are drawn larger than they should be so they stay visible. Angles are not to scale. Positions and colours are design choices.

Concept, scientific choices and art direction by Cüneyt İnan.

## Build it yourself

Python 3.10 or later. Building the poster needs no extra packages and takes under a minute:

```
cd src
python owl_build.py --plain --no-r5
```

This writes `owl_master_R4_plain.svg` (the drawing alone, as shown on the page) and `owl_master_R4.svg` (with the scale grid and working labels). Without `--no-r5` the build also draws a first version of the next ring, which is still being reworked. To run the checks on geometry, sources and layout:

```
pip install -r requirements.txt
python owl_check.py --no-preview
```

The `owl_*_make.py` scripts, which turn PDB and ChEBI records into the JSON files here, are included for reference. They also need RDKit and the PDB files, which are not in this repository. Code comments are in Turkish.

## Files

| Path | Contents |
|---|---|
| `index.html`, `assets/` | The web page and its image tiles |
| `organic-world.svg` | The full vector drawing, 13 MB. It has 240,000 dots, so a browser may open it slowly |
| `src/` | The code and data that build the drawing |

## Licence and credits

The code in `src/` and `index.html` is under the MIT licence. The artwork is © 2026 Cüneyt İnan, all rights reserved. See [LICENSE.md](LICENSE.md).

Data: RCSB Protein Data Bank (CC0), ChEBI, UniProt, Gene Ontology and the Human Protein Atlas (CC BY 4.0). Typeface: Alegreya Sans (SIL Open Font License). The idea of a circular logarithmic map follows Pablo Carlos Budassi's map of the universe.
