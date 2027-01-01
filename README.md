# Organic World

**A logarithmic map of life.** One carbon atom sits at the centre, and each of the four rings around it is ten times larger, from atoms up to chromatin. Beyond them one whole cell is drawn at a single magnification. The nucleus and the cytoplasm are drawn so far; the cell membrane comes next.

**[Open the zoomable map](https://cuneytinan.github.io/organic-world/)**

[![The map so far: a carbon atom in the middle, rings of small molecules, DNA and chromatin, then the cell nucleus and the cytoplasm with its organelles](assets/preview.jpg)](https://cuneytinan.github.io/organic-world/)

<p>
  <img src="assets/closeup-atom.jpg" width="32%" alt="The central carbon atom and the small molecules around it">
  <img src="assets/closeup-dna.jpg" width="32%" alt="A nucleosome drawn close up, the chromatin fibre and the DNA double helix">
  <img src="assets/closeup-envelope.jpg" width="32%" alt="Nuclear pores, rough ER continuous with the nuclear envelope, ribosomes and a mitochondrion">
</p>

## What the map shows

| Scale | Layer | Drawn |
|---|---|---|
| up to 0.1 nm | One carbon atom in the backbone of a DNA strand, its four bonds and its neighbours | yes |
| 0.1 to 1 nm | Small molecules: amino acids, glucose, a fatty acid, nucleotides, ATP, water and ions | yes |
| 1 to 10 nm | Proteins and DNA: a double helix around the ring, histones, PCNA, TBP, tRNA and others | yes |
| 10 to 100 nm | The chromatin fibre, with one nucleosome drawn close up, and the machines of the nucleus: replisome, RNA polymerase II, spliceosome, proteasome | yes |
| one magnification from here on | The nucleus: our chromosome coiling around the rings, the other chromosomes behind it, nucleolus, speckles, and the double envelope with its pores | yes |
| the same magnification | The cytoplasm: mitochondria, rough and smooth ER, the Golgi ribbon, centrosome and microtubules, endosomes, lysosomes, peroxisomes, a lipid droplet, an autophagosome, ribosomes | first version |
| the same magnification | The cell membrane, the actin cortex under it and the world outside | next |

The four inner rings are logarithmic: each covers one power of ten. Outside them nothing is stretched. Every object is drawn whole, once, and the sizes of the organelles relative to each other are real.

Two lines run through the map. The purple one is DNA: it starts at the central carbon atom, passes a nucleotide, opens into a ladder of base pairs, runs on as a double helix, winds into chromatin and thickens into a chromosome that coils around the nucleus. The pink one is RNA: it leaves RNA polymerase II, crosses the nucleus, goes out through a nuclear pore and settles on the rough ER, where a row of ribosomes reads it.

## How it is made

Python code places every dot, about 445,000 of them, and writes one SVG file. No image generator is involved.

- **Molecules:** identities from ChEBI, 3D geometry computed with RDKit. The dots on each atom follow its number of electrons.
- **The central carbon:** the C5′ atom of a nucleotide in a B-DNA crystal structure (PDB 1BNA), drawn with the nucleotides before and after it.
- **Proteins and complexes:** built from 23 Protein Data Bank entries, reduced to coarser beads as the scale grows.
- **Membranes, pores and organelles:** built from published measurements, listed in `src/owl_r4_sources.json` and `src/owl_r5_sources.json`.
- **Location check:** proteins drawn inside the nucleus were checked against UniProt, Gene Ontology and the Human Protein Atlas (`src/owl_locations.json`).

What is simplified: within a ring, small objects are drawn larger than they should be so they stay visible. The nucleus is drawn wider than in life so that the rings fit inside it; the cytoplasm has its true thickness. A few molecules in the cytoplasm, such as ATP, are drawn far larger than life so that they can be seen. Positions, numbers and colours are design choices.

Concept, scientific choices and art direction by Cüneyt İnan.

## Build it yourself

Python 3.10 or later. Building the drawing needs no extra packages and takes under a minute:

```
cd src
python owl_build.py --cell
```

This writes `owl_hucre.svg`: the drawing alone, as shown on the page. `python owl_build.py --cell --cell-step 3` stops at the nuclear envelope, and `--cell-step 2` before it.

`python owl_build.py` builds the earlier layout, in which every ring is logarithmic, with its scale grid and working labels (`owl_master.svg`). The checks on geometry, sources and layout cover that layout; the checks for the cell are not written yet:

```
pip install -r requirements.txt
python owl_check.py --no-preview
```

The `owl_*_make.py` scripts, which turn PDB and ChEBI records into the JSON files here, are included for reference. They also need RDKit and the PDB files, which are not in this repository. Code comments are in Turkish.

## Files

| Path | Contents |
|---|---|
| `index.html`, `assets/` | The web page and its image tiles |
| `organic-world.svg` | The full vector drawing, 22 MB. It has 445,000 dots, so a browser may open it slowly |
| `src/` | The code and data that build the drawing |

## Licence and credits

The code in `src/` and `index.html` is under the MIT licence. The artwork is © 2026 Cüneyt İnan, all rights reserved. See [LICENSE.md](LICENSE.md).

Data: RCSB Protein Data Bank (CC0), ChEBI, UniProt, Gene Ontology and the Human Protein Atlas (CC BY 4.0). Typeface: Alegreya Sans (SIL Open Font License). The idea of a circular logarithmic map follows Pablo Carlos Budassi's map of the universe.
