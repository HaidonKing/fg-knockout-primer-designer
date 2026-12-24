# Fusarium graminearum Knockout & Point-Mutation Primer Designer

<p align="center">
  <img alt="Version" src="https://img.shields.io/badge/version-v1.7-2C4457" />
  <img alt="Python" src="https://img.shields.io/badge/python-3.9--3.13-4A7F63" />
  <img alt="License" src="https://img.shields.io/badge/license-MIT-blue" />
  <img alt="Platform" src="https://img.shields.io/badge/platform-macOS%20%7C%20Windows%20%7C%20Linux-lightgrey" />
</p>

<p align="center">
  <a href="./README.md">中文</a> · <a href="./README_EN.md">English</a>
</p>

A lightweight local primer design tool for *Fusarium graminearum* PH-1 supporting both **split-marker gene knockout primers (1F–8R)** and **overlap-extension complementation point-mutation primers (Mut-F / Mut-R)**, with a built-in Web UI, CLI batch mode, inline SVG/PNG schematics, and standardized Excel/CSV exports.

![Schematic Example](docs/images/schematic-example.png)

## Key Features

- **1F–8R Split-Marker Knockout Design**: Designs upstream/downstream homologous arms (`1F/2R`, `3F/4R`, 800–1200 bp), internal diagnostic primers (`5F/6R`, 400–900 bp), and outer verification primers (`7F/8R`).
- **Selection Marker Cassettes**: Built-in `HTK` (hygromycin) and `G418` (geneticin) 5′ homologous tails attached exclusively after candidate selection (switching cassettes never changes primer binding coordinates).
- **Neighbor & UTR Avoidance**: Hard rejection of neighboring CDS/non-UTR regions for `2R/3F`, progressive soft penalty for neighboring UTR overlap/depth, tiered margin expansion (`250 → 600 → 1000 bp`), and automatic neighbor-effect warnings.
- **lncRNA & Polycistronic Structure Detection**: Parses all GFF3 `reference_id` aliases, CDS segments, and `transcript_type=lncRNA`. Supports interactive or `--ignore` transcript exclusion (linked to [wheatscab.com](http://www.wheatscab.com)).
- **Complementation Point-Mutation Tab (Mut-F / Mut-R)**: Maps CDS positions (reverse-complemented on the `-` strand) to genomic DNA (retaining introns), designs equal-length completely complementary primers, aligns mismatch-bound WT Tm to `7F/8R`, and predicts PCR fragment lengths.
- **Pure-Python SVG Schematics**: Zero matplotlib dependency. Generates publication-ready schematics and failure diagnostics exportable as SVG and 3× PNG.
- **Dual Thermodynamic Backends**: Prefers `primer3-py` (loaded via a crash-isolated subprocess probe) with a pure-Python SantaLucia 1998 fallback (`thermo.py`).

## Quick Start

```bash
git clone https://github.com/HaidonKing/fg-knockout-primer-designer.git
cd fg-knockout-primer-designer

python3 -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

### Web UI (recommended)

```bash
python3 webui.py
```

### CLI

```bash
python3 designer.py FG2G33560 FG1G15140
python3 designer.py --marker G418 --ignore FG3G07710T0 FG3G07700
```

## Configuration

Copy `config.json.example` to `config.json` to customize length/GC/Tm bounds, margin tiers, penalties, or add custom selection marker cassettes.

## Testing

```bash
python3 -m unittest discover -s tests -v
# or
pytest
```

Golden regression tests automatically select `tests/baseline_primer3.json` or `tests/baseline_thermo.json` based on the active backend.

## Data Attribution & Caveats

- Bundled reference files in `data/` come from the *Fusarium graminearum* PH-1 release noted in `data/ann.gff3.gz` (Northwest A&F University, `http://fgbase.wheatscab.com`). See [data/README.md](data/README.md).
- Built-in off-target scanning uses exact 3′ 8-mer seeding (≤2 total mismatches) and **does not replace NCBI Primer-BLAST**. Always verify primer specificity with Primer-BLAST before ordering.
- Because `primer3` and `thermo.py` differ in hairpin/dimer ΔG scoring, keep a single backend across a batch and report the backend recorded in the exported `元信息` sheet.

## License

Code is released under the [MIT License](LICENSE).
