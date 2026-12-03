# ComPa score: A residue packing quality metric derived from angular proximity in protein fold space

Evaluation of computational models using structural transitions on conformational spaces with the ComPa Score metric.

An interactive structural bioinformatics pipeline to evaluate internal residue packing accuracy in protein structures using 26-dimensional ordered Residue Cluster Classes (cRCCs) and the Comparative Packing (ComPa) Score.
---
Overview
Evaluating the structural fidelity of predicted or remodeled protein conformations often relies on metrics biased toward sequence/structure motif frequencies. This repository implements an alignment-free geometric framework based on a collection of Residue Cluster Classes (cRCC), or maximal cliques of contacting residues:

cRCC Representation ($\mathbb{R}^{26}$): Quantifies local three-dimensional packing environments across 26 topological clique configurations (sizes 3 to 6).

Target Structure: Is the predicted or remodeled protein conformation which the user wants to evaluate.

Reference Structure: If user inputs a reference structure (*source*), the algorithm evaluates how the target structure, but if the user does not indicate any reference structure, the algorithm search through all protein CATH domains in Saccharomyces cerevisiae.

Angular Proximity ($\theta < 5^\circ$): Identifies structurally proximate reference domains in fold space using the geodesic angle between cRCC vectors:
$$\theta(\mathbf{u}, \mathbf{v}) = \arccos\left( \frac{\mathbf{u} \cdot \mathbf{v}}{|\mathbf{u}|^2 |\mathbf{v}|^2} \right)$$

ComPa Score ($[0, 1000]$): Evaluates how accurately a target domain's packing profile falls within reference conformational envelopes $[\mathbf{r}^{\min}, \mathbf{r}^{\max}]$ learned from structural transitions, rewarding proximity to the ensemble centroid $\mu_i$:
$$\text{ComPa}(\mathbf{x}) = \frac{1000}{26} \sum_{i=1}^{26} \frac{1}{1 + z_i^2}, \qquad z_i = \frac{|x_i - \mu_i|}{\max\left(\frac{r_i^{\max} - r_i^{\min}}{2}, 1\right)}$$

Residue-Level Diagnostics: Decomposes packing penalties across individual cRCC dimensions and maps them back onto the protein sequence to pinpoint local structural discrepancies.

---
Repository Structure
```text
├── ComPa_Score.ipynb                      # Interactive Jupyter / Google Colab notebook
├── evaluate.py                            # Main evaluation, residue mapping, and plotting engine
├── twoRCC_v2.py                           # 26D cRCC vector and maximal clique extractor
├── d7NoLat_yeast.rcc                      # Reference database of cRCC vectors for proteins in S. Cerevisiae
└── SynthClusters/                         # Precomputed Dirichlet transition cluster ranges (synthcluster_*.csv)
(Core dependencies: `numpy`, `matplotlib`, `scipy` as required by `twoRCC_v2.py`)
```
---
1. Quick Start in Google Colab
Click the Open In Colab badge at the top of this README (or upload `ComPa_Score.ipynb` to Google Colab).
Ensure the repository files (`evaluate.py`, `twoRCC_v2.py`, `d7NoLat_yeast.rcc`, and `SynthClusters/`) are present in your Colab session or Google Drive.
Upload your target `.pdb` (or `.pdb.gz`) structure file.
Run the interactive evaluation cell:
```python
from evaluate import interactive_evaluation

results = interactive_evaluation()
```
Follow the interactive prompts to specify:
* Target PDB file (with or without `.pdb` extension, e.g., `Q03759` or `Q03759.pdb`).
* Chain ID (press `Enter` to auto-detect the first chain).
* Residue interval (e.g., `15-162`, or press `Enter` for the full chain).
* Source CATH domain code (7-character code, e.g., `1ac8A02`, or press `Enter` to automatically select the closest domain by geodesic angle).
* Target CATH class filter (`A`, `B`, `Ab`, `P`, or `Enter` for all available transitions).
* Cluster directory (press `Enter` to use the default `SynthClusters/` path).
---
2. Clone and Install Dependencies
```bash
git clone https://github.com/nitramnauj/ComPa_Score.git
cd YOUR_REPO
pip install -r requirements.txt
```
3. Run Programmatically in Python
You can bypass interactive prompts and call `run_evaluation()` directly in scripts:
```python
from evaluar_source_target import run_evaluation

results = run_evaluation(
    pdb="Q03759.pdb",
    chain="A",
    boundaries=None,          # Optional: e.g., "1-154" or "10-85,120-200"
    source="1ac8A02",         # Set to None to auto-select the minimum-angle domain
    goal_class=None,          # Optional: "A", "B", "Ab", or "P"
    cluster_dir="SynthClusters",
    out="summary_scores.csv",
    out_residues="residue_penalties.csv",
    plot="diagnostic_Q03759.png"
)

print("Best ComPa Score:", results["best"]["compa_center"])
```
---
Outputs
Console Diagnostic Report:
* Geodesic angle $\theta$ between target and source domains (with automatic warnings if $\theta > 5^\circ$).
* Summary table of Coverage, out-of-bounds Distance, and ComPa Score across transitions.
* Ranked breakdown of penalizing cRCC dimensions ($z$-scores, point losses, and participating residues).
* Top 15 residues with the highest multiplicity-weighted packing penalties.
* Diagnostic Figure (`.png`):
* Top Panel: Visual graph of all 26 cRCC clique topologies colored from green (centroid match) to red (high packing penalty), annotated with clique counts.
* Bottom Panel: Sequence-level packing penalty profile highlighting critical structural regions.
* Optional CSV Exports: Summary metrics (`--out`) and per-residue penalty scores (`--out-residues`).
---
Citation
If you use this code or the ComPa Score in your research, please cite:
```bibtex
@article{Hernandez_ComPa,
  title   = {ComPa score: A residue packing quality metric derived from angular proximity in protein fold space},
  author  = {Hernández-Castillo J.M., Del Río G.},
  journal = {Scientific Reports},
  year    = {}
}
```
