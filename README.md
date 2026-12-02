Evaluation of computational models using structural transitions on conformational spaces with the ComPa Score metric.

# ComPa score: A residue packing quality metric derived from angular proximity in protein fold space

Repository of scripts to analyze and compare the conformational generation capacity in the Residue Cluster Classes Space against experimental structures obtained by Nuclear Magnetic Resonance (NMR).

## Analysis Flow Summary
1. **NMR Reference Regions:** Delineation of hyperrectangles $[\min, \max]$ in 26D from multiple experimental models per string (`runCalculateRCCFromFileNoLat7.csv`).

2. **Evaluation of Transition Clusters (`evaluar_clusters_seeds_vs_rmn.py`):** Selection of seeds close to single-domain NMR domains in CATH (`d7NoLatN0.csv`), extraction of their transformed samples (`bigSample_transformados_XY_dirichlet.csv`), and calculation of the **ComPa Score** against the NMR region.

3. **Visualization and Comparison with AlphaFold2 (`graficar_histogram_dirichlet_rmn.py` and `comparar_dirichlet_vs_af2_rmn.py`):** Generation of histograms by class/transition edge and 1-to-1 pairwise comparison against AlphaFold2 predictions (`compa_af2_vs_ensamble_rmn.csv`).

---
*Repository under development — detailed documentation in progress.*
