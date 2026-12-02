# MKCPD · paper-v2.1

This release contains model graphs, data for the molecular systems HCOOH and HCOSH, and the scripts that compute and draw their connected persistence diagrams (cPDs). Each case includes the numerical cPD and a PNG for homology degrees 0 and 1.

| Systems | Where to look | Contents |
|---|---|---|
| 24 triangle models | [models/triangle](models/triangle) | Weighted graphs, both layers’ vertex and edge lists, computational inputs and cPDs. |
| Pentagon model and two edge-deletion variants | [models/pentagon](models/pentagon) | The same files for the original model and both variants. The original also has the vertex and edge lists numbered as in Fig. 7(a). |
| HCOOH | [molecules/HCOOH](molecules/HCOOH) | 49 raw molecular input files, processed network data and cPDs on both rung and energy axes. |
| HCOSH | [molecules/HCOSH](molecules/HCOSH) | 104 raw molecular input files, processed network data and cPDs on both axes. |

## Compute and draw cPDs

The model calculation reads equilibrium vertices and transition-state edges from the `CRRM_*_list.log` and `PART/MODEL_*_list.log` files. For the triangles it reconstructs those graph definitions with the supplied generator and checks their hashes before using them. For each molecule the calculation starts from the archived GRRM logs, including fragment data. The preprocessing script uses the archived MKPD routines for vertices, edges and triangles. RuCPD calculates the layer correspondences and multiplicities. MKCPD then writes the cPD coordinates and PNGs.

Install the [scientific and plotting environments](SETUP.md) and build the pinned RuCPD executable. From the extracted release, use the scientific Python to run the following. Choose a new output directory outside the release.

```sh
/path/to/science-env/bin/python tools/reproduce.py \
  --rucpd /path/to/rucpd-cpd \
  --plot-python /path/to/plot-env/bin/python \
  --output /path/to/new-cpd-results
```

To compute a subset, append one or more case directories to the command, each preceded by `--case`. For example, `--case models/triangle/1_0_2_3_4_5 --case models/pentagon/HCOOH --case molecules/HCOOH --case molecules/HCOSH` processes four cases. The runner checks the new filtration inputs, numerical cPDs and PNGs against the archived SHA-256 values. It records the outcome in `run.json` and writes a separate log for each case. PNG hashes can vary with the font and rasterization environment.

To draw a single saved cPD without recalculating it, use the plotting Python. Model axis maxima are 6 for triangle models and 11 for pentagon models. Molecular energy figures use the default energy axis.

```sh
/path/to/plot-env/bin/python tools/render_publication_cpd.py \
  models/triangle/1_0_2_3_4_5/cpd_H0.txt --model-axis-max 6 --output /tmp/triangle-H0.png
/path/to/plot-env/bin/python tools/render_publication_cpd.py \
  molecules/HCOOH/HCOOH_CPD_0_E.txt --output /tmp/HCOOH-energy-H0.png
```

## Reading the figures

In each model directory, `graph.png` shows the graph used for the accompanying `cpd_H0` and `cpd_H1` files. Fig. 6(a–e) uses triangle cases `1_0_2_3_5_4`, `1_0_2_3_4_5`, `1_0_2_4_3_5`, `1_0_2_5_3_4` and `0_1_2_3_5_4`, in that order. Fig. 7(a,b) shows the [original pentagon graph](models/pentagon/HCOOH/graph.png) and [its degree-0 cPD](models/pentagon/HCOOH/cpd_H0.png). The other two pentagon network PNGs were drawn from their own edge lists, with the original panel’s layout.

Molecular files ending in `_E.txt` contain coordinates in kcal/mol. The final numeric death coordinate used for an essential class represents infinity. For HCOOH this display coordinate is 254.7027415842592. The energy PNGs mark it as ∞. Figs. 9(b) and 11(b) correspond to the [HCOOH](molecules/HCOOH/HCOOH_CPD_0_E_layer.png) and [HCOSH](molecules/HCOSH/HCOSH_CPD_0_E_layer.png) degree-0 energy plots. The manuscript adds an inset and larger labels to Fig. 11(b).

## Citation and license

Murayama, B. *MKCPD*, version paper-v2.1. Cite the [versioned GitHub Release](https://github.com/mochimochi-brian/MKCPD-paper/releases/tag/paper-v2.1). The [citation metadata](CITATION.cff) also identify G-RMSD, RuCPD and HomCloud. The programs in `programs/` and `tools/` use GNU GPL version 3 or later. The G-RMSD routines used for molecular structure alignment retain their [upstream MIT notice](LICENSES/G-RMSD-MIT.txt). This release grants no separate license for the data and figures in `models/` and `molecules/`. See the [license and attribution notice](NOTICE.md). To verify the extracted release files, run `sha256sum -c SHA256SUMS`.
