# Software license and credits

Copyright © 2025–2026 Burai Murayama (MKCPD contributions). You may redistribute and modify the supplied MKCPD programs under the GNU General Public License as published by the Free Software Foundation, either version 3 or, at your option, any later version. The software is provided without warranty. This grant covers the software in `programs/` and `tools/`. This release grants no separate license for the scientific data or figures in `models/` and `molecules/`. [GNU GPL version 3](LICENSE).

## Molecular structure alignment (G-RMSD)

The structure-alignment routines in `programs/update_skipped_TS_v2.py` (HCOOH) and `programs/update_skipped_TS_v3.py` (HCOSH) adapt the G-RMSD MATLAB implementation. These include the icosahedral orientations in `s20mentai` and atom matching and rotation in `ICP`. The Python adaptation uses NumPy and SciPy. The G-RMSD code is copyright (c) 2016-2019 Tomonori Fukutani, Kohei Miyazawa, Keitaro Hiwatashi, and Satoru Iwata. The original MIT copyright and permission notice accompanies the adapted portions. [Original MIT notice](LICENSES/G-RMSD-MIT.txt) · [Upstream source used for comparison](https://github.com/striwata/GRMSD/tree/8246661ada774eed36e9bb49507bcad95afc14af/algo) · [G-RMSD method paper](https://doi.org/10.1246/bcsj.20200258).

## Connected persistence diagrams (RuCPD)

The cPD drawing code in `tools/render_energy_cpd.py` and `tools/render_publication_cpd.py` derives from the layer view in RuCPD’s `visualizer/visualizer.html`. The upstream visualizer is copyright © 2024 Ippei Obayashi and Ken Nakashima. MKCPD’s Python port was present by September 4, 2025. It uses Matplotlib and adds energy axes, an infinity row and manuscript formatting. This December 2026 distribution records the attribution. [Upstream source](https://bitbucket.org/tda-homcloud/rucpd/src/119ee17f53e83c9d94629e3f3229ac196365600e/visualizer/visualizer.html) · [Original license notice](LICENSES/RuCPD-NOTICE.txt).

## External dependencies

Obtain the RuCPD executable and Python dependencies separately. RuCPD and HomCloud 4.0.0 are distributed under GPL version 3 or later. The FZZ source used by `rucpd-cpd` has academic research and redistribution restrictions. PHAT headers used in its build carry LGPL version 3 or later. See the [build instructions](SETUP.md), [FZZ terms at the pinned revision](https://github.com/TDA-Jyamiti/fzz/blob/b4a076c33d4bfd8a2af06f1389429ad538c225e2/README.md#license) and [HomCloud distribution](https://pypi.org/project/homcloud/4.0.0/).
