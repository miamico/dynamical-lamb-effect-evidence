# Experimental signatures of the dynamical Lamb effect in a trapped ion and superconducting circuits

[Read the paper (PDF)](dynamical_lamb_effect_experimental_evidence.pdf) · [Read it on GitHub](paper/manuscript.md)

The paper tests coherent spin–phonon pair creation in Cheng and colleagues’ trapped-ion experiment and compares the evidence with measurements in superconducting circuits.

| Folder | Contents |
| --- | --- |
| [Paper](paper/) | Editable LaTeX manuscript, bibliography, and publication figures |
| [Trapped-ion analysis](analysis/ion/) | Digitized Cheng measurements, slow-detuning fits, and spin–motion coherence checks |
| [Circuit analysis](analysis/circuits/) | Data, models, and results for the Lu, Roth, and Koenig experiments |
| [Notes](notes/) | Literature review, comparison of experiments, and static spectroscopy |

The [reproduction guide](analysis/README.md) gives the commands for rerunning the analyses and rebuilding the figures. To compile the paper, run `latexmk -pdf main.tex` from `paper/`.
