# About CRAIC

## Author

CRAIC is written and maintained by **[James McInerney](https://mol-evol.github.io/)**,
Department of Evolution, Ecology and Behaviour, University of Liverpool
([ORCID 0000-0003-1885-2503](https://orcid.org/0000-0003-1885-2503)).

More of his software and research is at **<https://mol-evol.github.io/>**.

## How to cite CRAIC

If you use CRAIC in your research, please cite:

> McInerney JO. 2026. CRAIC: interactive interrogation of multiple sequence alignment
> uncertainty. bioRxiv 2026.10.01.756022.
> doi: https://doi.org/10.64898/2026.10.01.756022

The paper is under review. This page will give the journal citation once it is
published; until then, please cite the preprint.

```bibtex
@article{mcinerney2026craic,
  author  = {McInerney, James O.},
  title   = {{CRAIC}: interactive interrogation of multiple sequence alignment uncertainty},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.10.01.756022},
  note    = {Preprint}
}
```

The same citation is in the app (**Help ▸ About CRAIC and how to cite it…**, which can
copy it for you) and behind GitHub's **Cite this repository** button on the
[repository](https://github.com/mol-evol/craic); `craic --version` and `craic --help`
point to this page.

### Please cite the methods you use, too

CRAIC puts other people's methods in front of you. If your results depend on one of
them, cite it as well:

- the pair-HMM posteriors and consistency transformation: ProbCons (Do et al., 2005,
  *Genome Research* 15:330–340);
- the stability score's reversed-sequence replicates: heads-or-tails (Landan & Graur,
  2007, *Molecular Biology and Evolution* 24:1380–1383);
- any external aligner you ran through CRAIC: MAFFT, MUSCLE, Clustal Omega, ClustalW,
  ProbCons or PRANK;
- any external column score you ran through CRAIC: TCS (Chang et al., 2014,
  *Molecular Biology and Evolution* 31:1625–1637), ZORRO (Wu et al., 2012, *PLoS ONE*
  7:e30288) with FastTree (Price et al., 2010, *PLoS ONE* 5:e9490), or GUIDANCE2
  (Sela et al., 2015, *Nucleic Acids Research* 43:W7–W14);
- rule-based trimming: trimAl (Capella-Gutiérrez et al., 2009) or Gblocks (Castresana,
  2000); outlier sequences: OD-seq (Jehl et al., 2015).

## Licence

CRAIC is free and open-source software under the
[MIT licence](https://github.com/mol-evol/craic/blob/main/LICENSE). © 2026 James McInerney.

## Bugs and suggestions

Please open an issue at <https://github.com/mol-evol/craic/issues>.
