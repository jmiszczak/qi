

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3988569.svg)](https://doi.org/10.5281/zenodo.3988569)



# QI

QI is a package for Mathematica computer algebra system developed to support symbolic analysis of quantum states and operations.

## Usage

Package functionality is defined in the `QI.m`, `QIExtras.m`, `QINisq.m`, and `QIWalks.m` files, which should be placed in the `Applications` subdirectory of the `.Mathematica` directory (on Unix-based systems).

The main package can be loaded
```
<<QI`
```

Less common functionality is available in `QIExtras` package

```
<<QIExtras`
```

Functions relevant for NISQ computing are available in `QINisq` package.
```
<<QINisq`
```

### Building and simulating a circuit

`QINisq` represents a circuit as a qubit count followed by gate instructions. Qubit indices start at 1, and qubit 1 is the leftmost bit in measurement results.

```mathematica
InitQC[2];
Q[H, {1}];
Q[CX, {{1}, {2}}];
state = QState[QC];             (* Bell statevector *)
samples = QMeasure[QC, 100];    (* 100 bit-string outcomes *)
counts = QCounts[QC, 100];      (* outcome -> count association *)
```

`QState[qc, input]` also accepts an explicit statevector or a computational basis index (zero-based). `QMeasure[state, shots]` samples an already computed statevector.

Basic functionality for simulating unitary quantum walks is available in the `QIWalks` package.
```
<<QIWalks`
```

## Documentation

Documentation, including description of all functions, is available in `doc` subdirectory.

## Cite us

J.A. Miszczak, Z. Puchała, P. Gawron, *QI package for analysis of quantum states and operations, 2011-*, https://github.com/iitis/qi

Parts of the packages were also described in
J.A. Miszczak, *Singular values decomposition and matrix reorderings in quantum information theory*, International Journal of Modern Physics C, Vol. 22, No. 09, pp. 897-918 (2011). DOI:[10.1142/S0129183111016683](https://doi.org/10.1142/S0129183111016683), arXiv:[1011.1585](https://arxiv.org/abs/1011.1585).

```
@article{miszczak2011singular,
  title={Singular value decomposition and matrix reorderings in quantum information theory},
  author={Miszczak, Jaros{\l}aw Adam},
  journal={International Journal of Modern Physics C},
  volume={22},
  number={09},
  pages={897--918},
  year={2011},
  publisher={World Scientific},
  doi = {10.1142/S0129183111016683},
  url = {https://arxiv.org/abs/1011.1585}
}
```
