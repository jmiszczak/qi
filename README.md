

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3988569.svg)](https://doi.org/10.5281/zenodo.3988569)

# QI

QI is a package written in the Wolfram Language for the Mathematica computer algebra system. It supports symbolic analysis of quantum states and operations.

## Installation

Package functionality is defined in the `QI.m`, `QIExtras.m`, `QINisq.m`, and `QIWalks.m` files. Place them in the `Applications` subdirectory of the `.Mathematica`, `.Wolfram` or `.WolframEngine` directory on Unix-based systems. For example, with [Wolfram Engine 15.0](https://www.wolfram.com/engine/) for Linux, the appropriate directory is `$HOME/.WolframEngine/Application`.

**Note:** Check the value of `$Path` variable, gives includes the list of directories to search in attempting to find an external files.

## Basic usage

The main package can be loaded as

```mathematica
Needs["QI`"]
```

For example, `QI` can generate a random mixed state and calculate its von Neumann entropy:

```mathematica
rho = RandomState[2];
QuantumEntropy[rho]
```

## QIExtras - additional functions

Additional functions are available in the `QIExtras` package.

```mathematica
Needs["QIExtras`"]
```

For example, `QIExtras` provides computational-basis kets and maximally mixed states:

```mathematica
Ket[1, 2]       (* |1> in a two-dimensional space *)
MaxMix[2]       (* maximally mixed qubit state *)
```

## QINisq - building and simulating quantum circuits

Functions relevant for NISQ computing are available in `QINisq` package.
```mathematica
Needs["QINisq`"]
```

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

### Quantum walks

Basic functionality for simulating unitary quantum walks is available in the `QIWalks` package.
```mathematica
Needs["QIWalks`"]
```
**Note:** `QIWalks` is still under development.

## Usage examples

The [`demos/`](demos/) directory includes several usage examples for `QI.m`, `QIExtras.m`, and `QINisq.m`. Description of examples can be found in [README.md in demos/](demos/README.md).

**Note:** The provided usage examples assume that [WolframScript](https://www.wolfram.com/wolframscript/) is installed at `/usr/local/bin/wolframscript`.


## Documentation

Documentation, including description of all functions, is available in `doc` subdirectory.

## Cite us

J.A. Miszczak, Z. Puchała, P. Gawron, *QI package for analysis of quantum states and operations, 2011-*, https://github.com/jmiszczak/qi

Parts of the packages were also described in:

- J.A. Miszczak, *Singular values decomposition and matrix reorderings in quantum information theory*, International Journal of Modern Physics C, Vol. 22, No. 09, pp. 897-918 (2011). DOI:[10.1142/S0129183111016683](https://doi.org/10.1142/S0129183111016683), arXiv:[1011.1585](https://arxiv.org/abs/1011.1585).

```bibtex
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
- Jarosław Adam Miszczak, *Symbolic quantum programming for supporting applications of quantum computing technologies*, Companion proceedings of the 7th international conference on the art, science, and engineering of programming. 2023. DOI:[10.1145/3594671.3594688](https://doi.org/10.1145/3594671.3594688) arXiv:[2302.09401](https://doi.org/10.48550/arXiv.2302.09401) 

```bibtex
@inproceedings{10.1145/3594671.3594688,
  author = {Miszczak, Jaros{\l}aw Adam},
  title = {Symbolic Quantum Programming for Supporting Applications of Quantum Computing Technologies},
  year = {2023},
  publisher = {Association for Computing Machinery},
  url = {https://doi.org/10.1145/3594671.3594688},
  doi = {10.1145/3594671.3594688},
  booktitle = {Companion Proceedings of the 7th International Conference on the Art, Science, and Engineering of Programming},
  pages = {101–108},
  numpages = {8},
  location = {Tokyo, Japan},
  series = {Programming '23}
}
```
