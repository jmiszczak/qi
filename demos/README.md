# Demo scripts

Scripts in this directory demonstrate functionalities provided by `QI`, `QIExtras` and `QINisq`.

The scripts can be run with `WolframKernel -script <name>.wl`, or use the WolframScript command shown in each script's shebang. The examples require the QI package files to be available on `$Path`. See **Installation** section in [REDME.md file in the main directory](../README.md).

You can also run scripts from the Wolfram session using
```mathematica
Get["demo_name.wl"]
```


| Script | Description |
| --- | --- |
| `demo_basic.wl` | Introduces QI with computational-basis and Bell states, density matrices, and a bit-flip channel. |
| `demo_random.wl` | Generates random pure and mixed states, unitaries, orthogonal matrices, and a channel matrix with QI. |
| `demo_circuit.wl` | Builds a Bell circuit with QINisq and samples its computational-basis outcomes. |
| `demo_grover.wl` | Runs three-qubit Grover search for the marked bit string `101` and reports its probability and sample counts. |
| `demo_qaoa.wl` | Runs one-layer QAOA on a four-vertex square graph with a diagonal and compares its result with exact MaxCut. |
| `demo_qaoa_compare.wl` | Runs triangle MaxCut QAOA and compares Nelder-Mead, Differential Evolution, and Simulated Annealing optimizers. |
| `demo_vqe_1.wl` | Runs two-qubit VQE for a small Hamiltonian and compares the optimized energy with the exact ground-state energy. |
| `demo_vqe_2.wl` | Runs three-qubit VQE for a transverse-field Ising chain and reports optimized and exact ground-state energies plus sample counts. |

**Note:** The QAOA and VQE demos use exact statevector expectation values in their classical optimization loops. Their displayed measurement counts are sampled after optimization.
