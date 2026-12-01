# Outstanding code and API fixes

## Executable defects

- ~~`QI.m`: `BlochToState` sends `StateFromBlochVector::argerr`, but only `BlochToState::argerr` is defined~~.
- ~~`QI.m`: `RandomKet[{d1, d2}, "MaxEnt"]` applies an extra square root to its Schmidt coefficients and returns an unnormalized ket.~~
- ~~`QI.m`: `Unvec[v]` for a non-square vector evaluates `Mod[Length[v], 0]` rather than reporting a controlled argument error.~~
- ~~`QIExtras.m`: `QFT` omits the `1/Sqrt[n]` normalization, so it is not unitary.~~
- `QIExtras.m`: `QubitBitphaseflipChannel` requires an unused `dim` argument despite its documented two-argument API.
- `QIExtras.m`: `RandomMaximallyEntangledNumericalRange` calls undefined `RandomEntangledUnitVector`.

### Newly identified executable defects

- `QI.m`: `Unvec` contains debug `Print[cols]` statements left in both branches of its `Which` clause (lines 479 and 482); every call to `Unvec` will print the column count to stdout as a side effect.

- `QI.m`: `Fidelity[a, b]` computes `(Tr[Sqrt[a.b]])^2` via `(Plus @@ Sqrt[Eigenvalues[a.b]])^2`. This formula is only correct when at least one of the states is pure. For two mixed states the correct formula is `(Tr[MatrixSqrt[MatrixSqrt[a].b.MatrixSqrt[a]]])^2`. With two mixed states the current code can return complex values or wrong results because the eigenvalues of `a.b` need not be real and non-negative.

- `QI.m`: `BlochToState` calls `Beep[]` on invalid input (line 712). Library functions should not produce audio side effects; the call should be removed.

- `QI.m`: `SuperoperatorToKraus[m]` does not filter near-zero eigenvalues before computing `Unres[#/Norm[#]]`. When an eigenvalue is zero (or numerically tiny), its eigenvector normalization produces `0/0`, returning `Indeterminate` Kraus operators. The function should discard eigenpairs with eigenvalues below a numerical threshold.

- `QI.m`: `RandomState[d, "Bures"]` (line 842) applies `Chop` and `ConjugateTranspose` to the un-normalized matrix `A`, then divides by `Tr[A]` which was computed before `Chop`. Because `Chop` can zero-out small entries, the resulting matrix may no longer have trace 1. The normalization should be `A = A/Tr[A]` first, then `Chop`.

- `QI.m`: `SpecialUnitary[d, params]` builds sub-matrices `e[[r,s]]` for all pairs `(r,s)` in a `Do` loop, but the subsequent product loop (lines 748–751) only ever accesses `e[[r, r+1]]`, ignoring all other sub-matrices. The parametrization appears incomplete for `d > 2`.

- `QIExtras.m`: `QFT[n]` uses index ranges `{i, 1, n}` and `{k, 1, n}`, producing entries `ω^(i*k)` for `i,k ∈ {1,…,n}`. The standard DFT/QFT matrix requires `i,k ∈ {0,…,n−1}`. The current implementation yields a matrix that differs from the unitary QFT by a phase twist on every entry.

- `QIExtras.m`: `Ketbra[i, j, dim]` is implemented as `KroneckerProduct[Ket[i,dim], Ket[j,dim]]` (line 324), which produces `|i⟩ ⊗ |j⟩` — a tensor product, not the rank-1 operator `|i⟩⟨j|`. The correct implementation should be `Outer[Times, Ket[i,dim], Conjugate[Ket[j,dim]]]` or equivalently `{Ket[i,dim]} \[ConjugateTranspose] . {Ket[j,dim]}` transposed appropriately.

- `QIExtras.m`: `ProbBuresNorm[N_]` (line 512) uses `N_` as a formal parameter name, shadowing Mathematica's built-in `N` (numeric evaluation). Inside the function body the symbol `N` will refer to the local pattern variable, breaking any numeric coercions. The parameter should be renamed (e.g., `n_` or `dim_`).

- `QIExtras.m`: `IsotropicState` reports errors via `WernerState::argerr` (line 354) instead of its own `IsotropicState::argerr`. The error message will incorrectly attribute the problem to `WernerState`. The dedicated message tag `IsotropicState::argerr` is defined on line 357 but never triggered.

- `QI.m`: `VectorSchmidtDecomposition` extracts left singular vectors as `u\[Transpose][[1;;snum]]` (line 521). For a complex matrix `u`, the correct basis vectors are the rows of `u†` (`u\[ConjugateTranspose]`), not `u^T`. For real inputs the results coincide; for complex state vectors the returned Schmidt vectors may be wrong.

- `QI.m`: `wh = {{1,1},{1,-1}}` (line 417) is not normalized: it is missing the `1/Sqrt[2]` factor required for it to be a unitary Hadamard gate. Any code using `wh` as a gate will apply an unnormalized operation.


## Documentation/API inaccuracies

~~- `QI.m`: `RandomState` documents induced-measure parameter `K > 2`, while the implementation accepts `K >= d`.~~
~~- `QI.m`: the `ApplyChannel` usage string misspells its own exported name as `ApplayChannel`.~~
~~- `QI.m`: `ApplyKraus` and `ApplyChannel` usage strings reference nonexistent `ApplyUnitary`.~~
~~- `QIExtras.m`: the `Log0` usage text says `Log0[0]` is `1`; its implementation returns `0`.~~
~~- `QIExtras.m`: the `RandomProductNumericalRange` usage string documents `RandomLocalNumericalRange` instead.~~


- `QI.m`: `SpecialUnitary::usage` (line 201) is missing a trailing semicolon, so it is parsed as an expression rather than a statement. In Mathematica this silently evaluates the assignment but the lack of `;` may suppress no output in package context — however it is a style defect and may cause parsing issues.

- `QIExtras.m`: `ReshufflePermutationPrim::usage` (line 79) documents the function as `ReshufflePermutation2[dim1,dim2]` in its usage text, but the actual symbol name is `ReshufflePermutationPrim`. The usage string should use the correct name.

- `QIExtras.m`: `QubitBitphaseflipChannel::usage` (line 126) references `QubitPhaseflipKraus` in its "See also" rather than `QubitBitphaseflipKraus`.


## Future work

- `QIWalks.m`: usage-message conversion targets `QINisq` symbols instead of `QIWalks` symbols.
- `QIWalks.m`: two nested private contexts are opened but only one is closed, leaving the context stack unbalanced.
- `QIWalks.m`: a walk with zero steps still applies the walk operator once instead of returning its input state.

- `QINisq.m`: `QTransGate` and `QTransCGate` usage headers incorrectly name `QRunCGate`.
- `QINisq.m`: `Gate` localizes `id`, shadowing QI's identity matrix; untargeted qubits are therefore not represented by identity operators.
- ~~`QINisq.m`: `H[]` uses `1/2 wh` rather than `wh/Sqrt[2]`, so it is not unitary.~~
- `QINisq.m`: `Toff` is a matrix value while the public API documents `Toff[]`; the documented call does not evaluate.
- `QINisq.m`: `InitQC[dim, name]` ignores `name` and always resets `QC`.
- `QINisq.m`: `QTrans` combines multiple strings with `Dot`, producing an unevaluated dot expression instead of transpiled output.
- `QINisq.m`: `TruncatedFidelity` documents `delta` as controlling eigensystem accuracy, but does not pass it to `Chop[Eigensystem[rho]]`.

## QINisq roadmap

- Add circuit validation for qubit indices, gate dimensions and unitarity, and control/target overlap. Specify and enforce qubit ordering consistently.
- Fix `QTrans` so it returns usable transpiled circuits rather than formatted strings combined with `Dot`.
- Add realistic noise simulation, including gate errors, readout errors and idle-time noise, using Kraus operators or density-matrix evolution. Reuse the one-qubit Kraus operators already available in `QIExtras.m` where appropriate.
- Support measurements during circuit execution: selected-qubit measurement, state collapse, classical-bit storage and conditional branching based on measurement results.
- Add device-aware compilation with native gate sets, qubit connectivity and optional gate-error rates. Decompose unsupported gates, route two-qubit operations, and report resulting circuit depth and gate counts.
- Replace dense full-register matrix construction with direct statevector gate application to improve simulation scaling.
- Return structured simulation results with counts, probabilities and run metadata; support reproducible random seeds.
- Add correctness examples or tests for Bell states, noisy circuits and measurement behavior.

## Examples and demos

### Examples
- prepare VQE - basci example added
- prepare QAOA
- Gvover added

### Examples (QI)
- add teleportation
- add Deutch-Jozsa

### Transpilation
- add debug target
- add Qiskit target