#!/usr/local/bin/wolframscript -format OutputForm -f
(* VQE for a three-qubit transverse-field Ising chain using QINisq. *)
Needs["QINisq`"];

nQubits = 3;
(*Hamiltonian: H = -Z1 Z2 - Z2 Z3 - 0.6 (X1 + X2 + X3). *)
hamiltonian = -KroneckerProduct[sz, sz, id]
  - KroneckerProduct[id, sz, sz]
  - 0.6 (KroneckerProduct[sx, id, id]
    + KroneckerProduct[id, sx, id]
    + KroneckerProduct[id, id, sx]);

(* A two-layer hardware-efficient ansatz with nearest-neighbor entanglers. *)
ansatz[theta_List] := Module[{qc = {nQubits}},
  Do[Q[RY[theta[[q]]], {q}, qc], {q, nQubits}];
  Q[CX, {{1}, {2}}, qc];
  Q[CX, {{2}, {3}}, qc];
  Do[Q[RY[theta[[q + nQubits]]], {q}, qc], {q, nQubits}];
  qc
];

energy[theta_List] := Module[{state},
  state = QState[ansatz[theta]];
  Re[Conjugate[state].hamiltonian.state]
];

(* Classical outer loop minimizes the exact statevector expectation 
   using Nelder-Mead optimization. *)
result = NMinimize[
  {energy[{t1, t2, t3, t4, t5, t6}],
    And @@ Thread[-Pi <= {t1, t2, t3, t4, t5, t6} <= Pi]},
  {t1, t2, t3, t4, t5, t6},
  Method -> "NelderMead"
];

parameters = N[{t1, t2, t3, t4, t5, t6} /. result[[2]]];
finalCircuit = ansatz[parameters];

Print["Hamiltonian: transverse-field Ising chain, 3 qubits"];
Print["VQE energy estimate: ", N[result[[1]]]];
Print["Optimized parameters: ", parameters];
Print["Exact ground-state energy: ", N[Min[Eigenvalues[hamiltonian]]]];
Print["1000-shot bit-string counts: ", QCounts[finalCircuit, 1000]];
