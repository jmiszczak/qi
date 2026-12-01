(* Simple statevector VQE example using QINisq. *)
$Path = Prepend[$Path, DirectoryName[$InputFileName]];
Needs["QINisq`"];

(* Hamiltonian: H = Z1 Z2 + 0.7 X1 + 0.3 Z2. *)
hamiltonian = KroneckerProduct[sz, sz] +
   0.7 KroneckerProduct[sx, id] +
   0.3 KroneckerProduct[id, sz];

(* A four-parameter, two-qubit hardware-efficient ansatz. Qubit 1 is the
   left tensor factor, matching QINisq's gate and statevector convention. *)
ansatz[theta_List] := Module[{qc = {2}},
  Q[RY[theta[[1]]], {1}, qc];
  Q[RY[theta[[2]]], {2}, qc];
  Q[CX, {{1}, {2}}, qc];
  Q[RY[theta[[3]]], {1}, qc];
  Q[RY[theta[[4]]], {2}, qc];
  qc
];

energy[theta_List] := Module[{state},
  state = QState[ansatz[theta]];
  Re[Conjugate[state].hamiltonian.state]
];

(* Classical outer loop: Nelder-Mead optimization of the exact statevector
   expectation value (sampling noise can be added with QMeasure/QCounts). *)
result = NMinimize[
  {energy[{t1, t2, t3, t4}],
   -Pi <= t1 <= Pi && -Pi <= t2 <= Pi &&
   -Pi <= t3 <= Pi && -Pi <= t4 <= Pi},
  {t1, t2, t3, t4},
  Method -> "NelderMead"
];

Print["VQE energy estimate: ", result[[1]]];
Print["Optimized parameters: ", {t1, t2, t3, t4} /. result[[2]]];
Print["Exact ground-state energy: ", Min[Eigenvalues[hamiltonian]]];
