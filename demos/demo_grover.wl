(* Grover search on three qubits using QINisq statevector simulation. *)
$Path = Prepend[$Path, DirectoryName[$InputFileName]];
Needs["QINisq`"];

nQubits = 3;
markedIndex = 5; (* zero-based computational-basis index; bit string 101 *)
nStates = 2^nQubits;
nIterations = Floor[(Pi/4) Sqrt[nStates]];

(* Phase oracle: flip the phase of exactly |markedIndex>.  The basis ordering
   is the same as QINisq's statevector ordering (qubit 1 is the left bit). *)
oracle = IdentityMatrix[nStates];
oracle[[markedIndex + 1, markedIndex + 1]] = -1;

(* Build the Grover circuit. Q[U, All] adds a full-register unitary U. *)
InitQC[nQubits];
Q[H, Range[nQubits]];
diffusion = 2 ConstantArray[1/nStates, {nStates, nStates}] - IdentityMatrix[nStates];
Do[
  Q[oracle, All];
  Q[diffusion, All],
  {nIterations}
];

finalState = QState[QC];
Print["Marked bit string: ", IntegerString[markedIndex, 2, nQubits]];
Print["Grover iterations: ", nIterations];
Print["Probability of marked state: ", Chop[Abs[finalState[[markedIndex + 1]]]^2]//N];
Print["Measurement counts: ", QCounts[QC, 1000]];
