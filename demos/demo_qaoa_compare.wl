#!/usr/local/bin/wolframscript -format OutputForm -f
(* One-layer QAOA for MaxCut on a triangle, simulated with QINisq. *)
Needs["QINisq`"];

nQubits = 3;
edges = {{1, 2}, {2, 3}, {1, 3}};

(* Cost is the number of edges cut by a computational-basis bit string. *)
cutValue[bits_List] := Total[Boole[bits[[#[[1]]]] != bits[[#[[2]]]]] & /@ edges];

qaoaCircuit[{gamma_?NumericQ, beta_?NumericQ}] := Module[{qc = {nQubits}},
  Q[H, Range[nQubits], qc];
  (* Cost unitary exp(-i gamma (I-Zi Zj)/2) per edge.  It is implemented
     as CX-RZ-CX; the global phase is omitted. *)
  Do[
    Q[CX, {{edge[[1]]}, {edge[[2]]}}, qc];
    Q[RZ[gamma], {edge[[2]]}, qc];
    Q[CX, {{edge[[1]]}, {edge[[2]]}}, qc],
    {edge, edges}
  ];
  (* Mixer unitary exp(-i beta X) on every qubit. *)
  Do[Q[RX[2 beta], {q}, qc], {q, nQubits}];
  qc
];

expectedCut[{gamma_?NumericQ, beta_?NumericQ}] := Module[{state, probabilities},
  state = QState[qaoaCircuit[{gamma, beta}]];
  probabilities = Abs[state]^2;
  Total[MapThread[#1 cutValue[IntegerDigits[#2, 2, nQubits]] &, 
    {probabilities, Range[0, 2^nQubits - 1]}]]
];

optimalCut = Max[cutValue /@ Tuples[{0, 1}, nQubits]];

(* Compare several derivative-free classical optimizers on the same exact
   statevector objective and parameter bounds. *)
methods = {"NelderMead", "DifferentialEvolution", "SimulatedAnnealing"};
SeedRandom[2026];
optimizationResults = Table[
  timing = AbsoluteTiming[
    result = NMaximize[
      {expectedCut[{gamma, beta}], 0 <= gamma <= Pi && 0 <= beta <= Pi},
      {gamma, beta}, Method -> method
    ]
  ];
  <|"Method" -> method, "ExpectedCut" -> N[result[[1]]],
    "Parameters" -> N[{gamma, beta} /. result[[2]]],
    "Seconds" -> timing[[1]]|>,
  {method, methods}
];

(* Use the first method's best parameters for the displayed sample counts. *)
parameters = optimizationResults[[1]]["Parameters"];
finalCircuit = qaoaCircuit[parameters];

Print["Graph edges: ", edges];
Print["QAOA layer count: 1"];
Print["Exact MaxCut value: ", optimalCut];
Print["Classical optimizer comparison (exact statevector objective):"];
Print["{method, expected cut, {gamma,beta}, seconds}"];
Print[({#Method, #ExpectedCut, #Parameters, #Seconds} &) /@ optimizationResults];
Print["1000-shot bit-string counts: ", QCounts[finalCircuit, 1000]];
