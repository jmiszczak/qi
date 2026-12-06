#!/usr/local/bin/wolframscript -format OutputForm -f
Needs["QINisq`"]

InitQC[3]

Q[H, {1}]
Q[CX, {{1}, {2}}]

state = QState[QC];

samples = QMeasure[QC, 100];

counts = QCounts[QC, 100];

Print[counts]
