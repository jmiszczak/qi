#!/usr/local/bin/wolframscript -format OutputForm -f
(* Generate FUNCTIONS.md from package usage declarations.
   Usage: wolframscript -file qigenmd.wl QI.m QIExtras.m QINisq.m *)

Clear[usageEntries, usageEnd, packageName, markdownSection];

usageStartPattern = RegularExpression[
  "(?m)^[A-Za-z$][A-Za-z0-9$]*::usage\\s*="
];
usageNamePattern = RegularExpression["[A-Za-z$][A-Za-z0-9$]*::usage"];
packagePattern = RegularExpression["BeginPackage\\[\\s*\"([^\"]+)\""];

usageEnd[source_String, start_Integer, limit_Integer] := Module[
  {i = start, inString = False, escaped = False, ch},
  While[i <= limit,
    ch = StringTake[source, {i}];
    If[inString,
      Which[
        escaped, escaped = False,
        ch === "\\", escaped = True,
        ch === "\"", inString = False
      ],
      Which[
        ch === "\"", inString = True,
        ch === ";", Return[i - 1]
      ]
    ];
    i++
  ];
  limit
];

usageEntries[source_String] := Module[
  {positions, entries, header, symbol, exprStart, limit, expr},
  positions = StringPosition[source, usageStartPattern];
  entries = Table[
    header = StringTake[source, positions[[i]]];
    symbol = StringDrop[StringCases[header, usageNamePattern][[1]], -7];
    exprStart = positions[[i, 2]] + 1;
    limit = If[i < Length[positions], positions[[i + 1, 1]] - 1, StringLength[source]];
    expr = StringTrim[StringTake[source, {exprStart, usageEnd[source, exprStart, limit]}]];
    {symbol, expr},
    {i, Length[positions]}
  ];
  SortBy[entries, ToLowerCase[First[#]] &]
];

packageName[source_String, file_String] := Module[{match},
  match = StringCases[source, packagePattern -> "$1"];
  If[match === {}, FileBaseName[file], StringReplace[First[match], "`" -> ""]]
];

markdownSection[file_String] := Module[{source, package, entries, body},
  source = Import[file, "Text"];
  package = packageName[source, file];
  entries = usageEntries[source];
  body = StringRiffle[
    ("### " <> #[[1]] <> "\n\n```mathematica\n" <>
      #[[1]] <> "::usage = " <> #[[2]] <> ";\n```") & /@ entries,
    "\n\n"
  ];
  "## " <> package <> "\n\n" <> body
];

inputFiles = Select[$ScriptCommandLine, StringMatchQ[#, ___ ~~ ".m"] &];
If[inputFiles === {},
  Print["Usage: wolframscript -file qigenmd.wl file1.m [file2.m ...]"];
  Exit[1]
];

inputFiles = ExpandFileName /@ inputFiles;
If[!And @@ (FileExistsQ /@ inputFiles),
  Print["Error: one or more input files do not exist: ", inputFiles];
  Exit[1]
];

sections = markdownSection /@ inputFiles;
header = "# Function reference\n\nAlphabetical list of documented symbols and their usage strings copied from the supplied package files. The package files document constants as well as functions.\n\n";
Export["FUNCTIONS.md", header <> StringRiffle[sections, "\n\n"] <> "\n", "Text"];
Print["Generated FUNCTIONS.md from ", Length[inputFiles], " package file(s)."];
