# Export SmallGroups of order <= MAXORDER as small-degree permutation groups: all abelian groups, and the
# non-abelian ones for orders with at most MAXCOUNT groups.  Run: gap -q scripts/export_smallgroups.g  (writes ./smallgroups.tsv)
# Each line: order <TAB> index <TAB> StructureDescription <TAB> degree <TAB> generators (0-based cycles, ';'-separated)
#            [<TAB> primary decomposition, abelian groups only]
MAXORDER := 200;; MAXCOUNT := 300;;
OUT := OutputTextFile("smallgroups.tsv", false);;
SetPrintFormattingStatus(OUT, false);
Cyc0 := function(p, deg)
  local s, c, x;
  s := "";
  for c in Cycles(p, [1..deg]) do
    if Length(c) > 1 then
      Append(s, Concatenation("(", JoinStringsWithSeparator(List(c, x -> String(x - 1)), ","), ")"));
    fi;
  od;
  return s;
end;;
for n in [2..MAXORDER] do
  for G in AllSmallGroups(n, IsAbelian, true) do
    inv := AbelianInvariants(G);; deg := 0;; gens := [];;
    for q in inv do
      Add(gens, Concatenation("(", JoinStringsWithSeparator(List([deg..deg + q - 1], String), ","), ")"));
      deg := deg + q;
    od;
    PrintTo(OUT, n, "\t", IdGroup(G)[2], "\t", StructureDescription(G), "\t", deg, "\t",
          JoinStringsWithSeparator(gens, ";"), "\t",
          JoinStringsWithSeparator(List(inv, q -> Concatenation("C", String(q))), " x "), "\n");
  od;
  if NumberSmallGroups(n) <= MAXCOUNT then
    for i in [1..NumberSmallGroups(n)] do
      G := SmallGroup(n, i);
      if not IsAbelian(G) then
        P := Image(SmallerDegreePermutationRepresentation(Image(IsomorphismPermGroup(G))));
        deg := LargestMovedPoint(P);
        gens := SmallGeneratingSet(P);
        PrintTo(OUT, n, "\t", i, "\t", StructureDescription(G), "\t", deg, "\t",
              JoinStringsWithSeparator(List(gens, g -> Cyc0(g, deg)), ";"), "\n");
      fi;
    od;
  fi;
od;
CloseStream(OUT);
QUIT;
