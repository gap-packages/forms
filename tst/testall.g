LoadPackage("forms");

exclude := [];
if not IsBound(DescribesInvariantQuadraticForm) then
  # classic.tst should only run in 4.12
  Add( exclude, "adv/classic.tst" );
fi;

if not IsBound(ConformalSymplecticGroup) then
  # conformal.tst cannot run
  Add( exclude, "adv/conformal.tst" );
fi;

if not IsBound(ConformalOrthogonalGroup) then
  # conformal2.tst cannot run
  Add( exclude, "adv/conformal2.tst" );
fi;

ok := TestDirectory(DirectoriesPackageLibrary("forms", "tst"),
    rec(
      exclude := exclude,
      #rewriteToFile := true,  # enable this line to update tests
    ));

# The examples in the manual; "make update-examples" updates their output.
# Older GAP versions print some results differently.
if CompareVersionNumbers(GAPInfo.Version, "4.16") then
  exs := ReadAsFunction(Filename(DirectoriesPackageLibrary("forms", "tst"),
                                 "manualexamples.g"))();
  ok := RunExamples(exs, rec(width := 80, compareFunction := "uptowhitespace"))
        and ok;
fi;

if ok then
  QUIT_GAP(0);
fi;
FORCE_QUIT_GAP(1);
