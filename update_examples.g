##  Replace the output of the examples in the manual by what this GAP prints.
##  Run it via "make update-examples", then review the changes to doc/*.xml.

LoadPackage("forms");
RunExamples(
    ReadAsFunction(Filename(DirectoriesPackageLibrary("forms", "tst"),
                            "manualexamples.g"))(),
    rec(width := 80,
        # rewrite only examples whose output really changed
        compareFunction := "uptowhitespace",
        # else the newline after <![CDATA[ becomes an empty "gap> " line
        ignoreComments := true,
        changeSources := true));
QUIT;
