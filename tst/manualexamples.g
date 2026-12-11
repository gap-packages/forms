# Return the examples in the manual, one list per chapter, as later examples
# use variables of earlier ones.
#
# The chapters are read one by one, as forms.xml includes title.xml, which only
# AutoDoc generates. Their entities are defined in forms.xml, hence unknown
# here; the parser warns about them, but they do not occur in examples.
local dir, level, exs;

dir := DirectoriesPackageLibrary("forms", "doc")[1];

level := InfoLevel(InfoXMLParser);
SetInfoLevel(InfoXMLParser, 0);
exs := Concatenation(List(
    [ "intro.xml", "examples.xml", "theory.xml", "construct_basic.xml",
      "morphisms.xml" ],
    file -> ExtractExamples(dir, file, [], "Chapter")));
SetInfoLevel(InfoXMLParser, level);

return exs;
