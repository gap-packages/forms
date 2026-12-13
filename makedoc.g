##  this creates the documentation, needs: GAPDoc package, latex, pdflatex,
##  mkindex, dvips
##  
##  Call this with GAP.
##
## Note that this will write files in the doc directory of the forms package
## tree. Under decent operating systems, you need sufficient permissions to do.
## Executing this is NOT necessary for the installation of the package "forms".
## Run this from the directory of the package using "gap makedoc.g"

if fail = LoadPackage("AutoDoc", ">= 2019.04.10") then
    Error("AutoDoc 2019.04.10 or newer is required");
fi;
AutoDoc(rec(
    scaffold := rec(
        includes := [
            "intro.xml",
            "examples.xml",
            "theory.xml",
            "construct_basic.xml",
            "morphisms.xml",
        ],
        bib := "forms",
        entities := rec(
            pg := "\\mathrm{PG}",
            go := "\\mathrm{GO}",
            gf := "\\mathrm{GF}",
            gl := "\\mathrm{GL}",
            rad := "\\mathrm{Rad}",
            gfq := "<Alt Only=&#34;Text&#34;><M>GF(q)</M></Alt><Alt Only=&#34;LaTeX&#34;><M>&gf;(q)</M></Alt><Alt Only=&#34;HTML MathJax&#34;><M>&gf;(q)</M></Alt><Alt Only=&#34;HTML noMathJax&#34;>GF(q)</Alt>",
            gldq := "<Alt Only=&#34;Text&#34;><M>GL(d,q)</M></Alt><Alt Only=&#34;LaTeX&#34;><M>&gl;(d,q)</M></Alt><Alt Only=&#34;HTML MathJax&#34;><M>&gl;(d,q)</M></Alt><Alt Only=&#34;HTML noMathJax&#34;>GL(d,q)</Alt>",
            radf := "<Alt Only=&#34;Text&#34;><M>Rad(f)</M></Alt><Alt Only=&#34;LaTeX&#34;><M>&rad;(f)</M></Alt><Alt Only=&#34;HTML MathJax&#34;><M>&rad;(f)</M></Alt><Alt Only=&#34;HTML noMathJax&#34;>Rad(f)</Alt>",
            vmodradf := "<Alt Only=&#34;Text&#34;><M>V/Rad(f)</M></Alt><Alt Only=&#34;LaTeX&#34;><M>V/&rad;(f)</M></Alt><Alt Only=&#34;HTML MathJax&#34;><M>V/&rad;(f)</M></Alt><Alt Only=&#34;HTML noMathJax&#34;>V/Rad(f)</Alt>",
            vmodradq := "<Alt Only=&#34;Text&#34;><M>V/Rad(Q)</M></Alt><Alt Only=&#34;LaTeX&#34;><M>V/&rad;(Q)</M></Alt><Alt Only=&#34;HTML MathJax&#34;><M>V/&rad;(Q)</M></Alt><Alt Only=&#34;HTML noMathJax&#34;>V/Rad(Q)</Alt>",
        ),
    ),
    gapdoc := rec( LaTeXOptions := rec( LateExtraPreamble := "\\usepackage{url}" ) ),
));
QUIT;

