#!/bin/bash
# Builds the preview variational_time_adaptive_3d.pdf: the paper with the section of the
# three-dimensional example (section_3d.tex) before the summary, and its two references.
# The main file variational_time_adaptive.tex is not changed.
cd "$(dirname "$0")"
python3 - <<'PY'
s = open("../variational_time_adaptive.tex").read()
s = s.replace("\\section{Summary and outlook}", "\\input{section_3d}\n\n\\section{Summary and outlook}", 1)
s = s.replace("\\usepackage{cleveref}", "\\usepackage{cleveref}\n\\graphicspath{{./}{../}}", 1)
bib = r"""
\bibitem{JS09}
V.~John, E.~Schmeyer,
On finite element methods for 3D time-dependent convection--diffusion--reaction equations with
small diffusion,
in: BAIL 2008 -- Boundary and Interior Layers, Lect. Notes Comput. Sci. Eng. 69, Springer, Berlin,
2009, pp. 173--181.
\ifdraft\textsf{[from a reference list, to verify]}\fi

\bibitem{GR09}
C.~Geuzaine, J.-F.~Remacle,
Gmsh: a 3-D finite element mesh generator with built-in pre- and post-processing facilities,
Int. J. Numer. Methods Eng. 79 (2009) 1309--1331.
\ifdraft\textsf{[to verify]}\fi

\end{thebibliography}"""
s = s.replace("\\end{thebibliography}", bib.strip("\n"), 1)
open("variational_time_adaptive_3d.tex", "w").write(s)
PY
pdflatex -interaction=nonstopmode variational_time_adaptive_3d.tex > /dev/null 2>&1
pdflatex -interaction=nonstopmode variational_time_adaptive_3d.tex > /dev/null 2>&1
grep -E "Output written|undefined|Error|^!" variational_time_adaptive_3d.log | sort | uniq -c | head
