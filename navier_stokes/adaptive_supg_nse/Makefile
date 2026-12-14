# Adaptive SUPG/PSPG/grad-div method for the time-dependent Navier-Stokes equations (combined draft).
#   make figures   the figures that runs/ fully covers (all but Figures 6a, 6b, 7a, 7b; see README.md)
#   make pdf       compile adaptive_supg_nse_combined.tex
# Needs python3 with numpy and matplotlib, and pdflatex.
PY = python3

all: figures pdf

# fig6 fig6b fig7a fig7b need mesh files that are not (all) in runs/: drawing them from runs/ would
# replace the paper's versions by incomplete ones, so they are left out here
FIGS = fig1 fig2 fig3 fig4 fig5 fig8 fig8b fig9 fig10 fig10b fig11

figures:
	$(PY) scripts/layer_switch_paper_figures.py --root runs --out figures $(FIGS)

# selected figures (manuscript numbering), e.g.  make fig FIG="fig2 fig10b"
fig:
	$(PY) scripts/layer_switch_paper_figures.py --root runs --out figures $(FIG)

pdf:
	pdflatex -interaction=nonstopmode adaptive_supg_nse_combined.tex >/dev/null
	pdflatex -interaction=nonstopmode adaptive_supg_nse_combined.tex | grep -E "Output|Error" || true

clean:
	rm -f *.aux *.log *.out

.PHONY: all figures fig pdf clean
