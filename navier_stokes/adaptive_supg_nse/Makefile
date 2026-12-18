# Adaptive SUPG/PSPG/grad-div method for the time-dependent Navier-Stokes equations (combined draft).
#   make figures   the figures that runs/ fully covers (all but Figures 6a, 6b, 7a, 7b; see README.md)
#   make pdf       compile adaptive_supg_nse_combined.tex (backup) and adaptive_supg_nse_full.tex
#   make full      compile adaptive_supg_nse_full.tex only (Examples 1-3)
#   make ex3-figures  rebuild the Example 3 figures in ../two_inlets and copy them to figures/ex3_*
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

pdf: full
	pdflatex -interaction=nonstopmode adaptive_supg_nse_combined.tex >/dev/null
	pdflatex -interaction=nonstopmode adaptive_supg_nse_combined.tex | grep -E "Output|Error" || true

full:
	pdflatex -interaction=nonstopmode adaptive_supg_nse_full.tex >/dev/null
	pdflatex -interaction=nonstopmode adaptive_supg_nse_full.tex | grep -E "Output|Error" || true

main:
	pdflatex -interaction=nonstopmode main.tex >/dev/null
	pdflatex -interaction=nonstopmode main.tex | grep -E "Output|Error" || true

TI = ../two_inlets
ex3-figures:
	$(MAKE) -C $(TI) figures
	cp $(TI)/fig/fig_qoi.pdf figures/ex3_qoi.pdf
	cp $(TI)/fig/fig_adapt.pdf figures/ex3_adapt.pdf
	cp $(TI)/fig/fig_inletB.pdf figures/ex3_inletB.pdf
	cp $(TI)/fig/fig_mesh_std.pdf figures/ex3_mesh_std.pdf
	cp $(TI)/fig/fig_mesh_bstart.pdf figures/ex3_mesh_bstart.pdf
	cp $(TI)/flow_standard.png figures/ex3_flow_standard.png
	cp $(TI)/fig/numbers.tex figures/ex3_numbers.tex

clean:
	rm -f *.aux *.log *.out

.PHONY: all figures fig pdf full main ex3-figures clean
