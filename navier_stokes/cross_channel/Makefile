# Cross channel (ParMooN Example_TimeNSE2D 39): figures from runs/std and the setup document.
#   make figures   fig/cc_*: run std (sketch times, T = 2); fig/long/cc_*: run long (switch on
#                  [10, 13], T = 20) with the mirror check cc_mirror.pdf;
#                  fig/a8/cc_*: run a8 (arms of length 8, switch on [10, 13], T = 30);
#                  fig/a8_long/cc_*: run a8_long (switch on [25, 28], T = 50; mirror check)
# The runs come from ParMooN-2026 scripts/navier_stokes/time_dependent/condor/cross_channel.sub; collect_cross_channel.sh
# there copies them into runs/<name> (the snapshot times below must match its TIMES table).
#   make pdf       compile cross_channel_setup.tex
PY = python3
all: figures pdf
figures:
	$(PY) scripts/cross_channel_figures.py runs/std fig --times 0.25 0.5 1.0 1.5 2.0
	$(PY) scripts/cross_channel_figures.py runs/long fig/long --times 5 10 11.5 13 20 \
	  --ramp 1 --switch 10 13 --out_dt 0.5 --mirror
	$(PY) scripts/cross_channel_figures.py runs/a8 fig/a8 --times 5 10 11.5 13 20 30 \
	  --ramp 1 --switch 10 13 --out_dt 0.5 --mirror --zoom 4
	@if [ -d runs/a8_long ]; then \
	  $(PY) scripts/cross_channel_figures.py runs/a8_long fig/a8_long --times 10 25 26.5 28 35 50 \
	    --ramp 1 --switch 25 28 --out_dt 0.5 --mirror --zoom 4; \
	else echo "runs/a8_long not there yet (ParMooN scripts/navier_stokes/time_dependent/condor/cross_channel.sub, collect_cross_channel.sh)"; fi
pdf:
	pdflatex -interaction=nonstopmode cross_channel_setup.tex >/dev/null
	pdflatex -interaction=nonstopmode cross_channel_setup.tex | grep -E "Output|Error" || true
clean:
	rm -f *.aux *.log *.out
.PHONY: all figures pdf clean
