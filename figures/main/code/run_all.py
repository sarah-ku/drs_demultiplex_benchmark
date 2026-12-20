"""Draw the six main figures. Each script writes its figure to ./output/ (Fig1_design_reference_sets.png and .pdf, and so on).
Usage: python run_all.py"""
import os, re, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
for script in ("fig1_aln80", "fig2_aln80_means", "fig3_aln80", "fig4_aln80", "fig5_aln80_bands_gains", "fig6_aln80_grid"):
    env = {k: v for k, v in os.environ.items() if not re.match(r"(MM|FIG\d)_", k)}   # no stray switches from the shell
    r = subprocess.run([sys.executable, os.path.join(HERE, script + ".py")], env=env, cwd=HERE, capture_output=True, text=True)
    if r.returncode != 0: raise SystemExit(f"{script}.py failed:\n{r.stderr[-2000:]}")
    print("drew", script)
