"""Draw every supplementary figure. Each script writes its figure to ./output/ (FigS01_qc_ground_truth_sets.png and .pdf, and so on).
Usage: python run_all.py            (or name figures: python run_all.py S01 S05)"""
import os, re, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "output")
JOBS = [   # script, and the settings of the published version where they are not the script's defaults
    ("FigS01_qc_ground_truth_sets", {"S1_NO3P": "1"}),
    ("FigS02_removed_reads", {}),
    ("FigS03_confusion_matrices", {}),
    ("FigS04_quality_polyA", {}),
    ("FigS05_transfer_rates", {}),
    ("FigS06_sample_proportions", {}),
    ("FigS07_precision_targeting", {}),
    ("FigS08_calibration_checks", {"S8_GRID": "2x3"}),
    ("FigS09_requested_vs_achieved", {}),
    ("FigS10_predicted_vs_achieved_path", {"S10_EVLINE": "1"}),
    ("FigS11_three_ground_truths", {}),
    ("FigS12_equalised_variants", {}),
]

def run(script, switches):
    env = {k: v for k, v in os.environ.items() if not re.match(r"(MM|S\d{1,2}|CONF|QUAL|EXPL)_", k)}   # no stray switches from the shell
    env.update(switches)
    r = subprocess.run([sys.executable, os.path.join(HERE, script + ".py")], env=env, cwd=HERE, capture_output=True, text=True)
    if r.returncode != 0: raise SystemExit(f"{script}.py failed:\n{r.stderr[-2000:]}")

def figure_id(arg):                                      # accepts S3, S03, 3 or FigS03
    m = re.fullmatch(r"(?:figs|s)?0*(\d{1,2})", arg.strip().lower())
    if not m or not 1 <= int(m.group(1)) <= 12: raise SystemExit(f"unknown figure {arg!r}: name supplementary figures as S01 to S12 (or 1 to 12)")
    return f"S{int(m.group(1)):02d}"
want = [figure_id(a) for a in sys.argv[1:]]

for fig, switches in JOBS:
    if want and fig[3:6] not in want: continue
    run(fig, switches)
    assert all(os.path.exists(os.path.join(OUT, fig + ext)) for ext in (".png", ".pdf")), f"{fig}: output missing"
    print("drew", fig)
