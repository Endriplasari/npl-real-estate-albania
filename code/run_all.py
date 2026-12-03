"""Run the full replication pipeline in order."""
import subprocess, sys, pathlib, time

HERE = pathlib.Path(__file__).parent
STEPS = [
    ("build.py",              "Assemble the quarterly dataset from data/raw"),
    ("gh_critical_values.py", "Simulate Gregory-Hansen critical values (slow)"),
    ("econ.py",               "Unit roots, bounds F- and t-tests, diagnostics, cross-checks, placebo, lag grid"),
    ("regimes.py",            "Structural stability: interaction/Chow tests, sup-F, sub-sample bounds tests"),
    ("size_power.py",         "Monte Carlo size and power of the bounds procedure, calibrated designs (slow)"),
    ("scenario.py",           "Calibrated stress scenario, sensitivity, loss distribution, reverse stress test"),
    ("round2_checks.py",      "Second-round checks: ECM t under the calibrated null, lag grids, ZA, sub-sample power (slow)"),
    ("did.py",                "Cross-country difference-in-differences: pandemic, tourism exposure, NPL ratios"),
]

for script, label in STEPS:
    print(f"\n{'='*70}\n{label}\n{'='*70}")
    t = time.time()
    r = subprocess.run([sys.executable, str(HERE / script)])
    if r.returncode:
        sys.exit(f"FAILED: {script}")
    print(f"-- {script} completed in {time.time()-t:.0f}s")

print("\nAll steps completed. Results are in output/.")
