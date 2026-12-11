# Mu Li, 2024

import runpy
from pathlib import Path

HERE = Path(__file__).parent
scripts = sorted(HERE.glob("[0-9]*_*.py"), key=lambda p: int(p.name.split("_")[0]))
for script in scripts:
    print(f"\n run {script.name}")
    runpy.run_path(str(script), run_name="__main__")