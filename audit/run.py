"""Run the optional cross-checks without modifying the published certificates."""

import subprocess
import sys
from pathlib import Path

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Audit requires assertions")
    for name in ("geometry", "base", "step", "constants", "algebraic"):
        print(f"\n=== {name} ===", flush=True)
        subprocess.run(
            [sys.executable, str(Path(__file__).with_name(name + ".py"))], check=True
        )
