"""Run the offline verifier with Campbell's finite-sum kernel on its import path."""
from pathlib import Path
import sys

from campaign import ROOT, score


def main():
    # The worker imports the Chudnovsky package's top-level 'kernel' module.
    # Campbell's independent paper verifier uses its own module of the same name.
    # This process only scores saved bytes, so all worker imports are complete.
    loaded = sys.modules.get("kernel")
    if loaded is not None and Path(loaded.__file__).parent == ROOT.parent/"chudnovsky":
        del sys.modules["kernel"]
    score()


if __name__ == "__main__":
    main()
