"""Entry point: ``python -m src.photon_mass`` (photon-mass test: Maxwell-Proca stress)."""

from __future__ import annotations

import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.pipeline.photon_mass_runner import main

if __name__ == "__main__":
    raise SystemExit(main())
