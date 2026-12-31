"""
Assign appropriate backend to all integration tests.
"""

import importlib
import os

BACKEND = os.environ.get("DYCOVE_BACKEND", "dfm").lower()
if BACKEND not in ("dfm", "anuga"):
    raise ValueError(f"DYCOVE_BACKEND must be 'dfm' or 'anuga', got {BACKEND!r}")

_impl = importlib.import_module(f"backend_{BACKEND}")

def __getattr__(name):
    return getattr(_impl, name)