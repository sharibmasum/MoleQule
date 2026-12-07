"""Offline guard for the CTS demo (VZ-06, PRD FR-44, NFR-08).

`block_live_compute()` makes PySCF and Qiskit impossible to import and refuses
outbound network connections in the current process. The dashboard then has to
run purely from the committed JSON (scan results plus viz/assets/), and any
view that still tries a live computation fails loudly instead of quietly
recomputing on stage.

Used two ways:
    MOLEQULE_OFFLINE=1 streamlit run viz/app.py ...   # demo launch (viz/app.py calls this)
    tests/test_viz_offline.py                          # proves every view runs this way
"""

import importlib.abc
import os
import socket
import sys

BLOCKED_PACKAGES = ("pyscf", "qiskit", "qiskit_nature", "qiskit_aer", "qiskit_algorithms")
ENV_VAR = "MOLEQULE_OFFLINE"


class LiveComputeBlocked(ImportError):
    """Raised when offline mode stops a PySCF/Qiskit import."""


class _BlockLiveCompute(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split(".")[0] in BLOCKED_PACKAGES:
            raise LiveComputeBlocked(
                f"offline mode: '{fullname}' is blocked. The dashboard must read saved data "
                "(run `python -m viz.offline_assets` beforehand), not compute live.")
        return None


def _refuse_connect(self, address, *args, **kwargs):
    if self.family in (socket.AF_INET, socket.AF_INET6):
        raise OSError(f"offline mode: network connection to {address!r} refused")
    return _ORIGINAL_CONNECT(self, address, *args, **kwargs)


_ORIGINAL_CONNECT = socket.socket.connect


def block_live_compute(network=True):
    """Install the import block (and, by default, the outbound-network block). Idempotent."""
    already = [m for m in sys.modules if m.split(".")[0] in BLOCKED_PACKAGES]
    if already:
        raise RuntimeError(f"offline mode must start before these are imported: {sorted(already)[:5]}")
    if not any(isinstance(f, _BlockLiveCompute) for f in sys.meta_path):
        sys.meta_path.insert(0, _BlockLiveCompute())
    if network:
        socket.socket.connect = _refuse_connect
        socket.socket.connect_ex = _refuse_connect


def offline_requested():
    return os.environ.get(ENV_VAR, "").strip().lower() in ("1", "true", "yes")
