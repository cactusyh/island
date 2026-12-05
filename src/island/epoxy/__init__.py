"""Fixed-bond DGEBA/PACM curing, with per-stage periodic graph and MD records."""

__all__ = ["CureConfig", "compile_library", "run_cure"]


def __getattr__(name):
    # Schema-2 finite materials inspect chemistry without running the optional
    # SciPy-backed network search or native curing workflow.
    if name in ("CureConfig", "run_cure"):
        from . import cure

        return getattr(cure, name)
    if name == "compile_library":
        from .parameters import compile_library

        return compile_library
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
