"""Network-informed empirical Bayes (NIEB)."""

from .config import NIEBConfig
from .core import NIEBResult, fit_nieb
from .version import __version__

__all__ = [
    "NIEBConfig",
    "NIEBResult",
    "__version__",
    "fit_nieb",
]
