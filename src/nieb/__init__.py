"""Network-informed empirical Bayes (NIEB)."""

from .config import NIEBConfig
from .core import NIEBResult, fit_nieb
from .global_eb import GlobalEBResult, fit_global_eb
from .version import __version__

__all__ = [
    "GlobalEBResult",
    "NIEBConfig",
    "NIEBResult",
    "__version__",
    "fit_global_eb",
    "fit_nieb",
]
