"""Web-only filter string aliases (no SPISEA dependency).

CDBS throughput tables for SDSS are often exposed as bare filenames (e.g.
``sdss_g_005_syn.fits``). SPISEA expects two-part obs strings such as ``sdss,g``.
"""

from __future__ import annotations

import re

_SDSS_CDBS_SYN_THROUGHPUT = re.compile(
    r"^sdss_([griuz])_.*\.fits(\.gz)?$", re.IGNORECASE
)


def normalize_web_filter_obs_string(name: str) -> str:
    """Map CDBS-style SDSS throughput filenames to SPISEA two-part obs strings."""
    s = name.strip()
    if "," in s:
        return s
    m = _SDSS_CDBS_SYN_THROUGHPUT.match(s)
    if m:
        return f"sdss,{m.group(1).lower()}"
    return s
