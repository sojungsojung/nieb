from __future__ import annotations

import pandas as pd

from nieb.external_support import summarize_external_support


def test_external_support_rules() -> None:
    evidence = pd.DataFrame(
        [
            {"gene": "A", "phenotype": "P", "source": "Open Targets", "score": 0.6},
            {"gene": "B", "phenotype": "P", "source": "DISEASES", "score": 2.9},
            {"gene": "B", "phenotype": "P", "source": "PanelApp", "color": "Green"},
        ]
    )
    result = summarize_external_support(evidence)
    support = result.pair_summary.set_index("gene")["supported"].to_dict()
    assert support == {"A": True, "B": True}
