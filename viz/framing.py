"""Honest-framing text shown on every dashboard page (PRD section 3, NFR-05, NFR-07).

Views that plot a comparison-report row (VZ-03) must render that row's own
`note` field; this banner is the dashboard-wide statement on top of that.
"""

FRAMING_NOTE = (
    "Noiseless classical simulation (Qiskit StatevectorEstimator), STO-3G basis. "
    "Every error is measured against exact FCI in the same basis, and FCI is cheap at "
    "these sizes. This shows algorithm accuracy, not quantum hardware advantage (PRD §3)."
)
