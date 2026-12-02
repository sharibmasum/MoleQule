"""View registry for the dashboard shell.

Each view is a function render(data, molecule, ansatz) that draws into the
current Streamlit page. To add a view (VZ-02..05): write it in its own module
in this package and replace its placeholder entry in VIEWS below. The shell
(viz/app.py) never needs to change.
"""

from functools import partial

from viz.views.energy_curve import render as potential_energy_curves
from viz.views.overview import render as overview
from viz.views.molecule_circuit import render as molecule_circuit
from viz.views.placeholder import render as placeholder
from viz.views.accuracy_gap import render as accuracy_gap

VIEWS = {
    "Overview": overview,
    "Potential-energy curves": potential_energy_curves,
    "Accuracy gap": accuracy_gap,
    "Convergence & circuit cost": partial(placeholder, ticket="VZ-04 (MOLEQ-53)"),
    "3D molecule & circuit": molecule_circuit,
}
