"""View registry for the dashboard shell.

Each view is a function render(data, molecule, ansatz) that draws into the
current Streamlit page. Every Phase 2 view (VZ-02..05) is built; to add
another, write it in its own module in this package and add it to VIEWS
below -- the shell (viz/app.py) never needs to change.
"""

from viz.views.energy_curve import render as potential_energy_curves
from viz.views.overview import render as overview
from viz.views.molecule_circuit import render as molecule_circuit
from viz.views.accuracy_gap import render as accuracy_gap
from viz.views.convergence_cost import render as convergence_cost

VIEWS = {
    "Overview": overview,
    "Potential-energy curves": potential_energy_curves,
    "Accuracy gap": accuracy_gap,
    "Convergence & circuit cost": convergence_cost,
    "3D molecule & circuit": molecule_circuit,
}
