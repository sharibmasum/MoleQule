"""View registry for the dashboard shell.

Each view is a function render(data, molecule, ansatz) that draws into the
current Streamlit page. Every Phase 2 view (VZ-02..05) is built; to add
another, write it in its own module in this package and add it to VIEWS
below -- the shell (viz/app.py) never needs to change.
"""

from viz.views.energy_curve import render as potential_energy_curves
from viz.views.overview import render as overview_render
from viz.views.molecule_circuit import render as molecule_circuit_render
from viz.views.accuracy_gap import render as accuracy_gap_render
from viz.views.convergence_cost import render as convergence_cost_render

# Aliased to *_render above, not the bare view name: `from viz.views.overview
# import render as overview` would set this package's own `overview` attribute
# to the render function, shadowing the `viz.views.overview` submodule itself
# (found the hard way -- `import viz.views.overview` elsewhere then silently
# returns a function, not a module). Same for every view below but
# potential_energy_curves, which is already a different name from its module.
VIEWS = {
    "Overview": overview_render,
    "Potential-energy curves": potential_energy_curves,
    "Accuracy gap": accuracy_gap_render,
    "Convergence & circuit cost": convergence_cost_render,
    "3D molecule & circuit": molecule_circuit_render,
}
