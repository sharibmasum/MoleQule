from viz.data import ScanData
from viz.views.energy_curve import build_curve_data


def test_curve_data_joins_saved_scan_formats_and_keeps_flagged_runs():
    data = ScanData(
        classical={
            "H4": [
                {
                    "bond_length_angstrom": 1.0,
                    "geometry_kind": "square",
                    "hf_energy_ha": -1.0,
                    "ccsd_t_energy_ha": -1.1,
                    "exact_energy_ha": -1.2,
                },
                {
                    "bond_length_angstrom": 1.5,
                    "geometry_kind": "square",
                    "hf_energy_ha": -1.1,
                    "ccsd_t_energy_ha": -1.2,
                    "exact_energy_ha": -1.3,
                },
            ]
        },
        vqe_bond_scan={
            "tolerance_ha": 0.0016,
            "points": [
                {
                    "molecule": "H4",
                    "ansatz": "uccsd",
                    "bond_length_angstrom": 1.0,
                    "final_energy": -1.199,
                    "error_ha": 0.001,
                    "converged": True,
                }
            ],
        },
        ansatz_scan={
            "tolerance_ha": 0.0016,
            "molecules": {
                "H4": {
                    "bond_lengths": {
                        "1.5": {
                            "uccsd": [
                                {
                                    "seed": 42,
                                    "final_energy": -1.29,
                                    "error_ha": 0.01,
                                    "iterations": 20,
                                    "converged": False,
                                },
                                {
                                    "seed": 100,
                                    "final_energy": -1.299,
                                    "error_ha": 0.001,
                                    "iterations": 25,
                                    "converged": True,
                                },
                            ]
                        }
                    }
                }
            },
        },
    )

    curves = build_curve_data(data, "H4", "uccsd")

    assert curves["axis_label"] == "Ring-side length (Å)"
    assert curves["tolerance_ha"] == 0.0016
    assert curves["classical"]["Exact FCI"] == [-1.2, -1.3]
    assert curves["vqe_best"] == [(1.0, -1.199), (1.5, -1.299)]
    assert [(run["seed"], run["converged"]) for run in curves["vqe_runs"]] == [
        (None, True),
        (42, False),
        (100, True),
    ]
