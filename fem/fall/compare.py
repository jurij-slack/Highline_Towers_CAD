"""Optional independent 50 m verification against the read-only Line Solver checkout."""

import subprocess
import sys

import numpy as np
from scipy.integrate import solve_ivp

from .model import Model, OUT, ROOT, settings
from .study import write_json

REVISION = "712d04323d9f8d20ba589c3fc8a29ebe7466dc66"


def compare():
    from line_solver.dynamics.intact import DynamicsSystem
    from line_solver.dynamics.state import DynamicState
    from line_solver.equilibrium.freestyle import solve_freestyle, tower_tension

    state = solve_freestyle().standing
    net = state.network
    model = Model(settings() | dict(elements=8), reference=True)
    order = np.full(len(net.coordinates), -1)
    for ids, key in zip(model.nodes, net.paths):
        order[list(net.paths[key])] = ids
    if sorted(order) != list(range(len(order))):
        raise ValueError("Unexpected network topology")
    masses = model.mass[order].copy()
    masses[net.walker_node] += model.mass[-1]
    np.testing.assert_allclose(masses, net.node_masses, atol=1e-10)
    q = model.q.copy()
    h, snapshots, _ = model.integrate(q, 0*q, 5000, 1000)
    local = snapshots[:, 0, order, :][:, :, [0, 2]]
    energy = sum(h[name+"_J"][0] for name in model.names)
    result = dict(revision=REVISION, sag_m=-state.walker_sag, tension_N=tower_tension(state),
                  elastic_J=state.diagnostics["elastic"], elastic_difference_J=energy-state.diagnostics["elastic"],
                  static_max_difference_m=abs(local[0]-state.coordinates).max())
    # Remove the standing weight for the slack-leash interval. Keep the network
    # topology and reference lengths, with no change to the sibling repository.
    net.walker_mass = 0.
    net.node_masses = net.assemble_node_masses(net.element_masses)
    system = DynamicsSystem(net)
    local[:, system.anchors] = system.anchor_positions
    initial = DynamicState(local[0], np.zeros_like(local[0]))
    sol = solve_ivp(system.rhs, (0., .005), system.pack(initial), method="DOP853",
                    rtol=1e-10, atol=1e-12, t_eval=np.linspace(0, .005, 6))
    if not sol.success:
        raise ArithmeticError(sol.message)
    other = np.array([system.unpack(y).positions for y in sol.y.T])
    result["release_max_difference_m"] = abs(other-local).max()
    result["release_ring_rise_m"] = other[-1, net.walker_node, 1]-other[0, net.walker_node, 1]
    if (result["static_max_difference_m"] > 1e-7 or abs(result["elastic_difference_J"]) > 1e-4
            or result["release_max_difference_m"] > 1e-5):
        raise ArithmeticError(result)
    return result


if __name__=="__main__":
    checkout = ROOT.parent/"line-solver/line-solver-python"
    revision = subprocess.check_output(["git", "-C", checkout, "rev-parse", "HEAD"], text=True).strip()
    if revision != REVISION:
        raise ValueError("Use the documented Line Solver revision for verification")
    sys.path.insert(0, str(checkout/"src"))
    OUT.mkdir(exist_ok=True)
    write_json(OUT/"reference.json", compare())
