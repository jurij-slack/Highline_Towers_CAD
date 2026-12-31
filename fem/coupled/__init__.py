"""FEM 3.3a. Iterate a moving FreestyleV1 line with both nonlinear towers.

Use line.install to obtain the assembled state, then solver.Solver.step to
advance one coupling window. Each returned Accepted contains one structural
step and synchronized microstep data for both exits.
"""
