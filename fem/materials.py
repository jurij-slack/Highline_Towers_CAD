"""Constitutive data only. Length in m, force in N, engineering strain."""

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads((ROOT / path).read_text())


@dataclass(frozen=True)
class Aluminium:
    E_Pa: float
    G_Pa: float
    density_kg_m3: float
    plate_density_kg_m3: float

    def __post_init__(self):
        if min(vars(self).values()) <= 0:
            raise ValueError("Positive moduli and densities required")


@dataclass(frozen=True)
class Guy:
    EA_N: float
    kg_m: float

    def __post_init__(self):
        if self.EA_N <= 0 or self.kg_m < 0:
            raise ValueError("Invalid guy material")

    def force(self, strain):
        return self.EA_N * np.maximum(strain, 0)

    def strain(self, tension):
        if np.any(np.asarray(tension) < 0):
            raise ValueError("Cable cannot sustain compression")
        return np.asarray(tension) / self.EA_N


class Curve:
    """Zero compression, imposed origin, no upper extrapolation."""

    def __init__(self, strain, force, kg_m, source, linear=False, rest_m=None):
        self.x, self.y = np.array(strain), np.array(force)
        self.kg_m, self.source, self.rest_m = kg_m, source, rest_m
        if (
            len(self.x) < 2
            or self.x[0] != 0
            or self.y[0] != 0
            or kg_m < 0
            or not np.all(np.diff(self.x) > 0)
            or not np.all(np.diff(self.y) > 0)
        ):
            raise ValueError("Need increasing tensile data starting at zero")
        self.pchip = None if linear else PchipInterpolator(self.x, self.y, extrapolate=False)

    def regime(self, e):
        return np.select(
            [e <= 0, e < self.x[1], e > self.x[-1]],
            ["slack", "unmeasured_origin", "above_range"],
            "tabulated",
        )

    def evaluate(self, e):
        """Return force, tangent dF/de and a domain flag for each sample."""
        e = np.asarray(e)
        if not np.all(np.isfinite(e)) or np.any(e > self.x[-1]):
            raise ValueError(f"Outside tensile domain ending at {self.x[-1]} strain")
        if self.pchip is None:
            i = np.maximum(0, self.x.searchsorted(e, side="right") - 1)
            k = (np.diff(self.y) / np.diff(self.x))[np.minimum(i, len(self.x) - 2)]
            f = np.interp(e, self.x, self.y)
        else:
            f, k = self.pchip(np.maximum(0, e)), self.pchip(np.maximum(0, e), 1)
        return f, np.where(e > 0, k, 0.0), self.regime(e)

    def strain(self, tension):
        """Invert the actual interpolant. Flags accompany the inverse too."""
        t = np.asarray(tension)
        if not np.all(np.isfinite(t)) or np.any((t < 0) | (t > self.y[-1])):
            raise ValueError(f"Outside tensile domain [0, {self.y[-1]}] N")
        e = np.interp(t, self.y, self.x)
        if self.pchip is not None:
            for _ in range(12):
                error = self.pchip(e) - t
                if np.max(abs(error)) < 1e-9:
                    break
                e = np.clip(e - error / np.maximum(self.pchip(e, 1), 1e-12), 0, self.x[-1])
            else:
                raise ArithmeticError("Webbing inverse failed")
        return e, self.regime(e)


class Library:
    def __init__(self):
        self.web = {r["id"]: r for r in read("materials/webbings.json")}
        self.ref = read("fem/freestyle_sources.json")
        self.data = read("materials/bungee_measurements_v1.json")
        self.runs = {r["id"]: (a, r) for a in self.data["assemblies"].values() for r in a["runs"]}

    def density(self, key):
        return (
            self.web[key]["weight"] / 1000 if isinstance(key, int) else self.ref[key]["mass_per_m"]
        )

    def webbing(self, key):
        if isinstance(key, int):
            row = self.web[key]
            pairs = sorted((p["percent"] / 100, p["kn"] * 1000) for p in row["stretch"] if p["kn"])
            x, y = zip((0, 0), *pairs)
            return Curve(x, y, self.density(key), row)
        row = self.ref[key]
        return Curve(row["strain_fraction"], row["tension_N"], self.density(key), row)

    def bungee(self, run, mass):
        assembly, record = self.runs[run]
        rest = assembly["resting_length_m"]
        x = [p["length_m"] / rest - 1 for p in record["points"]]
        y = [p["force_N"] for p in record["points"]]
        source = {k: v for k, v in self.data.items() if k != "assemblies"}
        source.update({k: v for k, v in assembly.items() if k != "runs"}, run=record)
        return Curve([0, *x], [0, *y], mass / rest, source, linear=True, rest_m=rest)
