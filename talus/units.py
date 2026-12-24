"""The normalization in docs/design.md (temperature references are in eV)."""
from __future__ import annotations

import math
import numpy as np

QE = 1.602176634e-19
ME = 9.1093837015e-31
EPS0 = 8.8541878128e-12


class Units:
    """SI scales from any two of n0, T0 and lambda_D; lambda_D alone gives length.

    ``charge`` and ``energy`` are integrated simulation quantities, with scales
    e*n0*L0**3 and n0*L0**3*e*T0. Species charge and single-particle energy instead
    use ``species_charge`` and ``particle_energy``. No implicit array conversion.
    """

    symbols = dict(length="m", time="s", velocity="m/s", potential="V",
                   electric_field="V/m", charge="C", surface_charge_density="C/m²",
                   current="A", current_density="A/m²", energy="J", temperature="eV",
                   particle_energy="J", density="m⁻³", number_flux="m⁻² s⁻¹",
                   weight="particles", species_charge="C", mass="kg", magnetic="T")

    def __init__(self, density_m3=None, electron_temperature_eV=None, lambda_D_m=None):
        for name, value in (("density_m3", density_m3),
                            ("electron_temperature_eV", electron_temperature_eV),
                            ("lambda_D_m", lambda_D_m)):
            if value is not None and (not math.isfinite(value) or value <= 0):
                raise ValueError(f"{name} must be finite and positive")
        n, t, length = density_m3, electron_temperature_eV, lambda_D_m
        if n is not None and t is not None:
            derived = math.sqrt(EPS0 * t / (n * QE))
            if length is not None and not math.isclose(length, derived, rel_tol=1e-6):
                raise ValueError("lambda_D_m is inconsistent with density and temperature")
            length = derived
        elif length is not None and n is not None:
            t = length**2 * n * QE / EPS0
        elif length is not None and t is not None:
            n = EPS0 * t / (QE * length**2)
        self.density_m3, self.electron_temperature_eV, self.lambda_D_m = n, t, length
        self._scales = {"species_charge": QE, "mass": ME}
        if length is not None:
            self._scales["length"] = length
        if n is not None and t is not None:
            time = math.sqrt(EPS0 * ME / (n * QE**2))
            velocity = length / time
            charge = QE * n * length**3
            self._scales.update(time=time, velocity=velocity, potential=t, temperature=t,
                                electric_field=t / length, charge=charge,
                                surface_charge_density=charge / length**2,
                                current=charge / time,
                                current_density=charge / (time * length**2),
                                energy=n * length**3 * QE * t, particle_energy=QE * t,
                                density=n, number_flux=n * velocity, weight=n * length**3, magnetic=ME / (QE * time))

    def factor(self, quantity):
        if quantity not in self.symbols:
            raise ValueError(f"Unknown quantity {quantity!r}; choose from {', '.join(self.symbols)}")
        if quantity not in self._scales:
            raise ValueError(f"SI {quantity} needs reference density/temperature (or lambda_D_m and one reference)")
        return self._scales[quantity]

    def to_si(self, value, quantity):
        return np.asarray(value) * self.factor(quantity)

    def from_si(self, value, quantity):
        return np.asarray(value) / self.factor(quantity)

    def __repr__(self):
        return (f"Units(density_m3={self.density_m3!r}, "
                f"electron_temperature_eV={self.electron_temperature_eV!r}, "
                f"lambda_D_m={self.lambda_D_m!r})")

