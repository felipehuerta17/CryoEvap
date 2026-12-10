"""Geometry checks for horizontal tanks with flat and hemispherical heads.

Each derived quantity is compared with an independent route to the same
number (a finite difference of another Tank method, or a closed form), so a
change that breaks one formula without the other is caught. These tests do
not call CoolProp, but importing cryoevap still requires it to be installed.
"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
pytest.importorskip("CoolProp")

from cryoevap.storage_tanks import Tank

R, L = 0.838, 2.217                      # Wang & Merida tank, d_i = 1.676 m
HEADS = ["flat", "hemispherical"]


def make_tank(head, LF=0.3):
    V = np.pi * R**2 * L + (4.0 / 3.0 * np.pi * R**3 if head == "hemispherical" else 0.0)
    return Tank(d_i=2 * R, d_o=2 * R, V=V, vapour_geometry="horizontal",
                liquid_geometry="horizontal", LF=LF, L=L, head_type=head)


def liquid_volume(tank, h):
    return tank.calculate_z_height(h, 0.0)


@pytest.mark.parametrize("head", HEADS)
def test_half_full_at_mid_height(head):
    tank = make_tank(head)
    assert np.isclose(liquid_volume(tank, R), tank.V / 2, rtol=1e-12)


@pytest.mark.parametrize("head", HEADS)
@pytest.mark.parametrize("LF", [0.05, 0.3, 0.5, 0.95])
def test_liquid_height_inverts_volume(head, LF):
    tank = make_tank(head, LF)
    assert np.isclose(liquid_volume(tank, tank.z), LF * tank.V, rtol=1e-9)


@pytest.mark.parametrize("head", HEADS)
def test_cross_section_is_volume_derivative(head):
    tank = make_tank(head)
    z, dz = np.linspace(0.05, 2 * R - 0.05, 50), 1e-6
    A, dA_dz, _ = tank._horizontal_section(z)
    A_fd = (liquid_volume(tank, z + dz) - liquid_volume(tank, z - dz)) / (2 * dz)
    dA_fd = (tank._horizontal_section(z + dz)[0] - tank._horizontal_section(z - dz)[0]) / (2 * dz)
    assert np.allclose(A, A_fd, rtol=1e-7)
    assert np.allclose(dA_dz, dA_fd, rtol=1e-6, atol=1e-6)


@pytest.mark.parametrize("head", HEADS)
def test_wall_perimeter_is_wetted_area_derivative(head):
    tank = make_tank(head)
    z, dz = np.linspace(0.05, 2 * R - 0.05, 50), 1e-6

    def wetted(h):
        out = []
        for hi in np.atleast_1d(h):
            tank.z = hi
            out.append(tank.A_L)
        return np.array(out)

    _, _, P = tank._horizontal_section(z)
    assert np.allclose(P, (wetted(z + dz) - wetted(z - dz)) / (2 * dz), rtol=1e-7)


@pytest.mark.parametrize("head", HEADS)
def test_interfacial_area_matches_cross_section(head):
    tank = make_tank(head)
    assert np.isclose(tank._horizontal_section(tank.z)[0], tank.A_T, rtol=1e-12)


@pytest.mark.parametrize("head", HEADS)
def test_wall_areas_add_up(head):
    tank = make_tank(head)
    A_total = 2 * np.pi * R * L + (4 if head == "hemispherical" else 2) * np.pi * R**2
    assert np.isclose(tank.A_L + tank.A_V, A_total, rtol=1e-12)
