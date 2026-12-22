"""Cs atomic data from ARC (Alkali Rydberg Calculator) for the ladder models.

Optional dependency:  pip install arc-alkali-rydberg-calculator   (tested with ARC 3.10.2)
Used to check / replace the atomic parameters printed in the papers (class C = literature).

States are tuples (n, l, j).  Dipoles are returned in units of e*a0 (CODATA), rates in rad/s
(population decay rate 1/tau, the convention of nlevel.decay_op), frequencies in Hz.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

E = 1.602176634e-19
A0 = 5.29177210903e-11
E_A0 = E * A0
HBAR = 1.054571817e-34
H = 6.62607015e-34
C = 299792458.0
EPS0 = 8.8541878128e-12
L_NAME = "SPDFGH"


@lru_cache(maxsize=None)
def atom():
    try:
        from arc import Caesium
    except ImportError as exc:  # pragma: no cover
        raise ImportError("ARC not installed: pip install arc-alkali-rydberg-calculator") from exc
    return Caesium()


def label(s):
    n, l, j = s
    return f"{n}{L_NAME[l]}{int(2 * j)}/2"


def freq(s1, s2):
    """|transition frequency| (Hz)."""
    return abs(atom().getTransitionFrequency(*s1, *s2))


def dipole(s1, mj1, s2, mj2):
    """|<s2 mj2| e r_q |s1 mj1>| in e*a0 with q = mj2 - mj1 (fine-structure basis, no hyperfine)."""
    q = int(round(mj2 - mj1))
    if abs(q) > 1:
        return 0.0
    return abs(atom().getDipoleMatrixElement(*s1, mj1, *s2, mj2, q))


def dipole_table(s1, s2):
    """All non-zero |dipoles| between the mj sublevels, sorted descending: [(d, mj1, mj2, q), ...]."""
    j1, j2 = s1[2], s2[2]
    out = []
    for m1 in np.arange(-j1, j1 + 1):
        for q in (-1, 0, 1):
            m2 = m1 + q
            if abs(m2) <= j2:
                d = dipole(s1, m1, s2, m2)
                if d > 1e-12:
                    out.append((d, float(m1), float(m2), q))
    return sorted(out, reverse=True)


@lru_cache(maxsize=None)
def decay_rate(s, T=290.0):
    """Total population decay rate 1/tau (rad/s, i.e. s^-1), spontaneous + black-body at T (K)."""
    upto = max(s[0] + 30, 12)
    return 1.0 / atom().getStateLifetime(*s, temperature=T, includeLevelsUpTo=upto)


def rabi_from_power(P, w, mu, profile="gauss_peak"):
    """Rabi frequency (rad/s) of a beam with power P (W) and 1/e^2 intensity radius w (m) on a transition
    with dipole mu (C m).  gauss_peak: I = 2P/(pi w^2);  flat_top: I = P/(pi w^2).  E = sqrt(2I/(c eps0))."""
    I = (2.0 if profile == "gauss_peak" else 1.0) * P / (np.pi * w ** 2)
    return mu * np.sqrt(2 * I / (C * EPS0)) / HBAR


def waist_for_rabi(Omega, P, mu, profile="gauss_peak"):
    """1/e^2 radius w (m) that gives Rabi frequency Omega (rad/s) with power P (inverse of rabi_from_power)."""
    return rabi_from_power(P, 1.0, mu, profile) / Omega


def transitions_from(s, fmin, fmax, nmin=None, nmax=None, lmax=3):
    """Electric-dipole-allowed transitions from state s with fmin <= |f| <= fmax (Hz).
    Returns [(label, state, f_Hz, radial_e_a0), ...] sorted by frequency."""
    n0, l0, j0 = s
    nmin = n0 - 6 if nmin is None else nmin
    nmax = n0 + 6 if nmax is None else nmax
    out = []
    for n in range(nmin, nmax + 1):
        for l in (l0 - 1, l0 + 1):
            if l < 0 or l > lmax or l >= n:
                continue
            for j in (l - 0.5, l + 0.5):
                if j < 0.5 or abs(j - j0) > 1:
                    continue
                s2 = (n, l, j)
                f = freq(s, s2)
                if fmin <= f <= fmax:
                    out.append((label(s2), s2, f, atom().getRadialMatrixElement(*s, *s2)))
    return sorted(out, key=lambda t: t[2])


def energy(s):
    """Binding energy (eV, negative) of state s."""
    return atom().getEnergy(*s)


def field_neighbors(s, mj, f0, q, target=None, fspan=None, nspan=4):
    """Transitions that a field of frequency f0 (Hz) and polarisation q (+1/0/-1, defined for ABSORPTION:
    m_upper = m_lower + q) drives from the sublevel |s, mj>, other than `target` (a state tuple).
    Returns [(|detuning| Hz, label, state, mj', dipole e a0, f_transition)], nearest first.
    A state above s is reached with m' = mj + q, a state below with m' = mj - q."""
    fspan = 5 * f0 if fspan is None else fspan
    out = []
    for lab, s2, f, _ in transitions_from(s, 0.0, f0 + fspan, s[0] - nspan, s[0] + nspan):
        if target is not None and tuple(s2) == tuple(target):
            continue
        m2 = mj + q if energy(s2) > energy(s) else mj - q
        if abs(m2) > s2[2]:
            continue
        d = dipole(s, mj, s2, m2)
        if d > 1e-9:
            out.append((abs(f - f0), lab, s2, m2, d, f))
    return sorted(out)


def c6(s, mj, n_range=8, dE=50e9, theta=0.0):
    """Perturbative van-der-Waals C6 (GHz um^6, ARC sign convention) of the pair |s mj, s mj>."""
    from arc import PairStateInteractions
    calc = PairStateInteractions(atom(), *s, *s, mj, mj)
    return calc.getC6perturbatively(theta, 0.0, n_range, dE)


def blockade_radius(c6_GHz_um6, Gamma):
    """r_b = (|C6| / (hbar Gamma))^(1/6) in m, Gamma in rad/s.  C6 in GHz um^6 means C6/h."""
    return (abs(c6_GHz_um6) * 1e9 * H * 1e-36 / (HBAR * Gamma)) ** (1 / 6)
