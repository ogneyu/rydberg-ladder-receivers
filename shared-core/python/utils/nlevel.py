"""General N-level Rydberg-atom core: Hamiltonian, Liouvillian, steady state, linear response.

Shared by the research branches `harnessing-4level` and `mc-raqr-5level`.

Conventions (identical to the original repository, see `getSteadySolution.m`
and `transient_quantum.py`):

* Units: every rate / Rabi frequency / detuning is an ANGULAR frequency in rad/s
  and the Hamiltonian is H/hbar (so hbar = 1 inside this module).
* Rotating frame, rotating-wave approximation.  Ladder coupling between
  consecutive levels |k> and |k+1> (0-based k):  H[k+1, k] = Omega_k / 2,
  H[k, k+1] = conj(Omega_k) / 2.  (For real Omega the MATLAB and Python
  conventions of the original repo coincide.)
* Diagonal of H = "level energies" in the rotating frame; the model code
  (repo / Harnessing / MC-RAQR) decides the sign convention of detunings.
* Density matrices are vectorised COLUMN-MAJOR (Fortran / MATLAB order):
  vec(A X B) = kron(B.T, A) vec(X).  Index of rho[m, n] in vec is m + N*n.
* Lindblad master equation
      d rho/dt = -i[H, rho] + sum_C ( C rho C^+ - 1/2 {C^+ C, rho} )
  optionally plus a non trace-preserving "loss" term -1/2{G, rho}
  (only used to reproduce the original `gamma_c` term, which is 0 in all
  configurations of the repository).
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

# --------------------------------------------------------------------------- #
# Physical constants
# --------------------------------------------------------------------------- #
# Values hard-coded in the original repository (getSteadySolution.m,
# getPerturbationTransferFunctions.m, transient_quantum.py).  Used when the
# goal is to reproduce the original solver bit-for-bit.
REPO_CONST = dict(hbar=6.626e-34 / (2 * np.pi), e=1.6e-19, a0=5.2918e-11,
                  eps0=8.85e-12, c=299792458.0, kB=1.380649e-23)
# CODATA values, used for new physics where the paper does not prescribe constants.
CODATA = dict(hbar=1.054571817e-34, e=1.602176634e-19, a0=5.29177210903e-11,
              eps0=8.8541878128e-12, c=299792458.0, kB=1.380649e-23,
              h=6.62607015e-34)

TWO_PI = 2.0 * np.pi


# --------------------------------------------------------------------------- #
# Operators
# --------------------------------------------------------------------------- #
def ket_bra(N: int, i: int, j: int) -> np.ndarray:
    """|i><j| (0-based)."""
    M = np.zeros((N, N), dtype=complex)
    M[i, j] = 1.0
    return M


def ladder_hamiltonian(rabi, energies) -> np.ndarray:
    """H/hbar of a ladder |0>-|1>-...-|N-1> (0-based), in rad/s.

    rabi     : sequence of N-1 (complex) Rabi frequencies; rabi[k] couples |k>,|k+1>.
    energies : sequence of N diagonal entries (rotating-frame energies, rad/s).
    """
    energies = np.asarray(energies, dtype=complex)
    N = energies.size
    rabi = np.asarray(rabi, dtype=complex)
    assert rabi.size == N - 1, "ladder needs N-1 Rabi frequencies"
    H = np.diag(energies).astype(complex)
    for k, om in enumerate(rabi):
        H[k + 1, k] = om / 2.0
        H[k, k + 1] = np.conj(om) / 2.0
    return H


def coupling_operator(N: int, k: int, l: int) -> np.ndarray:
    """dH/dOmega for a REAL change of the Rabi frequency on |k>-|l>:
    (|l><k| + |k><l|)/2.  Used for linear response (amplitude modulation)."""
    return 0.5 * (ket_bra(N, l, k) + ket_bra(N, k, l))


def decay_op(N: int, frm: int, to: int, rate: float) -> np.ndarray:
    """Collapse operator sqrt(rate) |to><frm| (population decay frm -> to)."""
    return np.sqrt(rate) * ket_bra(N, to, frm)


def dephasing_op(N: int, k: int, rate: float) -> np.ndarray:
    """Pure dephasing of level k: sqrt(2*rate)|k><k| damps rho_kj (j!=k) at `rate`."""
    return np.sqrt(2.0 * rate) * ket_bra(N, k, k)


# --------------------------------------------------------------------------- #
# Liouvillian
# --------------------------------------------------------------------------- #
def vec(rho: np.ndarray) -> np.ndarray:
    return rho.reshape(-1, order="F")


def unvec(x: np.ndarray) -> np.ndarray:
    N = int(round(np.sqrt(x.size)))
    return x.reshape((N, N), order="F")


def commutator_superop(H: np.ndarray) -> np.ndarray:
    """Superoperator of rho -> -i[H, rho] (column-major vec)."""
    N = H.shape[0]
    I = np.eye(N)
    return -1j * (np.kron(I, H) - np.kron(H.T, I))


def liouvillian(H: np.ndarray, c_ops=(), loss_rates=None) -> np.ndarray:
    """Liouvillian superoperator L such that d vec(rho)/dt = L vec(rho).

    c_ops      : list of collapse operators C (Lindblad form, trace preserving).
    loss_rates : optional length-N array G; adds -1/2{diag(G), rho} WITHOUT
                 repopulation (not trace preserving).  Only for reproducing the
                 original `gamma_c` term.
    """
    N = H.shape[0]
    I = np.eye(N)
    L = commutator_superop(H)
    for C in c_ops:
        CdC = C.conj().T @ C
        L = L + np.kron(C.conj(), C) - 0.5 * (np.kron(I, CdC) + np.kron(CdC.T, I))
    if loss_rates is not None:
        G = np.diag(np.asarray(loss_rates, dtype=float))
        L = L - 0.5 * (np.kron(I, G) + np.kron(G, I))
    return L


# --------------------------------------------------------------------------- #
# Steady state
# --------------------------------------------------------------------------- #
@dataclass
class SteadyStateInfo:
    rho: np.ndarray
    residual: float          # ||L vec(rho)|| / ||L||
    sv_ratio: float          # 2nd smallest / largest singular value of L (~0 => degenerate)
    degenerate: bool


def steady_state(L: np.ndarray, method: str = "trace_row", check: bool = True,
                 degeneracy_tol: float = 1e-10) -> SteadyStateInfo:
    """Solve L vec(rho) = 0 with Tr(rho) = 1.

    method = "trace_row": replace the d(rho_11)/dt row by the trace condition
             (exact for trace-preserving L; row 0 is linearly dependent on the
             others because d Tr(rho)/dt = 0).
    method = "lstsq": least squares on [L; w*trace] (mirrors the SVD approach of
             getSteadySolution.m; also usable for non trace-preserving L).
    """
    n = L.shape[0]
    N = int(round(np.sqrt(n)))
    tr = vec(np.eye(N)).real
    scale = np.linalg.norm(L, 2)
    if method == "trace_row":
        A = L.copy()
        A[0, :] = tr * scale
        b = np.zeros(n, dtype=complex)
        b[0] = scale
        try:
            x = np.linalg.solve(A, b)
        except np.linalg.LinAlgError:       # degenerate steady state -> min-norm solution, flagged below
            x = np.linalg.lstsq(A, b, rcond=None)[0]
    elif method == "lstsq":
        A = np.vstack([L, 1e4 * tr[None, :]])
        b = np.zeros(n + 1, dtype=complex)
        b[-1] = 1e4
        x = np.linalg.lstsq(A, b, rcond=None)[0]
    else:
        raise ValueError(method)
    rho = unvec(x)
    sv_ratio = np.nan
    degenerate = False
    if check:
        s = np.linalg.svd(L, compute_uv=False)
        sv_ratio = s[-2] / s[0]
        degenerate = bool(sv_ratio < degeneracy_tol)
    res = np.linalg.norm(L @ x) / scale
    return SteadyStateInfo(rho=rho, residual=res, sv_ratio=sv_ratio, degenerate=degenerate)


def check_density_matrix(rho: np.ndarray) -> dict:
    """Physical-validity diagnostics of a density matrix."""
    ev = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    return dict(
        herm_err=float(np.max(np.abs(rho - rho.conj().T))),
        trace_err=float(abs(np.trace(rho) - 1.0)),
        min_eig=float(ev.min()),
        pop_ok=bool(np.all(np.diag(rho).real > -1e-12) and np.all(np.diag(rho).real < 1 + 1e-12)),
    )


# --------------------------------------------------------------------------- #
# Linear (small-signal) response = transfer function
# --------------------------------------------------------------------------- #
def linear_response(L0: np.ndarray, rho0: np.ndarray, V: np.ndarray, omega) -> np.ndarray:
    """First-order response X(omega) of vec(rho) to H -> H0 + eps*V*exp(i omega t).

    rho(t) = rho0 + eps * unvec(X) * exp(i omega t) + ... ,
    X = (i omega I - L0)^{-1} vec(-i[V, rho0]).
    At omega = 0 the singular system is solved with Tr(X) = 0
    (X is then d rho_ss / d eps).
    omega may be an array -> returns array of shape (len(omega), N*N).
    """
    n = L0.shape[0]
    N = int(round(np.sqrt(n)))
    src = commutator_superop(V) @ vec(rho0)
    tr = vec(np.eye(N)).real
    scale = np.linalg.norm(L0, 2)
    om = np.atleast_1d(np.asarray(omega, dtype=float))
    out = np.empty((om.size, n), dtype=complex)
    I = np.eye(n)
    for k, w in enumerate(om):
        A = 1j * w * I - L0
        b = src.copy()
        if abs(w) < 1e-12 * scale:
            A = A.copy()
            A[0, :] = tr * scale
            b[0] = 0.0
        out[k] = np.linalg.solve(A, b)
    return out if np.ndim(omega) else out[0]


def am_gain(L0, rho0, W, omega, m: int, n: int, part: str = "imag") -> np.ndarray:
    """Complex gain of Re/Im rho[m,n] for a REAL amplitude modulation
    H = H0 + a*cos(omega t)*W  (W Hermitian, e.g. coupling_operator()).

    Output y(t) = part(rho_mn)(t) = y0 + Re{ G(omega) * a * exp(i omega t) }.
    G(0) = d part(rho_mn) / d a  (static slope).
    """
    N = rho0.shape[0]
    idx = m + N * n
    om = np.atleast_1d(np.asarray(omega, dtype=float))
    # a cos(wt) W = (a/2) W e^{iwt} + (a/2) W e^{-iwt}  =>
    # rho_mn(t) - rho0 = (a/2) (Xp e^{iwt} + Xm e^{-iwt})
    Xp = linear_response(L0, rho0, W, om)[..., idx]
    Xm = linear_response(L0, rho0, W, -om)[..., idx]
    if part == "imag":      # Im(d rho) = Re{ a (Xp - conj Xm)/(2i) e^{iwt} }
        G = (Xp - np.conj(Xm)) / 2j
    elif part == "real":    # Re(d rho) = Re{ a (Xp + conj Xm)/2 e^{iwt} }
        G = (Xp + np.conj(Xm)) / 2.0
    else:
        raise ValueError(part)
    return G if np.ndim(omega) else G[0]


def evolve(L_of_t, rho0: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Time-domain integration of d vec(rho)/dt = L(t) vec(rho) with classic RK4
    on the grid t (fixed step).  L_of_t(t) -> superoperator.  Returns
    array (len(t), N*N).  Small systems only (used for validation)."""
    x = vec(rho0).astype(complex)
    out = np.empty((t.size, x.size), dtype=complex)
    out[0] = x
    for k in range(t.size - 1):
        h = t[k + 1] - t[k]
        tk = t[k]
        L1 = L_of_t(tk)
        Lm = L_of_t(tk + h / 2)
        L2 = L_of_t(tk + h)
        k1 = L1 @ x
        k2 = Lm @ (x + h / 2 * k1)
        k3 = Lm @ (x + h / 2 * k2)
        k4 = L2 @ (x + h * k3)
        x = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out[k + 1] = x
    return out


# --------------------------------------------------------------------------- #
# Optical read-out helpers (same formulas as the original repository)
# --------------------------------------------------------------------------- #
def susceptibility(rho21, N0, mu12, Omega_p, const=REPO_CONST):
    """chi = -(2 N0 mu12^2 / (eps0 hbar Omega_p)) rho21   (repo / both papers)."""
    return -(2.0 * N0 * mu12 ** 2) / (const["eps0"] * const["hbar"] * Omega_p) * rho21


def probe_amplitude_dB(chi, length, lambda_p):
    """Probe AMPLITUDE transmission in dB used by the repo:
    20 log10 exp(-k_p L Im(chi)/2) = (20/ln10)(-pi L/lambda_p) Im chi."""
    return (20.0 / np.log(10.0)) * (-np.pi * length / lambda_p) * np.imag(chi)


def probe_power_transmission(chi, length, lambda_p):
    """Probe POWER transmission exp(-k_p L Im chi) (Harnessing eq. (2))."""
    return np.exp(-(TWO_PI / lambda_p) * length * np.imag(chi))


# --------------------------------------------------------------------------- #
# The original repository's 4-level model expressed with the general core
# --------------------------------------------------------------------------- #
def repo4_operators(cfg, Omega_RF, vx: float = 0.0):
    """(H, c_ops, loss) of the 4-level model of getSteadySolution.m / transient_quantum.py.

    cfg: object/dict with Delta_p, Delta_c, Delta_l, gamma, gamma_2, gamma_3,
         gamma_4, gamma_c, Omega_p, Omega_c, lambda_p, lambda_c  (rad/s, m).
    Doppler: Delta_p + 2 pi vx/lambda_p, Delta_c - 2 pi vx/lambda_c (as in the repo).
    Decay channels: |2>->|1| (gamma_2), |3>->|2> (gamma_3), |4>->|1> (gamma_4);
    transit gamma: every level -> |1> (C_j = sqrt(gamma)|1><j|), i.e.
    d rho/dt|transit = gamma(|1><1| - rho)  (= transient_quantum.py).
    """
    g = cfg if isinstance(cfg, dict) else cfg.__dict__
    dp = g["Delta_p"] + TWO_PI * vx / g["lambda_p"]
    dc = g["Delta_c"] - TWO_PI * vx / g["lambda_c"]
    dl = g["Delta_l"]
    H = ladder_hamiltonian([g["Omega_p"], g["Omega_c"], Omega_RF],
                           [0.0, -dp, -dp - dc, -dp - dc - dl])
    N = 4
    c_ops = [decay_op(N, 1, 0, g["gamma_2"]), decay_op(N, 2, 1, g["gamma_3"]),
             decay_op(N, 3, 0, g["gamma_4"])]
    if g.get("gamma", 0.0):
        c_ops += [decay_op(N, j, 0, g["gamma"]) for j in range(N)]
    loss = None
    if g.get("gamma_c", 0.0):
        loss = [0.0, 0.0, g["gamma_c"], 0.0]
    return H, c_ops, loss


def repo4_steady_state(cfg, E_RF, mu_MW=None, const=REPO_CONST, vx=0.0, method="trace_row"):
    """Steady state of the original 4-level model for a static RF field E_RF (V/m)."""
    if mu_MW is None:
        mu_MW = 1443.45 * const["e"] * const["a0"]
    Omega_RF = mu_MW * E_RF / const["hbar"]
    H, c_ops, loss = repo4_operators(cfg, Omega_RF, vx)
    if loss is not None and method == "trace_row":
        method = "lstsq"
    return steady_state(liouvillian(H, c_ops, loss), method=method)
