"""Accordion lattice for potassium-39: from the beam angle to the trap
frequencies, and the Gaussian beam that builds it.

The design notebook accordion.ipynb imports this file, so the notebook and any
other tool share one implementation. All arithmetic is in SI units.

    ATOM          m_K39, the two D lines with one shared linewidth
    LIGHT         polarizability (model from the D lines), dipole_potential,
                  depth_from_power
    INTERACTION   feshbach_a (broad resonance, parameters flagged to check)
    LATTICE       lattice (period, wavevector, recoil), band_energies (exact,
                  plane waves), single_site (one site between walls)
    TRAP          plane_omega2 (in-plane curvature, red or blue detuning)
    TWO DIMENSIONS two_d (g~, mu, the two ratios, phase-space density, D_c)
    BEAM          gaussian_q, propagate (ABCD lens by lens), waist_of,
                  thin_lens_waist (closed form, only to check propagate),
                  accordion_angle (beam separation at the lens -> angle)
    WHOLE DESIGN  design (the notebook pipeline in one call), sweep_angle

Red detuning (alpha > 0): atoms sit at the intensity maxima and the Gaussian
envelope confines them in the plane. Blue detuning (alpha < 0): atoms sit at a
dark fringe, the envelope gives no in-plane confinement and the zero-point
energy of the axial motion pushes them out; another trap has to hold the plane.
"""
import math

import numpy as np
from scipy.linalg import eigh_tridiagonal

trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz

# ------------------------------------------------------------- constants (CODATA)
hbar = 1.054571817e-34          # J s
kB = 1.380649e-23               # J/K
c = 2.99792458e8                # m/s
eps0 = 8.8541878128e-12         # F/m
amu = 1.66053906660e-27         # kg
a0 = 5.29177210903e-11          # m

m_K39 = 38.9637064864 * amu

# One linewidth shared by both lines, weights 1 (D1) and 2 (D2). Giving each
# line its own linewidth AND the 2:1 weight counts the oscillator strength
# twice and overestimates the depth threefold.
LAM_D1, LAM_D2 = 770.108e-9, 766.701e-9
GAMMA_D = 2 * math.pi * 6.0e6

# Critical phase-space density D_c = ln(xi / g~). CHECK xi against its source
# before any result that depends on it goes into something published.
XI_BKT = 380.0


# ============================================================================ light
def polarizability(lam_laser):
    """Dynamic polarizability from the two D lines, atomic units. Signed:
    positive below the lines' frequency (red), negative above (blue)."""
    w = 2 * math.pi * c / lam_laser
    acc = 0.0
    for lam0, weight in ((LAM_D1, 1.0), (LAM_D2, 2.0)):
        w0 = 2 * math.pi * c / lam0
        acc += weight * (1.0 / w0 ** 3) * (1.0 / (w0 - w) + 1.0 / (w0 + w))
    U_over_I = -(math.pi * c ** 2 / 2.0) * GAMMA_D * acc
    return -2 * eps0 * c * U_over_I / (4 * math.pi * eps0 * a0 ** 3)


def dipole_potential(I, alpha_au):
    """U = - alpha I / (2 eps0 c); negative for red detuning."""
    alpha_SI = alpha_au * 4 * math.pi * eps0 * a0 ** 3
    return -alpha_SI * I / (2 * eps0 * c)


def depth_from_power(power_per_beam, waist_x, waist_y, alpha_au):
    """Two beams of peak intensity I1 interfere up to 4 I1: V0 = 4 |U(I1)|."""
    I1 = 2 * power_per_beam / (math.pi * waist_x * waist_y)
    return 4 * abs(dipole_potential(I1, alpha_au))


# ====================================================================== interaction
def feshbach_a(B_gauss):
    """a(B) = a_bg [1 - Delta/(B - B0)], broad potassium-39 resonance.
    CHECK the three numbers against D'Errico et al., New J. Phys. 9, 223 (2007)
    before using them for anything but a first estimate."""
    a_bg, B0, Delta = -29.0 * a0, 403.4, -52.0
    return a_bg * (1.0 - Delta / (B_gauss - B0))


# ========================================================================== lattice
def lattice(lam, full_angle_deg):
    """Period d = lam / (2 sin(theta/2)), wavevector k = pi/d, recoil E_R."""
    half = math.radians(full_angle_deg) / 2.0
    d = lam / (2 * math.sin(half))
    k = math.pi / d
    return d, k, hbar ** 2 * k ** 2 / (2 * m_K39)


def band_energies(s, q=0.0, nmax=25, how_many=3):
    """Band energies in units of E_R at quasimomentum q (units of k), for
    V = s E_R sin^2(k z), diagonalised in plane waves exp(i (q + 2n) k z)."""
    n = np.arange(-nmax, nmax + 1)
    diag = (q + 2 * n) ** 2 + s / 2.0
    offd = -s / 4.0 * np.ones(len(n) - 1)
    return eigh_tridiagonal(diag, offd, select="i", select_range=(0, how_many - 1))[0]


def single_site(s, n=4000):
    """Ground state of one site with walls at the maxima. Returns the energy
    (E_R), R, the integral of |phi|^4 (units of k) and (z, u) for plotting.
    R < 1: the true state is wider than the Gaussian, so the effective
    interaction is weaker than the naive formula gives."""
    L = math.pi
    h = L / (n + 1)
    z = -L / 2 + h * np.arange(1, n + 1)
    diag = 2.0 / h ** 2 + s * np.sin(z) ** 2
    offd = -np.ones(n - 1) / h ** 2
    val, vec = eigh_tridiagonal(diag, offd, select="i", select_range=(0, 0))
    u = vec[:, 0]
    u = u / math.sqrt(trapz(u ** 2, z))
    I4 = float(trapz(u ** 4, z))
    R = math.sqrt(2 * math.pi) * I4 / s ** 0.25
    return val[0], R, I4, z, u


# ============================================================================= trap
def plane_omega2(V0, waist, w_z, red=True):
    """In-plane curvature omega^2 at the atoms, split in two terms.

    envelope    4 V0 / (m w^2) for red detuning (atoms at the full depth, not
                V0/2, the period average); zero for blue (dark fringe).
    zero_point  - hbar w_z / (m w^2): hbar w_z / 2 follows sqrt(depth), so it
                is largest on axis and pushes outward, red or blue.

    The notebook confines with the envelope term only."""
    env = 4 * V0 / (m_K39 * waist ** 2) if red else 0.0
    return env, -hbar * w_z / (m_K39 * waist ** 2)


# ================================================================== two dimensions
def two_d(atom_number, T, a_s, w_x, w_y, w_z, k_lat, I4, geometry="harmonic",
          box_radius=20e-6, xi=XI_BKT):
    """Effective in-plane coupling and the two-dimensionality test.

    g~ = 4 pi a k I4 (straight from the integral; sqrt(8 pi) a/l_z is its
    Gaussian limit). mu is the zero-temperature value, so comparing D with D_c
    places the sample on one side, it is not an equation of state."""
    g = 4 * math.pi * a_s * k_lat * I4
    w_perp = math.sqrt(w_x * w_y)
    if geometry == "box":
        n0 = atom_number / (math.pi * box_radius ** 2)
        mu = hbar ** 2 * g * n0 / m_K39
    else:
        mu = hbar * w_perp * math.sqrt(atom_number * g / math.pi)
        n0 = mu * m_K39 / (hbar ** 2 * g)
    l_z = math.sqrt(hbar / (m_K39 * w_z))
    lam_T = hbar * math.sqrt(2 * math.pi / (m_K39 * kB * T))
    D0 = n0 * lam_T ** 2
    D_c = math.log(xi / g) if g > 0 else float("nan")
    return {"g_tilde": g, "mu": mu, "n0": n0, "a_over_lz": a_s / l_z,
            "mu_over_hwz": mu / (hbar * w_z), "kT_over_hwz": kB * T / (hbar * w_z),
            "D0": D0, "D_c": D_c, "superfluid_side": bool(D0 > D_c)}


# ============================================================================ beam
def gaussian_q(waist, lam, z_from_waist=0.0):
    """Complex beam parameter q = z + i z_R at distance z after the waist."""
    return complex(z_from_waist, math.pi * waist ** 2 / lam)


def _abcd(element):
    kind, value = element
    if kind == "space":
        return np.array([[1.0, value], [0.0, 1.0]])
    if kind == "lens":
        return np.array([[1.0, 0.0], [-1.0 / value, 1.0]])
    raise ValueError(f"unknown optical element {kind!r}")


def _apply(M, q):
    return (M[0, 0] * q + M[0, 1]) / (M[1, 0] * q + M[1, 1])


def waist_of(q, lam):
    """(radius here, waist, distance to the waist, Rayleigh range) of q.
    Distance > 0: the waist is ahead."""
    z_R = q.imag
    return (math.sqrt(-lam / (math.pi * (1 / q).imag)), math.sqrt(lam * z_R / math.pi),
            -q.real, z_R)


def propagate(q0, elements, lam, samples_per_space=60):
    """Carry q through ("space", L) and ("lens", f) elements, in order.
    Returns the sampled path (z, w) and the beam after every lens."""
    q, z0 = q0, 0.0
    zs, ws, after_lens = [0.0], [waist_of(q0, lam)[0]], []
    for kind, value in elements:
        if kind == "space":
            for t in np.linspace(0.0, value, samples_per_space + 1)[1:]:
                zs.append(z0 + t)
                ws.append(waist_of(_apply(_abcd(("space", t)), q), lam)[0])
            z0 += value
        q = _apply(_abcd((kind, value)), q)
        if kind == "lens":
            w, w0, dz, zR = waist_of(q, lam)
            after_lens.append({"z": z0, "f": value, "radius": w, "waist": w0,
                               "waist_at": z0 + dz, "rayleigh": zR})
    return {"z": np.array(zs), "w": np.array(ws), "q": q, "lenses": after_lens}


def thin_lens_waist(w0, lam, d1, f):
    """Closed form: waist w0 at distance d1 before a thin lens of focal f.
    Returns (new waist, its distance after the lens). Used only as a check."""
    zR = math.pi * w0 ** 2 / lam
    den = (d1 - f) ** 2 + zR ** 2
    return w0 * f / math.sqrt(den), f + (d1 - f) * f ** 2 / den


def accordion_angle(separation, focal):
    """Two parallel beams a distance `separation` apart, focused by one lens:
    full crossing angle 2 atan(separation / 2f), in degrees."""
    return math.degrees(2 * math.atan(separation / (2 * focal)))


# ===================================================================== whole design
def design(lam=1064e-9, full_angle_deg=20.0, power_per_beam=0.1, waist_x=200e-6, waist_y=200e-6,
           depth_in_ER=None, polarizability_au=None, plane_freq_Hz=None, atom_number=1e4,
           temperature=8e-9, scattering_length=30 * a0, magnetic_field_G=None,
           geometry="harmonic", box_radius=20e-6, xi=XI_BKT, site_points=4000):
    """The notebook, start to finish, for one set of laboratory parameters."""
    d, k, E_R = lattice(lam, full_angle_deg)
    alpha = polarizability(lam) if polarizability_au is None else float(polarizability_au)
    red = alpha > 0
    if depth_in_ER is None:
        V0 = depth_from_power(power_per_beam, waist_x, waist_y, alpha)
        s = V0 / E_R
    else:
        s = float(depth_in_ER)
        V0 = s * E_R
    if magnetic_field_G is not None:
        scattering_length = feshbach_a(float(magnetic_field_G))

    bands = band_energies(s, nmax=max(25, int(3 * math.sqrt(s))))
    w_z = (bands[1] - bands[0]) * E_R / hbar
    w_z_harm = 2 * math.sqrt(s) * E_R / hbar
    f_mod = (bands[2] - bands[0]) * E_R / hbar / (2 * math.pi)
    E_site, R, I4, z_site, u_site = single_site(s, site_points)

    env_x, zp_x = plane_omega2(V0, waist_x, w_z, red)
    env_y, zp_y = plane_omega2(V0, waist_y, w_z, red)
    if plane_freq_Hz is None:
        w_x, w_y = math.sqrt(max(env_x, 0.0)), math.sqrt(max(env_y, 0.0))
        plane_origin = "estimated from the waists" if red else "none: blue lattice, give the auxiliary trap"
    else:
        w_x, w_y = (2 * math.pi * float(f) for f in plane_freq_Hz)
        plane_origin = "measured"
    w = np.array([w_x, w_y, w_z])
    w_geo = float(np.prod(w) ** (1 / 3))
    w_ef = float(math.sqrt((w ** 2).mean()))
    s_def = float((((w ** 2 - w_ef ** 2) / w_ef ** 2) ** 2).sum()) if w_ef > 0 else float("nan")

    out = {"period": d, "k": k, "E_R": E_R, "alpha_au": alpha, "red": red, "s": s, "V0": V0,
           "scattering_length": scattering_length, "w_z": w_z, "w_z_harmonic": w_z_harm,
           "harmonic_error": w_z_harm / w_z - 1, "l_z": math.sqrt(hbar / (m_K39 * w_z)),
           "f_amplitude_modulation": f_mod, "R": R, "I4": I4, "E_site": E_site,
           "z_site": z_site, "u_site": u_site, "w_x": w_x, "w_y": w_y,
           "omega2_envelope": (env_x, env_y), "omega2_zero_point": (zp_x, zp_y),
           "plane_origin": plane_origin, "w_geo": w_geo, "w_ef": w_ef, "s_def": s_def}
    if w_x > 0 and w_y > 0:
        out.update(two_d(atom_number, temperature, scattering_length, w_x, w_y, w_z, k, I4,
                         geometry, box_radius, xi))
    return out


def sweep_angle(angles_deg, lam, V0, atom_number, temperature, scattering_length, w_perp,
                depth_in_ER=None, site_points=1200):
    """Period, axial frequency and the two ratios against the beam angle, at
    fixed beam power (V0 fixed, so s = V0/E_R falls as the angle opens)."""
    rows = []
    for ang in angles_deg:
        d, k, E_R = lattice(lam, ang)
        s = V0 / E_R if depth_in_ER is None else float(depth_in_ER)
        Eb = band_energies(s, nmax=max(25, int(3 * math.sqrt(s))))
        wz = (Eb[1] - Eb[0]) * E_R / hbar
        _, _, I4, _, _ = single_site(s, site_points)
        g = 4 * math.pi * scattering_length * k * I4
        mu = hbar * w_perp * math.sqrt(atom_number * max(g, 0.0) / math.pi)
        rows.append((ang, d, s, wz, mu / (hbar * wz), kB * temperature / (hbar * wz)))
    a = np.array(rows)
    return {"angle": a[:, 0], "period": a[:, 1], "s": a[:, 2], "w_z": a[:, 3],
            "mu_over_hwz": a[:, 4], "kT_over_hwz": a[:, 5]}
