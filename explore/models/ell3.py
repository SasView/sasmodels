"""
Pure python triaxial ellipsoid (2d only)
"""
import math

import numpy as np
from numpy import inf

from sasmodels.special import ADAPTIVE_MAX_OUTER, gauss_weights, sas_3j1x_x

name = "ell3"
title = "pure python triaxial ellipsoid"
description = """
        Model for prisms of different cross-sections with orientation average using the Fibonacci quadrature"""
category = "shape:cylinder"
#             ["name", "units", default, [lower, upper], "type", "description"],
parameters = [["sld", "1e-6/Ang^2", 4, [-inf, inf], "sld",
               "Ellipsoid scattering length density"],
              ["sld_solvent", "1e-6/Ang^2", 1, [-inf, inf], "sld",
               "Solvent scattering length density"],
              ["radius_equat_minor", "Ang", 20, [0, inf], "volume",
               "Minor equatorial radius, Ra"],
              ["radius_equat_major", "Ang", 400, [0, inf], "volume",
               "Major equatorial radius, Rb"],
              ["radius_polar", "Ang", 10, [0, inf], "volume",
               "Polar radius, Rc"],
              ["theta", "degrees", 60, [-180, 180], "orientation",
               "polar axis to beam angle"],
              ["phi", "degrees", 60, [-360, 360], "orientation",
               "rotation about beam"],
              ["psi", "degrees", 60, [-360, 360], "orientation",
               "rotation about polar axis"],
             ]

radius_effective_modes = [
    "equivalent biaxial ellipsoid average curvature",
    "equivalent volume sphere", "min radius", "max radius",
    ]


### Functions for geometrical calculations: volume, surface of the cross section, average radius, edge length etc.
def form_volume(radius_equat_minor: float, radius_equat_major: float, radius_polar: float) -> float:
    """
    Computes the volume of a triaxial ellipsoid.

    Returns
    -------
    volume : float
    """
    return 4*np.pi/3*radius_equat_minor*radius_equat_major*radius_polar

def radius_from_curvature(radius_equat_minor: float, radius_equat_major: float, radius_polar: float) -> float:
    # Trivial cases
    if radius_equat_minor == radius_equat_major == radius_polar:
        return radius_polar
    if radius_equat_minor * radius_equat_major * radius_polar == 0.0:
        return 0.0

    radius_1, radius_2, radius_3 = sorted([radius_equat_minor, radius_equat_major, radius_polar])

    if radius_2 - radius_1 > radius_3 - radius_2:
        r_equat_equiv = math.sqrt(radius_2 * radius_3)
        r_polar_equiv = radius_1
    else:
        r_equat_equiv = math.sqrt(radius_1 * radius_2)
        r_polar_equiv = radius_3

    # ratio is always <= 1
    if r_polar_equiv < r_equat_equiv:
        ratio = r_polar_equiv / r_equat_equiv
    else:
        ratio = r_equat_equiv / r_polar_equiv

    e1 = math.sqrt(1.0 - ratio * ratio)
    b1 = 1.0 + math.asin(e1) / (e1 * ratio)
    bL = (1.0 + e1) / (1.0 - e1)
    b2 = 1.0 + 0.5 * ratio * ratio / e1 * math.log(bL)
    delta = 0.75 * b1 * b2
    ddd = 2.0 * (delta + 1.0) * r_polar_equiv * r_equat_equiv * r_equat_equiv

    return 0.5 * math.cbrt(ddd)


def radius_effective(mode: int, radius_equat_minor: float, radius_equat_major: float, radius_polar: float) -> float:
    if mode == 2: # equivalent volume sphere
        return math.cbrt(radius_equat_minor * radius_equat_major * radius_polar)
    if mode == 3: # min radius
        return min(radius_equat_minor, radius_equat_major, radius_polar)
    if mode == 4: # max radius
        return max(radius_equat_minor, radius_equat_major, radius_polar)

    # default and case 1: equivalent biaxial ellipsoid average curvature
    return radius_from_curvature(radius_equat_minor, radius_equat_major, radius_polar)


def _fq(qa, qb, qc, radius_equat_minor, radius_equat_major, radius_polar):
    """
    Computes the form factor amplitude of a cylinder
    Parameters
    ----------
    qa, qb, qc : np.ndarray shape (N,)
        components of the scattering vector q
    Returns
    -------
    Fqabc : np.ndarray of real, shape (N,)
    """
    from sasmodels.special import sas_3j1x_x
    qr = np.sqrt(
        (radius_equat_minor*qa)**2
        + (radius_equat_major*qb)**2
        + (radius_polar*qc)**2
    )
    return sas_3j1x_x(qr)

def Fq(q, sld, sld_solvent, radius_equat_minor, radius_equat_major, radius_polar):
    Ra, Rb, Rc = sorted([radius_equat_minor, radius_equat_major, radius_polar])
    pa, pc = (Ra/Rb)**2 - 1, (Rc/Rb)**2 - 1

    # translate from [-1,1] to [0, pi/2] for outer and [0, 1] for inner
    outer_m, outer_b = math.pi/4, math.pi/4
    inner_m, inner_b = 0.5, 0.5

    max_inner = max(Ra, Rb)
    max_outer = max(max_inner, Rc)

    last_mesh = (0, 0)
    F1_sum = np.empty_like(q.flat)
    F2_sum = np.empty_like(q.flat)
    for k, qk in enumerate(q.flat):
        z_outer, w_outer = gauss_weights(qk*max_outer, ADAPTIVE_MAX_OUTER)
        z_inner, w_inner = gauss_weights(qk*max_inner, len(z_outer))
        mesh_size = len(z_outer), len(z_inner)

        # Assume mesh size is small enough that we can form the entire mesh
        # for a single q. Cache values that are shared for the same mesh size.
        if mesh_size != last_mesh:
            phi = z_outer*outer_m + outer_b
            pa_sinsq_phi = (pa*np.sin(phi)**2)[:, None]
            usq = ((z_inner*inner_m + inner_b)**2)[None, :]
            r = Rb*np.sqrt(pa_sinsq_phi*(1-usq) + (1 + pc*usq))
            weights = w_outer[:, None]*w_inner[None, :]
            last_mesh = mesh_size

#        with np.printoptions(formatter={'float_kind': lambda x: f"{x:.15e}"}, linewidth=1000):
#            print(f"{qk=}\n{r[:,:10]}")
        fq = sas_3j1x_x(qk*r)
        F1_sum[k] = np.sum(weights*fq)
        F2_sum[k] = np.sum(weights*fq**2)

    # translate integration ranges from [-1,1] to [lower,upper] and normalize by 4 pi
    F1_sum *= 0.25  # = outer*um*zm*8.0/(4.0*M_PI)
    F2_sum *= 0.25  # = outer*um*zm*8.0/(4.0*M_PI)

    volume = form_volume(radius_equat_minor, radius_equat_major, radius_polar)
    contrast = (sld - sld_solvent)
    F1 = 1.0e-2 * contrast * volume * F1_sum
    F2 = 1.0e-4 * (contrast * volume)**2 * F2_sum
    return F1, F2
Fq.vectorized = True

def Iqabc(qa, qb, qc, sld, sld_solvent, radius_equat_minor, radius_equat_major, radius_polar):
    intensity = _fq(qa, qb, qc, radius_equat_minor, radius_equat_major, radius_polar)
    volume = form_volume(radius_equat_minor, radius_equat_major, radius_polar)
    #print("iqabc box", sld, sld_solvent, volume, length_a, length_b, length_c)
    s = 1e-2 * (sld - sld_solvent) * volume
    return (s * intensity)**2


def random():
    """Return a random parameter set for the model."""
    a, b, c = 10**np.random.uniform(1, 4.7, size=3)
    pars = dict(
        radius_equat_minor=a,
        radius_equat_major=b,
        radius_polar=c,
    )
    return pars


tests = [
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_average": 10, "length": 200, "sld": 1., "sld_solvent": 0.},
     0.01, 5.62789],
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_average": 10, "length": 200, "sld": 1., "sld_solvent": 0.},
     [0.01, 0.1], [5.62789, 0.73696]],
]

q = 0.1
# april 6 2017, rkh add unit tests
#     NOT compared with any other calc method, assume correct!
# check 2d test after pull #890
qx = q*math.cos(math.pi/6.0)
qy = q*math.sin(math.pi/6.0)
tests = [
    [{}, 0.05, 24.8839548033],
    [{'theta':80., 'phi':10.}, (qx, qy), 166.712060266],
    ]
del qx, qy  # not necessary to delete, but cleaner
