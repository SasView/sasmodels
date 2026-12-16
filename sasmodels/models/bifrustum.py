r"""
This model provides the form factor for a bifrustum whose cross-section is a regular polygon.
Orientation averaging is done by using the Fibonacci quadrature.
This quadrature provides a quasi-uniform distribution of points on the unit sphere
using the golden ratio. The number of points to generate on the unit sphere is set to 500 points, it usually provides
a good balance between accuracy and computational efficiency.

Definition
----------

**Geometry.** The bifrustum is a bipyramid with a regular polygonal cross-section, truncated at both ends.
It is defined by the number of sides :math:`n` (n_sides), the circumradius :math:`R` of the central polygon
(radius_polygon), the half-height :math:`H` of the bipyramid before truncation (half_height) and the truncation
ratio :math:`t` (truncation) with :math:`t = 0` giving a sharp bipyramid and :math:`t = 1` a fully truncated bipyramid with zero thickness. The bifrustum has :math:`3n` vertices.

.. figure:: img/bifrustum-doc.png

    Bifrustum geometry: examples with n=5, n=3 and n=15.

The c axis is along the symmetry axis of the bifrustum.
The a axis passes through a vertex of the central polygon, in the (a,b) plane.

The scattering amplitude of a homogeneous particle is

.. math::

    F(\mathbf{q}) = \int_{V} e^{i\mathbf{q}\cdot\mathbf{r}}\, d^3\mathbf{r}

**Simplex method: decomposition into tetrahedra.** This integral is additive, so the amplitude of the bifrustum is the sum of the amplitudes of non-overlapping
tetrahedra filling its volume:

.. math::

    F_{\text{bifrustum}}(\mathbf{q}) = \sum_{\text{tetrahedra}} F_{\text{tetra}}(\mathbf{q})

The tetrahedra are obtained by a Delaunay triangulation of the :math:`3n` vertices (scipy.spatial.Delaunay).
This approach applies to any convex polyhedron defined by its vertices.
Delaunay only connects the existing vertices: every tetrahedron has its four
corners among the vertices of the polyhedron.
If a degenerate tetrahedron (volume below :math:`10^{-6}` |Ang^3|) is obtained, it is discarded.


.. figure:: img/simplex_method.png

    Bifrustum divided into tetrahedra.

**Form factor of a tetrahedron.** Let :math:`\mathbf{r}_0, \mathbf{r}_1, \mathbf{r}_2, \mathbf{r}_3` be the
vertices of a tetrahedron. As in Yang et al. [1], the origin is placed on the vertex :math:`\mathbf{r}_0`:
the vertices become :math:`\mathbf{v}_0 = \mathbf{0}` and :math:`\mathbf{v}_k = \mathbf{r}_k - \mathbf{r}_0`
(:math:`k = 1, 2, 3`). The position vectors :math:`\mathbf{v}_k` are therefore also the three edges
starting from the origin :math:`\mathbf{v}_0`.
Any point inside is written as :math:`\mathbf{r} = \mathbf{r}_0 + u\mathbf{v}_1 + v\mathbf{v}_2 + w\mathbf{v}_3` with
:math:`u, v, w \geq 0` and :math:`u + v + w \leq 1`. This change of variables maps the integral onto a reference
tetrahedron, with Jacobian :math:`|\det T|`, where :math:`T = (\mathbf{v}_1\ \mathbf{v}_2\ \mathbf{v}_3)`
(:math:`|\det T|` is six times the volume of the tetrahedron). With the projections of :math:`\mathbf{q}` on the
vertices :math:`\mathbf{v}_k`

.. math::

    Q_k = \mathbf{q}\cdot\mathbf{v}_k

The form factor amplitude of a tetrahedron is derived using the projection method described by Yang et al. [1].

.. math::

    F_{\text{tetra}}(\mathbf{q}) = i\,|\det T|\, e^{i\mathbf{q}\cdot\mathbf{r}_0} \left[
        \frac{e^{iQ_1}}{Q_1(Q_1-Q_2)(Q_1-Q_3)}
      + \frac{e^{iQ_2}}{Q_2(Q_2-Q_1)(Q_2-Q_3)}
      + \frac{e^{iQ_3}}{Q_3(Q_3-Q_1)(Q_3-Q_2)}
      - \frac{1}{Q_1 Q_2 Q_3} \right]

where :math:`e^{i\mathbf{q}\cdot\mathbf{r}_0}` is the translation phase term at the origin of the tetrahedron.
For :math:`\mathbf{q} \to 0`, :math:`F_{\text{tetra}} \to |\det T|/6`, the volume of the tetrahedron.

**Expression used in the code.** Since
:math:`e^{i\mathbf{q}\cdot\mathbf{r}_0} e^{iQ_k} = e^{i\mathbf{q}\cdot\mathbf{r}_k}`, the translation phase can be
moved inside the brackets:

.. math::

    F_{\text{tetra}}(\mathbf{q}) = i\,|\det T| \left[
        \frac{e^{i\mathbf{q}\cdot\mathbf{r}_1}}{Q_1(Q_1-Q_2)(Q_1-Q_3)}
      + \frac{e^{i\mathbf{q}\cdot\mathbf{r}_2}}{Q_2(Q_2-Q_1)(Q_2-Q_3)}
      + \frac{e^{i\mathbf{q}\cdot\mathbf{r}_3}}{Q_3(Q_3-Q_1)(Q_3-Q_2)}
      - \frac{e^{i\mathbf{q}\cdot\mathbf{r}_0}}{Q_1 Q_2 Q_3} \right]

The numerators only depend on the positions of the vertices, and the denominators are obtained from the same
projections since :math:`Q_k = \mathbf{q}\cdot\mathbf{r}_k - \mathbf{q}\cdot\mathbf{r}_0`.
Each vertex of the bifrustum belongs to several tetrahedra. :math:`\mathbf{q}\cdot\mathbf{r}_k`
are therefore computed once per vertex here, and reused by every tetrahedron that contains it
(instead of being recomputed for each tetrahedron).

**Singularities.** The general expression has six denominators: :math:`Q_1`, :math:`Q_2`, :math:`Q_3`,
:math:`Q_1-Q_2`, :math:`Q_1-Q_3` and :math:`Q_2-Q_3`. Each of them corresponds to one of the six edges of the
tetrahedron, and is zero when :math:`\mathbf{q}` is perpendicular to this edge:

- :math:`Q_i = \mathbf{q}\cdot\mathbf{v}_i` for the three edges :math:`\mathbf{v}_0\mathbf{v}_i`, which contain the
  origin :math:`\mathbf{v}_0`;
- :math:`Q_i - Q_j = \mathbf{q}\cdot(\mathbf{v}_i - \mathbf{v}_j)` for the three edges
  :math:`\mathbf{v}_i\mathbf{v}_j`, which do not contain the origin.

When :math:`\mathbf{q}` is perpendicular to one or two different edges of the tetrahedron, the general expression needs to be replaced by its limit. 
The singular cases 1 to 5 are classified by the type of edges that are perpendicular to :math:`\mathbf{q}`:

.. figure:: img/tetrahedron_singularities.png

    Edges of a tetrahedron, and directions of :math:`\mathbf{q}` for the singular cases 1 to 5.
    The edges perpendicular to :math:`\mathbf{q}` are coloured: in blue if they contain the origin
    :math:`\mathbf{v}_0`, in orange if they do not.

- **One edge.** Case 1 is for the three edges containing the origin, and case 2 for the three edges
  that do not contain it. Overall (cases 1 and 2), there are six sub-cases for the six different edges.
- **Two edges with a common vertex.** These two edges define a face, so :math:`\mathbf{q}` is perpendicular to the
  whole face and therefore also to its third edge. Case 3 is for the face that does not contain the origin, and
  case 4 for the three faces containing it. Overall (cases 3 and 4), there are four sub-cases for the four faces.
- **Two opposite edges**, i.e. without a common vertex. Each pair has one edge containing the origin and
  one edge that does not contain it. Case 5 contains three sub-cases for the three pairs of opposite edges in a tetrahedron.
- **Any other combination of edges** Case 6 is for :math:`\mathbf{q} \to 0`, where the six denominators tend
  to zero together. It does not correspond to a direction.

These six cases therefore cover all the singularities of the general expression.

The vertex chosen as the origin is arbitrary. The distinction between cases 1 and 2, or between
cases 3 and 4, only depends on this choice and not on the geometry.

Cases 1, 2, 3 and 6 are those of Yang et al. [1]. Cases 4 and 5 are added here: without them, artefacts appear in the 2D scattering patterns.

The expressions below are written with the origin at :math:`\mathbf{v}_0`. The indices
:math:`i, j, k` are the numbers 1, 2 and 3 in any order.

**Case 1** — :math:`\mathbf{q}` perpendicular to the vector :math:`\mathbf{v}_i`, i.e. to the edge
:math:`\mathbf{v}_0\mathbf{v}_i` containing the origin
(:math:`Q_i = 0`, with :math:`Q_j, Q_k \neq 0` and :math:`Q_j \neq Q_k`):

.. math::

    F_P(\mathbf{q}) = i|\det(\mathbf{T})| \left\{
        \frac{\exp(i Q_j)}{Q_j^2 (Q_j - Q_k)} 
      + \frac{\exp(i Q_k)}{Q_k^2 (Q_k - Q_j)} 
      + \frac{Q_j + Q_k + i Q_j Q_k}{Q_j^2 \, Q_k^2}
    \right\}

**Case 2** — :math:`\mathbf{q}` perpendicular to the edge :math:`\mathbf{v}_i\mathbf{v}_j`, which does not contain the origin
(:math:`Q_i = Q_j \neq 0`, with :math:`Q_k \neq 0` and :math:`Q_k \neq Q_i`):

.. math::

    F_E(\mathbf{q}) = i|\det(\mathbf{T})| \left\{
        \frac{\exp(i Q_k)}{Q_k (Q_k - Q_i)^2} 
      + \frac{ Q_k - 2 Q_i + i Q_i^2 - i Q_i Q_k}{Q_i^2 (Q_k - Q_i)^2} \exp(i Q_i)
      - \frac{1}{Q_i^2 \, Q_k}
    \right\}

**Case 3** — :math:`\mathbf{q}` perpendicular to the face opposite to the origin (:math:`\mathbf{v}_1 \mathbf{v}_2 \mathbf{v}_3`)
(:math:`Q_i = Q_j = Q_k \neq 0`):

.. math::

    F_F(\mathbf{q}) = i|\det(\mathbf{T})| \left\{
        \frac{-1}{Q_i^3}
      + \frac{2 - 2 i Q_i - Q_i^2}{2 Q_i^3} \exp(i Q_i)
    \right\}

Since :math:`Q_1 = Q_2 = Q_3`, any of them can be used as :math:`Q_i`.

**Case 4** — :math:`\mathbf{q}` perpendicular to two vertices :math:`\mathbf{v}_i` and :math:`\mathbf{v}_j`,
i.e. to the face :math:`\mathbf{v}_0\mathbf{v}_i\mathbf{v}_j` containing the origin
(:math:`Q_i = Q_j = 0`, with :math:`Q_k \neq 0`).
This is the geometry of case 3, seen from another vertex. Taking :math:`\mathbf{v}_k` as the origin,
the three other vertices all have the projection
:math:`\mathbf{q}\cdot(\mathbf{v}_l - \mathbf{v}_k) = 0 - Q_k = -Q_k`: this is case 3 with
:math:`Q_i = -Q_k`. Coming back to the origin :math:`\mathbf{v}_0` multiplies the result by the
translation phase :math:`e^{iQ_k}` (:math:`|\det T|` is unchanged), which gives

.. math::

    F(\mathbf{q}) = i |\det(\mathbf{T})| \,
        \frac{\exp(i Q_k) - 1 - i Q_k + Q_k^2/2}{Q_k^3}

**Case 5** — :math:`\mathbf{q}` perpendicular to vertex :math:`\mathbf{v}_i` and to the opposite edge
:math:`\mathbf{v}_j\mathbf{v}_k`, i.e. to the two opposite edges :math:`\mathbf{v}_0\mathbf{v}_i` and
:math:`\mathbf{v}_j\mathbf{v}_k` (:math:`Q_i = 0` and :math:`Q_j = Q_k \neq 0`).
These are the conditions of case 1 and of case 2 at the same time, and both formulas are singular
there. The expression is obtained as the limit of the case 1 formula when :math:`Q_k = Q_j + \varepsilon`,
:math:`\varepsilon \to 0`. Its third term has no singularity and tends to :math:`i(2 + iQ_j)/Q_j^3`.
Its first two terms diverge, but together they form a difference quotient,

.. math::

    i\,\frac{g(Q_j + \varepsilon) - g(Q_j)}{\varepsilon} \;\longrightarrow\; i\,g'(Q_j)
    = \frac{i\,e^{iQ_j}(iQ_j - 2)}{Q_j^3},
    \qquad g(x) = \frac{e^{ix}}{x^2}

which gives

.. math::

    F(\mathbf{q}) = i|\det(\mathbf{T})| \,
        \frac{(i Q_j - 2)\exp(i Q_j) + i Q_j + 2}{Q_j^3}


**Case 6** — :math:`\mathbf{q} \to 0` (first-order Taylor expansion):

.. math::

    F_V(\mathbf{q}) = V_\mathrm{T}
      + i|\det(\mathbf{T})| \, \frac{(Q_1 + Q_2 + Q_3)}{24}

where the tetrahedral volume is :math:`V_\mathrm{T} = |\det(\mathbf{T})| / 6`.

**Orientation average**: The 1D form factor corresponds to the orientation
average with all the possible orientations having the same probability.
Instead of rotating the shape through all the possible orientations,
it is equivalent to integrate the 3D scattering vector over a sphere
of radius q with the shape in its reference orientation.

The sphere is sampled using Fibonacci quadrature to provide a quasi-uniform
distribution of points on the unit sphere.
The distribution of the N points is computed using the golden ratio
(see fibonacci.py). Each point of the quadrature on the unit sphere
corresponds to a vector :math:`\mathbf{u}_{j}`. In the sum,
all weights :math:`w_j` are taken identical and equal to :math:`\frac{1}{N}`.

.. math::

    P(q) =  \sum_{j=1}^{N} w_j I(q\mathbf{u}_{j}, R, t)

.. figure:: img/fibonacci_sphere.png

    Fibonacci sphere using N=5810 points.

And the 1D scattering intensity is calculated as:

.. math::

    I(q) = \text{scale} \times V \times (\rho_\text{p} -
    \rho_\text{solvent})^2 \times P(q)

where V is the volume of the bifrustum, ρ
is the scattering length inside the volume, ρ *solvent*
is the scattering length of the solvent, and (if the data are in absolute
units) *scale* represents the volume fraction (which is unitless).

Validation
----------

The model has been tested against experimental data obtained on truncated gold bipyramids with pentagonal cross-section synthetized by Claire Goldmann at LPS, Orsay.
Moreover, comparisons with Debye formula calculations were made using DebyeCalculator library (https://github.com/FrederikLizakJohansen/DebyeCalculator).
Good agreement was found at q < 0.6 1/Angstrom.

References
----------

1. Yang, T., Chen, X., Zhang, J., Ma, J., & Liu, S. (2023).
   Form factor of any polyhedron and its singularities derived from a projection method.
   *Journal of Applied Crystallography*, 56(1), 167–177. https://doi.org/10.1107/s160057672201130x


2. Li, X., Shew, C., He, L., Meilleur, F., Myles, D. A. A., Liu, E., Zhang, Y., Smith, G. S.,
   Herwig, K. W., Pynn, R., & Chen, W. (2011). Scattering functions of Platonic solids.
   *Journal Of Applied Crystallography*, 44(3), 545‑557. https://doi.org/10.1107/s0021889811011691

3. Croset, B. (2017). Form factor of any polyhedron : a general compact formula and its singularities.
   *Journal Of Applied Crystallography*, 50(5), 1245‑1255. https://doi.org/10.1107/s1600576717010147



Authorship and Verification
----------------------------

* **Authors:** Chi-Huan Tung (tungc@ornl.gov)
             Marianne Imperor-Clerc (marianne.imperor@cnrs.fr)
             Sara Mokhtari (smokhtari@insa-toulouse.fr)

* **Last Modified by:** SM **Date:** 04 November 2026

* **Last Reviewed by:** MIC **Date:** 04 November 2026

"""
import math

import numpy as np
from numpy import inf
from scipy.spatial import Delaunay

from sasmodels.special.fibonacci import fibonacci_sphere

name = "bifrustum"
title = "Bifrustum"
description = """
        Model for a bifrustum with orientation average using the Fibonacci quadrature"""
category = "shape:polyhedron"
#             ["name", "units", default, [lower, upper], "type", "description"],
parameters = [["sld", "1e-6/Ang^2", 126., [-inf, inf], "sld",
               "scattering length density"],
              ["sld_solvent", "1e-6/Ang^2", 9.4, [-inf, inf], "sld",
               "Solvent scattering length density"],
              ["n_sides", "", 5, [3, 50], "volume",
               "Number of sides"],
              ["radius_polygon", "Ang", 50, [0., inf], "volume",
               "Circumradius of the polygonal cross-section"],
              ["half_height", "Ang", 250, [0., inf], "volume",
               "Half-height of the bifrustum (without truncation)"],
              ["truncation", "", 0.5, [0., 1.], "volume",
               "Truncation ratio, t = 0 → sharp bipyramid and t = 1 → fully truncated to zero thickness"],
              ["theta", "degrees", 0, [-180, 180], "orientation", "c axis to beam angle"],
              ["phi", "degrees", 0, [-360, 360], "orientation", "rotation about beam"],
              ["psi", "degrees", 0, [-360, 360], "orientation", "rotation about c axis"],
               ]

### Functions for geometrical calculations: volume and vertices of the bifrustum
def form_volume(n_sides, radius_polygon, half_height, truncation):
    """
    Computes the volume of a bifrustum.
    Parameters
    ----------
    n_sides : int
        Number of sides of the regular polygon cross-section.
    radius_polygon : float
        Circumradius of the regular polygon cross-section.
    half_height : float
        Half-height of the bipyramid (without truncation).
    truncation : float
        Truncation ratio of the bipyramid.
    Returns
    -------
    volume : float
        Volume of the bifrustum.
    """
    angle    = math.pi / n_sides
    r_top    = radius_polygon * truncation  # circumradius of the top polygon

    a_base   = 2 * radius_polygon * math.sin(angle)   # edge length of the base polygon
    a_top    = 2 * r_top * math.sin(angle)   # edge length of the top polygon
    apo_base = radius_polygon * math.cos(angle)       # apothem base
    apo_top  = r_top * math.cos(angle)       # apothem top

    A_base = 0.5 * n_sides * a_base * apo_base     # base polygon area
    A_top  = 0.5 * n_sides * a_top  * apo_top      # area of the top polygon

    V_bipyramid = (2/3) * A_base * half_height                  # complete bipyramid
    V_cap       = (1/3) * A_top  * (half_height * truncation)            # each cut pyramid
    volume      = V_bipyramid - 2 * V_cap

    return volume

def bifrustum_verts(n_sides, radius_polygon, half_height, truncation):
    """
    Generate the 3D coordinates of a bifrustum shape (truncated bipyramid).

    Parameters:
    - n_sides: int
        Number of sides in the base polygon (e.g., 5 for a pentagon).
    - radius_polygon: float
        Circumradius of the base polygon.
    - half_height: float
        Half-height from center to apex (before truncation).
    - truncation: float
        Truncation ratio:
          t = 0 → sharp bipyramid,
          t = 1 → fully truncated to zero thickness.

    Returns:
    - verts: (3n, 3) np.ndarray
        Coordinates of vertices: base (z=0), upper (z=+), and lower (z=-).
    """
    n_sides = int(n_sides)
    angles = np.linspace(0, 2 * np.pi, n_sides, endpoint=False)

    base = np.stack([radius_polygon * np.cos(angles), radius_polygon * np.sin(angles), np.zeros(n_sides)], axis=1)
    radius_truncated = radius_polygon * truncation
    z_up = half_height * (1 - truncation)
    up = np.stack([radius_truncated * np.cos(angles), radius_truncated * np.sin(angles), np.full(n_sides, z_up)], axis=1)
    down = np.stack([radius_truncated * np.cos(angles), radius_truncated * np.sin(angles), np.full(n_sides, -z_up)], axis=1)

    verts = np.vstack([base, up, down])
    return verts

# Functions for the form factor calculation of the bifrustum using the simplex method (Delaunay triangulation)
def delaunay(verts):
    """
    Compute the Delaunay triangulation of a set of vertices.

    Parameters:
    - verts: (3*n_sides, 3) np.ndarray of vertex coordinates.

    Returns:
    - tetrahedra: (M, 4) np.ndarray of indices of vertices forming each tetrahedron.
    """

    delaunay_result = Delaunay(verts)
    return delaunay_result.simplices

def compute_tetrahedra_volumes(verts):
    """
    Compute volume of each tetrahedron.

    Parameters:
    - verts: (3*n_sides, 3) np.ndarray of vertex coordinates.

    Returns:
    - volumes: (M,) np.ndarray of positive volumes.
    """
    tetrahedra = delaunay(verts)
    v0 = verts[tetrahedra[:, 0]]
    v1 = verts[tetrahedra[:, 1]]
    v2 = verts[tetrahedra[:, 2]]
    v3 = verts[tetrahedra[:, 3]]

    # Compute the signed volume of each tetrahedron using the scalar triple product
    cross = np.cross(v1 - v0, v2 - v0)
    dot = np.einsum('ij,ij->i', cross, v3 - v0)
    volumes = np.abs(dot) / 6.0

    volume_threshold = 1e-6

    # Filter out tetrahedra with volumes below the threshold
    valid_indices = np.where(volumes > volume_threshold)[0]

    # Filter tetrahedra and volumes
    filtered_tetrahedra = tetrahedra[valid_indices]
    filtered_volumes = volumes[valid_indices]

    total_volume = np.sum(filtered_volumes)

    return total_volume, filtered_tetrahedra, filtered_volumes


def fix_tetrahedron_orientations(verts, tetrahedra):
    """
    Ensure all tetrahedra are right-handed (positive volume).

    Parameters:
    - verts: (N, 3)
    - tetrahedra: (M, 4)

    Returns:
    - corrected_tetrahedra: (M, 4)
    """
    corrected = tetrahedra.copy()
    # Check the orientation of each tetrahedron
    for i, tet in enumerate(tetrahedra):
        v0, v1, v2, v3 = verts[tet]
        signed_vol = np.dot(np.cross(v1 - v0, v2 - v0), v3 - v0)
        if signed_vol < 0:
            corrected[i] = [tet[0], tet[2], tet[1], tet[3]]
    return corrected


def Fq_ortho(qa, qb, qc, V1, V2, V3):
    """
    General function that computes the form factor amplitude
    of a tetrahedron, with its vertex V0 at the origin.
    Takes in account the singularities:
     - 1.1, 1.2, 1.3 Q_i = 0 (here Q_i is Q_1, Q_2 or Q_3):
       q is perpendicular to the position vector of the vertex Vi,
       i.e. to the edge V0Vi (V1 = r1 - r0, V2 = r2 - r0, V3 = r3 - r0)
     - 2.1, 2.2, 2.3 Q_i = Q_j: q perpendicular to an edge ViVj
       (edges that do not contain the vertex at the origin)
     - 3. q perpendicular to a face (the face V1V2V3, opposite to the origin)
     - 4. q perpendicular to a face containing the origin V0 (two Q_i = 0)
     - 5. q perpendicular to two opposite edges (Q_i = 0 and Q_j = Q_k)
     - 6. q tending to 0
    Cases 4 and 5 are not covered in the original paper and are added here.
    Code written by Tianjuan Yang [1], adapted by Sara Mokhtari.

    Parameters
    ----------
    qa, qb, qc : float
        Components of the scattering vector q
    V1, V2, V3 : array-like
        Coordinates of the three vertices of the tetrahedron
        (V0 is at the origin and not used).

    Returns
    -------
    scattering_amplitude :
        Form factor amplitude of the tetrahedron at the
        specific three dimensional q.
    """

    T = np.array([V1, V2, V3]).T
    Q1 = qa * V1[0] + qb * V1[1] + qc * V1[2]
    Q2 = qa* V2[0] + qb * V2[1] + qc * V2[2]
    Q3 = qa * V3[0] + qb * V3[1] + qc * V3[2]
    det_T = np.linalg.det(T)
    scattering_amplitude = np.zeros_like(Q1, dtype=complex)

    # Calculation at singularities
    # 1.1 q perpendicular to a point's position vector  V1 (Q_i = 0, here Q_i is Q_1)
    row2 = (
        (np.abs(Q1) <= 1e-9) & (np.abs(Q2) >= 1e-9) &
        (np.abs(Q3) >= 1e-9) & (np.abs(Q2 - Q3) >= 1e-9))
    scattering_amplitude[row2] = det_T * (
        1j * np.exp(1j * Q2[row2]) /
        (Q2[row2]**2 * (Q2[row2] - Q3[row2])) +
        1j * np.exp(1j * Q3[row2]) /
        (Q3[row2]**2 * (Q3[row2] - Q2[row2])) +
        1j * (Q2[row2] + Q3[row2] +
              1j * Q2[row2] * Q3[row2]) /
        (Q2[row2]**2 * Q3[row2]**2))


    # 1.2 q perpendicular to a point's position vector V2 (Q_i = 0, here Q_i is Q_2)
    row3 = (
        (np.abs(Q2) <= 1e-9) & (np.abs(Q1) >= 1e-9) &
        (np.abs(Q3) >= 1e-9) & (np.abs(Q1 - Q3) >= 1e-9))
    scattering_amplitude[row3] = det_T * (
        1j * np.exp(1j * Q1[row3]) /
        (Q1[row3]**2 * (Q1[row3] - Q3[row3])) +
        1j * np.exp(1j * Q3[row3]) /
        (Q3[row3]**2 * (Q3[row3] - Q1[row3])) +
        1j * (Q1[row3] + Q3[row3] +
              1j * Q1[row3] * Q3[row3]) /
        (Q1[row3]**2 * Q3[row3]**2))

    # 1.3 q perpendicular to a point's position vector V3 (Q_i = 0, here Q_i is Q_3)
    row4 = (
        (np.abs(Q3) <= 1e-9) & (np.abs(Q1) >= 1e-9) &
        (np.abs(Q2) >= 1e-9) & (np.abs(Q1 - Q2) >= 1e-9))
    scattering_amplitude[row4] = det_T * (
        1j * np.exp(1j * Q1[row4]) /
        (Q1[row4]**2 * (Q1[row4] - Q2[row4])) +
        1j * np.exp(1j * Q2[row4]) /
        (Q2[row4]**2 * (Q2[row4] - Q1[row4])) +
        1j * (Q1[row4] + Q2[row4] +
              1j * Q1[row4] * Q2[row4]) /
        (Q1[row4]**2 * Q2[row4]**2))

    # 2.1 q perpendicular to an edge (Q_i = Q_j, here Q_i is Q_1 and Q_j is Q_3)
    row5 = (
        (np.abs(Q1 - Q3) < 1e-9) & (np.abs(Q1) >= 1e-9) &
        (np.abs(Q1 - Q2) >= 1e-9) & (np.abs(Q3) >= 1e-9))
    scattering_amplitude[row5] = det_T * (
        1j * np.exp(1j * Q2[row5]) /
        (Q2[row5] * (Q2[row5] - Q1[row5])**2) +
        np.exp(1j * Q1[row5]) *
        (1j * Q2[row5] - 2j * Q1[row5] -
         Q1[row5]**2 + Q1[row5] * Q2[row5]) /
        ((Q2[row5] - Q1[row5])**2 * Q1[row5]**2) -
        1j / (Q1[row5]**2 * Q2[row5]))

    # 2.2 q perpendicular to an edge (Q_i = Q_j, here Q_i is Q_1 and Q_j is Q_2)
    row6 = (
        (np.abs(Q1 - Q2) < 1e-9) & (np.abs(Q1) >= 1e-9) &
        (np.abs(Q2 - Q3) >= 1e-9) & (np.abs(Q2) >= 1e-9))
    scattering_amplitude[row6] = det_T * (
        1j * np.exp(1j * Q3[row6]) /
        (Q3[row6] * (Q3[row6] - Q1[row6])**2) +
        np.exp(1j * Q1[row6]) *
        (1j * Q3[row6] - 2j * Q1[row6] -
         Q1[row6]**2 + Q1[row6] * Q3[row6]) /
        ((Q3[row6] - Q1[row6])**2 * Q1[row6]**2) -
        1j / (Q1[row6]**2 * Q3[row6]))

    # 2.3 q perpendicular to an edge (Q_i = Q_j, here Q_i is Q_2 and Q_j is Q_3)
    row7 = (
        (np.abs(Q2 - Q3) < 1e-9) & (np.abs(Q2) >= 1e-9) &
        (np.abs(Q1 - Q3) >= 1e-9) & (np.abs(Q3) >= 1e-9))
    scattering_amplitude[row7] = det_T * (
        1j * np.exp(1j * Q1[row7]) /
        (Q1[row7] * (Q1[row7] - Q2[row7])**2) +
        np.exp(1j * Q2[row7]) *
        (1j * Q1[row7] - 2j * Q2[row7] -
         Q2[row7]**2 + Q2[row7] * Q1[row7]) /
        ((Q1[row7] - Q2[row7])**2 * Q2[row7]**2) -
        1j / (Q2[row7]**2 * Q1[row7]))

    # 3. q perpendicular to a face (Q_i = Q_j = Q_k, here Q_i is Q_1, Q_j is Q_2 and Q_k is Q_3)
    # Here the face is the opposite to the vertex V0, the one at the origin
    row8 = (
        (np.abs(Q1 - Q2) <= 1e-5) &
        (np.abs(Q1 - Q3) <= 1e-5) &
        (np.abs(Q2 - Q3) <= 1e-5) &
        (np.abs(Q1) >= 1e-9) & (np.abs(Q2) >= 1e-9) &
        (np.abs(Q3) >= 1e-9))
    scattering_amplitude[row8] = det_T * (
        np.exp(1j * Q1[row8]) *
        (2j + 2 * Q1[row8] - 1j * Q1[row8]**2) /
        (2 * Q1[row8]**3) - 1j / Q1[row8]**3)

    # Cases 4 and 5 are not in the original paper. They must come after cases 1-3:
    # the masks of cases 2.x do not check that the third Q is non-zero, so case 5 points
    # also match case 2.x (whose formula divides by that Q) and have to be overwritten here.
    zero1, zero2, zero3 = (np.abs(Q1) < 1e-9), (np.abs(Q2) < 1e-9), (np.abs(Q3) < 1e-9)
    n_zero = zero1.astype(int) + zero2 + zero3

    # 4. q perpendicular to the face V0ViVj, which contains the origin
    # (Q_i = Q_j = 0, Q_k != 0).
    # Same geometry as case 3, seen from another vertex: with Vk as origin, the three
    # other vertices all have the projection q.(V - Vk) = -Q_k, which is case 3 with
    # Q_i = -Q_k. Coming back to the origin V0 multiplies by the phase e^{i Q_k}.
    # The non-zero projection is Q_k = Q1 + Q2 + Q3 (the two others are zero).
    row10 = (n_zero == 2)
    Qk = Q1[row10] + Q2[row10] + Q3[row10]
    scattering_amplitude[row10] = det_T * (
        1j * (np.exp(1j * Qk) - 1 - 1j * Qk + Qk**2 / 2) / Qk**3)

    # 5. q perpendicular to two opposite edges V0Vi and VjVk
    # (Q_i = 0 and Q_j = Q_k != 0): conditions of case 1 and case 2 at the same time,
    # where both formulas are singular.
    # Limit of the case 1 formula with Q_k = Q_j + eps, eps -> 0: its two divergent terms
    # form i [g(Q_j + eps) - g(Q_j)] / eps with g(x) = e^{ix}/x^2, whose limit is i g'(Q_j).
    # The non-zero projection is Q_j = Q_k = (Q1 + Q2 + Q3) / 2 (the third one is zero).
    row11 = (
        (zero1 & (np.abs(Q2 - Q3) < 1e-9)) |
        (zero2 & (np.abs(Q1 - Q3) < 1e-9)) |
        (zero3 & (np.abs(Q1 - Q2) < 1e-9))) & (n_zero == 1)
    Qj = (Q1[row11] + Q2[row11] + Q3[row11]) / 2
    scattering_amplitude[row11] = det_T * (
        1j * ((1j * Qj - 2) * np.exp(1j * Qj) + 1j * Qj + 2) / Qj**3)

    # 6. q tending to 0 (first-order Taylor expansion)
    # The integral of u (or v, w) over the reference tetrahedron is 1/24
    row9 = (Q1**2 + Q2**2 + Q3**2 < 1e-6)
    scattering_amplitude[row9] = (
        det_T / 6 +
        1j * det_T * (Q1[row9] + Q2[row9] + Q3[row9]) / 24)

    # Regular case of Fq_ortho
    regular = ~(row2 | row3 | row4 | row5 | row6 | row7 | row8 | row9 | row10 | row11)
    scattering_amplitude[regular] = det_T * (
        1j * np.exp(1j * Q3[regular]) /
        (Q3[regular] * (Q3[regular] - Q2[regular]) * (Q3[regular] - Q1[regular])) +
        1j * np.exp(1j * Q2[regular]) /
        (Q2[regular] * (Q2[regular] - Q1[regular]) * (Q2[regular] - Q3[regular])) +
        1j * np.exp(1j * Q1[regular]) /
        (Q1[regular] * (Q1[regular] - Q2[regular]) * (Q1[regular] - Q3[regular])) -
        1j / (Q1[regular] * Q2[regular] * Q3[regular]))

    return scattering_amplitude

# To use Fq_ortho only for points near a singular case,
# we define a margin that is wider than all the thresholds of Fq_ortho.
NEAR_SINGULAR = 1e-3


def Fqabc(qa, qb, qc, n_sides, radius_polygon, half_height, truncation):
    """
    Computes the form factor amplitude of the bifrustum, as the sum of the
    amplitudes of all the tetrahedra that compose it, from the three components
    of the scattering vector q and the geometry of the bifrustum.

    Parameters
    ----------
    qa, qb, qc : float or array
        Components of the scattering vector q
    n_sides : int
        Number of sides of the regular polygon cross-section.
    radius_polygon : float
        Circumradius of the regular polygon cross-section.
    half_height : float
        Half the height of the bifrustum.
    truncation : float
        The truncation of the bifrustum.

    Returns
    -------
    Fqabc :
        Form factor amplitude of the bifrustum at the
        specific three dimensional q.
        Zero if the bifrustum is flat (radius_polygon = 0, half_height = 0 or truncation = 1).
    """

    # Flat bifrustum (zero volume): all the vertices lie on a line or in a plane, so the
    # Delaunay triangulation is not possible (Qhull error). Its amplitude is zero.
    if radius_polygon == 0 or half_height == 0 or truncation == 1:
        return np.zeros_like(qa, dtype=complex)

    # Generate the vertices of the bifrustum and compute the tetrahedra volumes
    verts = bifrustum_verts(n_sides, radius_polygon, half_height, truncation)
    _ , filtered_tetrahedra, _ = compute_tetrahedra_volumes(verts)

    # Ensure that all tetrahedra are right-handed (positive volume)
    tetrahedra_fixed = fix_tetrahedron_orientations(verts, filtered_tetrahedra)

    # New optimization: shared vertices.
    # Each vertex of the bifrustum belongs to several tetrahedra. q·r_k and e^{i q·r_k} are therefore
    # computed once per vertex here, and reused by every tetrahedron that contains it
    # (instead of being recomputed for each tetrahedron).
    P = [qa * v[0] + qb * v[1] + qc * v[2] for v in verts]  # P[k] = q·r_k
    E = [np.exp(1j * p) for p in P]                         # E[k] = e^{i q·r_k}
    F = np.zeros_like(qa, dtype=complex)

    for tet in tetrahedra_fixed:
        i0, i1, i2, i3 = tet
        Q1, Q2, Q3 = P[i1] - P[i0], P[i2] - P[i0], P[i3] - P[i0]  # Q_k = q·(r_k - r_0)
        Q12, Q13, Q23 = Q1 - Q2, Q1 - Q3, Q2 - Q3

        # New optimization: only the points near a singular case are sent to Fq_ortho.

        # First, the regular case of Fq_ortho, written with the absolute phases of the vertices so that E is reused:
        # F = i·det_T·[ e^{iP1}/(Q1·Q12·Q13) - e^{iP2}/(Q2·Q12·Q23) + e^{iP3}/(Q3·Q13·Q23) - e^{iP0}/(Q1·Q2·Q3) ]
        # It is computed at every point; the points near a singular case will be replaced after.
        det_T = np.linalg.det(verts[[i1, i2, i3]] - verts[i0])  # positive after fix_tetrahedron_orientations
        with np.errstate(divide='ignore', invalid='ignore'): # if any of the denominators is zero, the result will be NaN or inf, which will be replaced by Fq_ortho
            f = 1j * det_T * (E[i1] / (Q1 * Q12 * Q13)
                              - E[i2] / (Q2 * Q12 * Q23)
                              + E[i3] / (Q3 * Q13 * Q23)
                              - E[i0] / (Q1 * Q2 * Q3))

        # Points near a singular case: one of the denominators Q1, Q2, Q3, Q12, Q13, Q23 is small.
        # This is deliberately a single, wide margin (NEAR_SINGULAR), not the exact conditions of Fq_ortho:
        # these points are sent to Fq_ortho, which handles all cases (regular included) and is the only
        # place where the singular cases and their thresholds are decided. The margin only has to cover
        # them (Fq_ortho uses 1e-9 for vertices/edges, 1e-5 for faces and |Q|² < 1e-6 for q -> 0).
        smallest = np.minimum.reduce([np.abs(Q1), np.abs(Q2), np.abs(Q3), # take the minimum of all the denominators
                                      np.abs(Q12), np.abs(Q13), np.abs(Q23)])
        near = smallest < NEAR_SINGULAR # larger than the thresholds of Fq_ortho
        if near.any():
            # Fq_ortho places r_0 at the origin, hence the translation phase e^{i q·r_0} = E[i0]
            r0 = verts[i0]
            V1, V2, V3 = verts[i1] - r0, verts[i2] - r0, verts[i3] - r0
            # (some cases of Fq_ortho overlap and are overwritten by a later case: ignore their warnings)
            with np.errstate(divide='ignore', invalid='ignore'):
                f[near] = Fq_ortho(qa[near], qb[near], qc[near], V1, V2, V3) * E[i0][near]

        F += f

    return F


def _Iqabc(qa, qb, qc, n_sides, radius_polygon, half_height, truncation): # proportional to the volume**2
    """
    Computes the scattered intensity of the tetrahedron at the specific
    three dimensional q components from the form factor amplitude Fqabc.
    Parameters
    ----------
    qa, qb, qc : float or array
        Components of the scattering vector q
    n_sides : int
        Number of sides of the regular polygon cross-section.
    radius : float
        Circumradius of the regular polygon cross-section.
    Returns
    -------
    Iqabc : float or array
        Scattered intensity of the bifrustum at the specific three
        dimensional q components.
    """
    A = Fqabc(qa, qb, qc, n_sides, radius_polygon, half_height, truncation)
    intensity = (np.abs(A))**2  # intensity is proportional to the volume
    return intensity

def Iqabc(qa, qb, qc, sld, sld_solvent, n_sides, radius_polygon, half_height, truncation): # proportionnal to the volume**2
    """
    Computes the scattered intensity of the truncated tetrahedron at the specific
    three dimensional q components from the form factor amplitude Fqabc.
    Parameters
    ----------
    qa, qb, qc : float or array
        Components of the scattering vector q
    sld, sld_solvent :
        Contrast of scattering length density
    radius_polygon : float
        Circumradius of the full tetrahedron.
    half_height : float
        Half-height of the bipyramid.
    truncation : float
        Truncation parameter.
    Returns
    -------
    Iqabc : float or array
        Scattered intensity of the bifrustum at the specific three
        dimensional q components.
    """
    intensity = _Iqabc(qa, qb, qc, n_sides, radius_polygon, half_height, truncation)  # shape (nq, npoints)
    return intensity * ((sld - sld_solvent)**2 * 10**-4)

def Iq(q, sld, sld_solvent, n_sides: int, radius_polygon: float, half_height: float, truncation: float, npoints_fibonacci: int = 500):
    """
    Computes the scattering intensity I(q) of tetrahedrons averaged over all
    orientations using the Fibonacci quadrature.
    The number of points on the sphere is set by npoints_fibonacci.
    Each point has an equal weight = 1/npoints_fibonacci.
    Parameters
    ----------
    q : float or array
        Norm of the scattering vector
    sld, sld_solvent :
        Contrast of scattering length density
    n_sides : int
        Number of sides of the regular polygon cross-section.
    radius_polygon : float
        Circumradius of the regular polygon cross-section.
    half_height : float
        Half-height of the bipyramid.
    truncation : float
        Truncation ratio of the bipyramid.
    npoints_fibonacci : int
        Number of Fibonacci points on the sphere, set to 500 by default
        (higher number increases accuracy but also computation time,
          500 is usually a good compromise)
    Returns
    -------
    Iq : ndarray
        Scattering intensity averaged over all orientations
    """

    q = np.atleast_1d(q)
    q_unit, w = fibonacci_sphere(npoints_fibonacci)   # shape (npoints, 3)

    # Projections
    qa = q[:, np.newaxis] * q_unit[:, 0][np.newaxis, :]
    qb = q[:, np.newaxis] * q_unit[:, 1][np.newaxis, :]
    qc = q[:, np.newaxis] * q_unit[:, 2][np.newaxis, :]
    # Compute intensity
    intensity = _Iqabc(qa, qb, qc, n_sides, radius_polygon, half_height, truncation)
    # Uniform average over the sphere
    integral = np.mean(intensity, axis=1)

    return (integral) * (sld - sld_solvent)**2 * 10**-4

Iq.vectorized = True

tests = [
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.},
     0.01, 94.64139],
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.},
     [0.01, 0.1], [94.64139, 0.37072]],

    # 2D tests on singular directions (cases 1 to 6 of the documentation).
    # q along the c axis for any n, and in-plane directions that depend on n

    # q along the a axis, n = 4
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.,
      "theta": 0, "phi": 0, "psi": 0},
     (0.05, 0.0), 71.94842], # (qx, qy) = (0.05, 0.0) (q not too small to not be in the q -> 0 = case 6)

    # q along the a axis, the diagonal and the b axis for n = 8 (same value by the 45 deg symmetry).
    [{"background": 0, "scale": 1, "n_sides": 8, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.,
      "theta": 0, "phi": 0, "psi": 0},
     [(0.05, 0.0), (0.05/np.sqrt(2), 0.05/np.sqrt(2)), (0.0, 0.05)], [75.57765, 75.57765, 75.57765]], # a: (0.05, 0), diagonal: (0.05/sqrt(2), 0.05/sqrt(2)), b: (0, 0.05)

    # Same directions with the particle rotated by phi = -45 or 45 deg (old artifact of the previous implementation)
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.,
      "theta": 0, "phi": -45, "psi": 0},
     (0.05/np.sqrt(2), -0.05/np.sqrt(2)), 71.94842],
    # q along the c axis, n = 8, theta = 90, phi = 45
    [{"background": 0, "scale": 1, "n_sides": 8, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.,
      "theta": 90, "phi": 45, "psi": 0},
     (0.01/np.sqrt(2), 0.01/np.sqrt(2)), 42.49457],

    # q along the c axis, n = 3, 4 and 8
    [{"background": 0, "scale": 1, "n_sides": 3, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.,
      "theta": 90, "phi": 0, "psi": 0},
     (0.01, 0.0), 19.51688],
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.,
      "theta": 90, "phi": 0, "psi": 0},
     (0.01, 0.0), 30.04820],
    [{"background": 0, "scale": 1, "n_sides": 8, "radius_polygon": 50, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.,
      "theta": 90, "phi": 0, "psi": 0},
     (0.01, 0.0), 42.49457],

    # Flat bifrustum (zero volume): the intensity is zero (no Delaunay error), in 1D and 2D
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_polygon": 0, "half_height": 500, "truncation": 0.5, "sld": 1., "sld_solvent": 0.},
     [0.01, 0.1], [0.0, 0.0]],
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_polygon": 50, "half_height": 0, "truncation": 0.5, "sld": 1., "sld_solvent": 0.},
     0.01, 0.0],
    [{"background": 0, "scale": 1, "n_sides": 4, "radius_polygon": 50, "half_height": 500, "truncation": 1., "sld": 1., "sld_solvent": 0.,
      "theta": 0, "phi": 0, "psi": 0},
     (0.05, 0.0), 0.0],
]
