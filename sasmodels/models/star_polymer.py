r"""
Definition
----------

Calculates the scattering from a simple star polymer with f equal Gaussian coil
arms. In the case of this model, a star is defined as a branched polymer with
all the branches emanating from a common central point.  It is derived as a
special case of the Benoit model for general branched polymers\ [#Benoit1953]_
as also used by Richter *et al.*\ [#Richter1989]_

For a star with $f$ arms the scattering intensity $I(q)$ is calculated as

.. math::

    I(q) = \frac{2}{fv^2}\left[ v-1+\exp(-v)+\frac{f-1}{2}
           \left[ 1-\exp(-v)\right]^2\right]

where

.. math:: v=\frac{uf}{(3f-2)}

and

.. math:: u = \left\langle R_{g}^2\right\rangle q^2

contains the square of the ensemble average radius-of-gyration of the full
polymer while v contains the radius of gyration of a single arm $R_{arm}$.
The two are related as:

.. math:: R_{arm}^2 = \frac{f}{3f-2} R_{g}^2

Regarding the number of arms; when there is only one arm, $f = 1$, the Debye
Gaussian coil equation is recovered. This $f$ must also be a whole number, so a
non-integer value of *arms* is quietly rounded to the nearest integer before
$I(q)$ is calculated, with halves rounded up. For example, *arms* = 3.3 is
calculated as $f = 3$ and *arms* = 3.5 as $f = 4$. The input value is not
changed, so it may differ from the $f$ that was actually used for the model.

Because $I(q)$ only changes in integer steps of *arms*, gradient-based
optimizers such as Levenberg-Marquardt cannot refine this parameter. Instead,
fix *arms* and compare fits at different integer values or use an optimizer
such as DREAM that supports integer parameters.

.. note::
   Star polymers in solutions tend to have strong interparticle and osmotic
   effects. Thus the Benoit equation may not work well for many real cases.
   A newer model for star polymer incorporating excluded volume has been
   developed by Li et al in arXiv:1404.6269 [physics.chem-ph].  Also, at small
   $q$ the scattering, i.e. the Guinier term, is not sensitive to the number of
   arms, and hence 'scale' here is simply $I(q=0)$ as described for the
   :ref:`mono-gauss-coil` model, using volume fraction $\phi$ and volume V
   for the whole star polymer.

References
----------

.. [#Benoit1953] \H. Benoit *J. Polymer Science*, 11, 507-510 (1953)
.. [#Richter1989] \D. Richter, B. Farago, J. S. Huang, L. J. Fetters,
   B. Ewen *Macromolecules*, 22, 468-472 (1989)

Authorship and Verification
----------------------------

* **Author:** Kieran Campbell **Date:** July 24, 2012
* **Last Modified by:** Oliver Hammond **Date:** Nov 3, 2026
* **Last Reviewed by:** Ziang Li and Richard Heenan **Date:** May 17, 2017
"""

import numpy as np
from numpy import inf

name = "star_polymer"
title = "Star polymer model with Gaussian statistics"
description = """
        Benoit 'Star polymer with Gaussian statistics'
        with
        P(q) = 2/{fv^2} * (v - (1-exp(-v)) + {f-1}/2 * (1-exp(-v))^2)
        where
        - v = u^2f/(3f-2)
        - u = <R_g^2>q^2, where <R_g^2> is the ensemble average radius of
        gyration squared of the entire polymer
        - f is the number of arms on the star
        - the radius of gyration of an arm is given b
        Rg_arm^2 = R_g^2 * f/(3f-2)
        """
category = "shape-independent"
# pylint: disable=bad-whitespace, line-too-long
#             ["name", "units", default, [lower, upper], "type","description"],
parameters = [["rg_squared", "Ang^2", 100.0, [0.0, inf], "", "Ensemble radius of gyration SQUARED of the full polymer"],
              ["arms",    "",      3,   [1.0, 6.0], "", "Number of arms in the model (integer)"],
             ]
# pylint: enable=bad-whitespace, line-too-long

source = ["star_polymer.c"]

def random():
    """Return a random parameter set for the model."""
    pars = dict(
        #background=0,
        scale=10**np.random.uniform(1, 4),
        rg_squared=10**np.random.uniform(1, 8),
        arms=np.random.uniform(1, 6),
    )
    return pars

tests = [[{'rg_squared': 2.0,
           'arms':    3.3, # should equal the value for arms=3 in the next test
          }, 0.5, 0.8518871750393033],

         [{'rg_squared': 2.0,
           'arms':    3.0,
          }, 0.5, 0.8518871750393033],

         [{'rg_squared':    1.0,
           'arms':       2.0,
           'background': 1.8,
          }, 1.0, 2.53575888234],
        ]
# 2016-03-23 RKH edited docs, would this better use rg not rg^2 ? Numerical noise at extremely small q.rg
# 2025-01-17 PAK Fixed numerical noise. Use nearest integer for number of arms.
