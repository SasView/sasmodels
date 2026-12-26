"""
Wrap sasmodels for direct use by bumps.

:class:`Model` is a wrapper for the sasmodels kernel which defines a
bumps *Parameter* box for each kernel parameter.  *Model* accepts keyword
arguments to set the initial value for each parameter.

:class:`Experiment` combines the *Model* function with a data file loaded by
the sasview data loader.  *Experiment* takes a *cutoff* parameter controlling
how far the polydispersity integral extends.

"""

# Note: exporting BumpsParameter so that the sphinx doc builder can pick it up.
__all__ = ["Model", "Experiment", "BumpsParameter"]

import numpy as np  # type: ignore

try:
    # Optional import. This allows the doc builder and tests to run even
    # when bumps is not on the path.
    from bumps.parameter import Parameter as BumpsParameter  # type: ignore
    from bumps.parameter import Reference
except ImportError:
    class BumpsParameter:
        """See parameter.Parameter in the bumps documentation."""
    class Reference:
        """See parameter.Reference in the bumps documentation."""

from .data import plot_theory
from .direct_model import DataMixin

# pylint: disable=unused-import
try:
    from typing import Any, Optional, Union

    from .data import Data1D, Data2D
    from .kernel import KernelModel
    from .modelinfo import ModelInfo
    from .resolution import Resolution
    Data = Union[Data1D, Data2D]
except ImportError:
    pass
# pylint: enable=unused-import

try:
    # Optional import. This allows the doc builder and tests to run even
    # when bumps is not on the path.
    from bumps.parameter import Parameter as BumpsParameter  # type: ignore
    from bumps.parameter import Reference
except ImportError:
    class BumpsParameter:
        """See parameter.Parameter in the bumps documentation."""
    class Reference:
        """See parameter.Reference in the bumps documentation."""


def create_parameters(model_info, **kwargs):
    # type: (ModelInfo, Union[float, str, BumpsParameter]) -> tuple[dict[str, BumpsParameter], dict[str, str]]
    """
    Generate Bumps parameters from the model info.

    *model_info* is returned from :func:`.generate.model_info` on the
    model definition module.

    Any additional *key=value* pairs are initial values for the parameters
    to the models.  Uninitialized parameters will use the model default
    value.  The value can be a float, a bumps parameter, or in the case
    of the distribution type parameter, a string.

    Returns a dictionary of *{name: BumpsParameter}* containing the bumps
    parameters for each model parameter, and a dictionary of
    *{name: str}* containing the polydispersity distribution types.
    """
    def addpar(name: str, default: float, limits: tuple[float]) -> None:
        value = kwargs.pop(name, default)
        pars[name] = BumpsParameter.default(value, name=name, limits=limits)

    pars: dict[str, BumpsParameter] = {}
    pd_types: dict[str, str] = {}
    for p in model_info.parameters.call_parameters:
        # To check the limits on parameters in sasmodels, the following
        # regex captures most (all?) parameter definition lines:
        #    grep "^\(parameters *= *\[\)\? *\[['\"]" sasmodels/models/*.py
        # Skip those which have inf, 360 or 180 in the definition:
        #    ... | grep -v inf | grep -v 360 | grep -v 180
        # Looking at the remaining values they all represent hard limits on
        # the model parameter that should not be exceeded by the fitter.

        # Bumps respects hard limits, so make sure they are big enough. We probably don't
        # need to do this since the values in the models should be set right.
        #   angular = (p.type == "orientation") or (p.type == "magnetic" and p.units == "degrees")
        #   limits = p.limits if not angular else (-180, 180) if "theta" in p.name else (-360, 360)
        addpar(p.name, p.default, p.limits)
        if p.polydisperse:
            addpar(f"{p.name}_pd", 0., limits=(0.0, np.inf))
            addpar(f"{p.name}_pd_n", 35, limits=(0, 1000))
            addpar(f"{p.name}_pd_nsigma", 3., limits=(0.0, 10.0))
            name = p.name + '_pd_type'
            # If angular we should be defaulting to a cyclic gaussian, but this is not
            # yet in sasmodels. There is an implementation in the example/weights directory.
            # When we do add it be sure to update orientation.rst describing how to use it.
            pd_types[name] = str(kwargs.pop(name, 'gaussian'))

    if kwargs:  # args not corresponding to parameters
        raise TypeError("unexpected parameters: %s"
                        % (", ".join(sorted(kwargs.keys()))))

    return pars, pd_types

class Model:
    """
    Bumps wrapper for a SAS model.

    *model* is a runnable module as returned from :func:`.core.load_model`.

    *cutoff* is the polydispersity weight cutoff.

    Any additional *key=value* pairs are model dependent parameters.
    """
    def __init__(self, model, **kwargs):
        # type: (KernelModel, **dict[str, Union[float, BumpsParameter]]) -> None
        self.sasmodel = model
        pars, pd_types = create_parameters(model.info, **kwargs)
        for k, v in pars.items():
            setattr(self, k, v)
        for k, v in pd_types.items():
            setattr(self, k, v)
        self._parameter_names = list(pars.keys())
        self._pd_type_names = list(pd_types.keys())

    def parameters(self):
        # type: () -> dict[str, BumpsParameter]
        """
        Return a dictionary of parameters objects for the parameters,
        excluding polydispersity distribution type.
        """
        return dict((k, getattr(self, k)) for k in self._parameter_names)

    def state(self):
        # type: () -> dict[str, Union[BumpsParameter, str]]
        """
        Return a dictionary of current values for all the parameters,
        including polydispersity distribution type.
        """
        pars = dict((k, getattr(self, k).value) for k in self._parameter_names)
        pars.update((k, getattr(self, k)) for k in self._pd_type_names)
        return pars

class Experiment(DataMixin):
    r"""
    Bumps wrapper for a SAS experiment.

    *data* is a :class:`.data.Data1D`, :class:`.data.Data2D` or
    :class:`.data.SesansData` object.  Use :func:`.data.empty_data1D` or
    :func:`.data.empty_data2D` to define $q, \Delta q$ calculation
    points for displaying the SANS curve when there is no measured data.

    *model* is a :class:`Model` object.

    *cutoff* is the integration cutoff, which avoids computing the
    the SAS model where the polydispersity weight is low. The default of 0
    uses every point in the polydispersity mesh.

    The resulting model can be used directly in a Bumps FitProblem call.
    """
    _cache = None # type: dict[str, np.ndarray]
    def __init__(self, data, model, cutoff=0., name=None, extra_pars=None):
        # type: (Data, Model, float, Optional[str], Optional[dict[str, BumpsParameter]]) -> None
        # Allow resolution function to define fittable parameters.  We do this
        # by creating reference parameters within the resolution object rather
        # than modifying the object itself to use bumps parameters.  We need
        # to reset the parameters each time the object has changed.  These
        # additional parameters need to be returned from the fitting engine.
        # To make them available to the user, they are added as top-level
        # attributes to the experiment object.  The only change to the
        # resolution function is that it needs an optional 'fittable' attribute
        # which maps the internal name to the user visible name for the
        # for the parameter.
        self._resolution = None
        self._resolution_pars = {}
        # remember inputs so we can inspect from outside
        self.name = data.filename if name is None else name
        self.model = model
        self.cutoff = cutoff
        self._interpret_data(data, model.sasmodel)
        self._cache = {}
        # CRUFT: no longer need extra parameters
        # Multiple scattering probability is now retrieved directly from the
        # multiple scattering resolution function.
        self.extra_pars = extra_pars

    def update(self):
        # type: () -> None
        """
        Call when model parameters have changed and theory needs to be
        recalculated.
        """
        self._cache.clear()

    def numpoints(self):
        # type: () -> float
        """
        Return the number of data points
        """
        return len(self.Iq)

    @property
    def resolution(self):
        # type: () -> Union[None, Resolution]
        """
        :class:`.resolution.Resolution` applied to the data, if any.
        """
        return self._resolution

    @resolution.setter
    def resolution(self, value):
        # type: (Resolution) -> None
        """
        :class:`.resolution.Resolution` applied to the data, if any.
        """
        self._resolution = value

        # Remove old resolution fitting parameters from experiment
        for name in self._resolution_pars:
            delattr(self, name)

        # Create new resolution fitting parameters
        res_pars = getattr(self._resolution, 'fittable', {})
        self._resolution_pars = {
            name: Reference(self._resolution, refname, name=name)
            for refname, name in res_pars.items()
        }

        # Add new resolution fitting parameters as experiment attributes
        for name, ref in self._resolution_pars.items():
            setattr(self, name, ref)

    def parameters(self):
        # type: () -> dict[str, BumpsParameter]
        """
        Return a dictionary of parameters
        """
        # TODO: tie the background and scale to the data rather than the model
        pars = self.model.parameters()
        if self.extra_pars is not None:
            pars.update(self.extra_pars)
        pars.update(self._resolution_pars)
        return pars

    def theory(self):
        # type: () -> np.ndarray
        """
        Return the theory corresponding to the model parameters.

        This method uses lazy evaluation, and requires model.update() to be
        called when the parameters have changed.
        """
        if 'theory' not in self._cache:
            pars = self.model.state()
            self._cache['theory'] = self._calc_theory(pars, cutoff=self.cutoff)
        return self._cache['theory']

    def residuals(self):
        # type: () -> np.ndarray
        """
        Return theory minus data normalized by uncertainty.
        """
        # if np.any(self.err ==0): print("zeros in err")
        # from bumps.fitproblem import fitness_show_parameters
        # if any(np.isnan(self.theory())): (print("nan in theory for:"),fitness_show_parameters(self))
        return (self.theory() - self.Iq) / self.dIq

    def nllf(self):
        # type: () -> float
        """
        Return the negative log likelihood of seeing data given the model
        parameters, up to a normalizing constant which depends on the data
        uncertainty.
        """
        delta = self.residuals()
        #if np.any(np.isnan(R)): print("NaN in residuals")
        return 0.5 * np.sum(delta**2)

    #def __call__(self):
    #    return 2 * self.nllf() / self.dof

    def _plot(self, view=None, backend='matplotlib'):
        # type: (str) -> None
        """
        Plot the data and residuals.
        """
        data, theory, resid = self._data, self.theory(), self.residuals()
        # TODO: hack to display oriented usans 2-D pattern
        #Iq_calc = self.Iq_calc if isinstance(self.Iq_calc, tuple) else None
        label = f"I(q) {self.model.sasmodel.info.name}"
        Iq_calc = self.Iq_calc
        fig = plot_theory(data, theory, resid, view, Iq_calc=Iq_calc, label=label, backend=backend)
        return fig

    def plot(self, view=None):
        return self._plot(view=view, backend='matplotlib')

    def plotly(self, view=None):
        return self._plot(view=view, backend='plotly')

    def simulate_data(self, noise=None):
        # type: (float) -> None
        """
        Generate simulated data. *noise* is the fractional uncertainty in percent.
        """
        Iq = self.theory()
        self._set_data(Iq, noise)

    def save(self, basename):
        # type: (str) -> None
        """
        Save the model parameters and data into a file.

        Not Implemented except for sesans fits.
        """
        if self.data_type == "sesans":
            np.savetxt(basename+".dat", np.array([self._data.x, self.theory()]).T)

    def __getstate__(self):
        # type: () -> dict[str, Any]
        # Can't pickle gpu functions, so instead make them lazy
        state = self.__dict__.copy()
        state['_kernel'] = None
        return state

    def __setstate__(self, state):
        # type: (dict[str, Any]) -> None
        # pylint: disable=attribute-defined-outside-init
        self.__dict__ = state
