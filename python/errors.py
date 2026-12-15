"""The error classes of SIREN in one module.

The first group are the exceptions of the C++ library, which
``siren.utilities`` exports. The second group are raised by the Python code.
All of them derive from ``RuntimeError``.
"""

from . import utilities as _utilities

# ---- Exceptions of the C++ library ----
ConfigurationError = _utilities.ConfigurationError
MeasureCompatibilityError = _utilities.MeasureCompatibilityError
WeightCalculationError = _utilities.WeightCalculationError
AddProcessFailure = _utilities.AddProcessFailure
SecondaryProcessFailure = _utilities.SecondaryProcessFailure
InjectionFailure = _utilities.InjectionFailure
PythonImplementationError = _utilities.PythonImplementationError


# ---- Errors raised by the Python code ----
class ClosureError(RuntimeError):
    """The sampler of a model does not follow its differential rate.

    Raised by ``check_closure(...).raise_if_failed()``.
    """


class NotSerializableError(RuntimeError):
    """An injector or weighter holds something that a file cannot store.

    Models and distributions written in Python and Python functions cannot be
    stored. ``offenders`` lists what was found.
    """

    def __init__(self, message, offenders=None):
        super().__init__(message)
        self.offenders = list(offenders) if offenders is not None else []


class GenerationFailure(RuntimeError):
    """An attempt failed for a reason other than missing the geometry.

    Raised by ``generate(on_failure="raise")``. ``report`` is the
    InjectionReport at that point.
    """

    def __init__(self, message, report=None):
        super().__init__(message)
        self.report = report


class InjectionShortfall(RuntimeError, UserWarning):
    """Generation produced fewer successes than requested.

    Both an exception and a warning: ``on_shortfall='raise'`` raises it,
    ``'warn'`` passes the instance to ``warnings.warn``. Carries the
    ``InjectionReport`` describing where attempts were lost. Raised when the
    attempt budget is exhausted or efficiency falls below ``min_efficiency``
    before the requested count is reached.
    """

    def __init__(self, message, report=None):
        super().__init__(message)
        self.report = report
