"""The error classes of SIREN in one module.

The first group are the exceptions of the C++ library, which
``siren.utilities`` exports. The second group are raised by the Python code.
Each exception derives from ``RuntimeError``. InjectionShortfallWarning and
UnstatedUnitWarning are warnings.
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
    """The sampler of a model does not follow its differential cross section or width.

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


class InjectionShortfall(RuntimeError):
    """A plan of events reached its limit of attempts with fewer events.

    Raised by ``generate(on_shortfall="raise")``. ``report`` is the
    InjectionReport of the run. The run is complete and its weights divide by
    the attempts made.
    """

    def __init__(self, message, report=None):
        super().__init__(message)
        self.report = report


class InjectionShortfallWarning(UserWarning):
    """The warning of ``generate(on_shortfall="warn")``, with the same ``report``."""

    def __init__(self, message, report=None):
        super().__init__(message)
        self.report = report


class UnstatedUnitWarning(UserWarning):
    """An injector or a weighter uses a value that states no unit.

    The value is a density, a normalization, a cross section or a decay
    width. SIREN takes it as given, in its own units. State the unit with
    ``NormalizationConstant(value, unit="m^-2")``, with ``normalization_unit``
    on a tabulated flux, or as a class attribute of a class written in
    Python: ``density_unit`` on a distribution, ``cross_section_unit`` and
    ``differential_cross_section_unit`` on a cross section, ``width_unit``
    and ``differential_width_unit`` on a decay.
    """

    # The part of the message that the injector and the weighter share.
    explanation = (
        "SIREN takes each such value as given, in its own units: m, GeV and sr "
        "for a density, cm^2 for a cross section, GeV for a decay width, and "
        "cm^2 or GeV per unit of the measure for a differential cross section "
        "or width. "
        "State a unit with NormalizationConstant(value, unit=\"m^-2\"), with "
        "normalization_unit on a tabulated flux, or as a class attribute of a "
        "class written in Python: density_unit = \"GeV^-1\", "
        "cross_section_unit = \"cm^2\", "
        "differential_cross_section_unit = \"cm^2 sr^-1\", "
        "width_unit = \"GeV\" or differential_width_unit = \"GeV sr^-1\".")
