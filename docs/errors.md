# Generation and weighting errors

Error messages end with a tag such as `[siren-docs: errors#configuration]`
that names a section below. Examples are in
[Final-state proposals](final_state_proposals.md).

## Which exception a wrong argument raises

The Python classes of SIREN follow one rule.

- `TypeError`: an argument has the wrong type, or the call does not allow
  the combination of arguments that was given. For example,
  `Injector(attempts=10, events=10)`.
- `ValueError`: one argument has a value outside its range. For example,
  `Injector(attempts=0)`, or a mixture whose coefficients do not sum to 1.
- `ConfigurationError`: each object is valid, but the objects do not fit
  together. For example, a model for another particle in a Vertex, or a
  secondary Vertex that no rule reaches.

<a id="configuration"></a>
## Configuration errors

`ConfigurationError` or `AddProcessFailure` means a process cannot be used as
configured. Examples:

- it has no vertex distribution;
- its primary and secondary processes do not match;
- it asks for a material interaction at zero momentum;
- its decay widths are not consistent;
- its list of generated or skipped signatures cannot be used with its models.

Correct the configuration before generating more events.

A stated unit that SIREN does not work in also raises `ConfigurationError`.
SIREN works in meters, GeV and steradians and does not convert values.
`NormalizationConstant(4e-3, unit="cm^-2")` is refused, and the message gives
the unit to use and the factor. Convert the value and state the unit in m.
A cross section is taken in cm^2 and a decay width in GeV: a model that
states `cross_section_unit = "m^2"` or `width_unit = "MeV"` is refused in the
same way. The unit of a differential cross section or width is that unit per
unit of the measure. `differential_cross_section_unit = "cm^2 MeV^-2"` is refused for the
measure `Q2`, which needs `"cm^2 GeV^-2"`.

A value without a stated unit is accepted. The injector and the weighter then
each give one `UnstatedUnitWarning` that names the value. See
[Units of the resulting weights](configuration.md#units-of-the-resulting-weights).

<a id="measure-compat"></a>
## Measure compatibility errors

`MeasureCompatibilityError` means two densities have no supported common
measure. Declare the measure each model's density is actually differential in
and use a compatible proposal. Changing the declared label does not convert a
density.

<a id="weight-calc"></a>
## Weight calculation errors

`WeightCalculationError` is raised in four cases: no injector with attempts
could have produced the event; a probability is negative or not finite; the
event is the empty tree of a failed attempt; or the weight overflows. A zero physical density
is valid and gives weight zero. So is a weight below the smallest double, from a
survival from the creation point or from a product of positive finite factors.
`EventWeightWithBreakdown` marks such an event in the `flags` of the vertex,
and reports an unusable total as NaN.

<a id="injection-failure"></a>
## Injection failures

`InjectionFailure` marks one failed sampling attempt, such as a kinematically
closed final state or a ray that misses a required volume. Inspect the
injector's failure ledger, and keep the attempt in the normalization.

<a id="generate"></a>
## Errors of `Injector.generate`

`GenerationFailure` is raised by `generate(on_failure="raise")` at a failed
attempt that is not a miss of the geometry. `InjectionShortfall` is raised by
`generate(on_shortfall="raise")` when an `events=N` run reaches its limit of
attempts with fewer than N events; `on_shortfall="warn"` gives the warning
`InjectionShortfallWarning` instead. Each carries the `InjectionReport` of the
run as `report`. Neither changes the weights: the failed attempts stay in the
number that divides them.

A miss of the geometry is ordinary at any depth, and `on_failure="raise"`
passes it. A secondary whose path holds no target is such a miss. The report
lists it as `NoTargetsOnPath` at depth 1 for the "daughter of" its parent.

A run that ends with too few events is complete, and its weights divide by
the attempts made. Three details follow:

- Only the call of `generate` that completes the run reports the shortfall.
- With `on_shortfall="raise"`, `list(injector.generate(...))` loses the trees
  made before the exception. A `for` loop keeps them.
- `generate_event()` reports no shortfall. `injector.progress` shows it.
