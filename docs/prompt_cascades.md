# Prompt decays with a fixed pair mass

Use `siren.channels.on_shell_cascade` for a single decay vertex with three
ordered final particles. The first particle is the spectator. The other two
have equal masses and form a pair with a fixed invariant mass. The pair
decays at the parent vertex. Only the three final particles can enter later
vertices according to the vertex's `expand` declaration. A propagating
intermediate with a lifetime needs its own vertex.

```python
proposal = siren.channels.on_shell_cascade(
    target, pair_mass, spectator="Gamma", pair=("N4", "N5"),
    kappa=0.5, orientation_weights=(0.2, 0.4, 0.4),
)
vertex = siren.Vertex("Pi0", decay, distributions=source,
                      kinematics=proposal, expand=())
```

The model declares `siren.Measure.OnShellCascade(pair_mass)` for this
signature. Its differential width is per unit solid angle of the pair in
the parent frame and per unit solid angle of a daughter in the pair frame.
The pair mass is in GeV. A continuous three-body density has an additional
invariant-mass differential and requires a different physical model.

The internal proposal is proportional to `1 + kappa * cos(theta)**2` for
`kappa >= -1`. The orientation weights select isotropic sampling, a
rest-frame target envelope, and uniform target-volume sampling, respectively.
A positive isotropic weight provides angular coverage outside the target.
The density sums both daughter choices with their configured probabilities.
The physical width, branching fraction and angular dependence are supplied
by the model. A two-body vertex can also use the envelope independently via
`siren.channels.rest_frame_envelope(daughter, target)` in a mixture.

At `kappa = -1` the internal density vanishes at the angular endpoints. For
a physical density that stays positive there, the importance-weight variance
diverges. Choose `kappa > -1` in that case, or mix in a cascade with
`kappa = 0` and positive weight. The recorded target-daughter index and
proposal kappa are sampling diagnostics. Density evaluation uses the event
momenta, the declared measure and the proposal configuration.

The fixed surface must be resolvable from the stored double-precision
momenta. Generation rejects a pair mass below the worst-case rounding
allowance for its parent energy and mass before drawing the decay angles.
