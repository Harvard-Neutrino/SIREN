"""Rules that state which daughters of a Vertex continue.

    Vertex(..., expand=[siren.expand.child("N4")])
    Vertex(..., expand=[siren.expand.depth_below(2)])

``child(name)`` continues the daughters of that particle type.
``depth_below(n)`` continues every daughter while the depth of the parent is
below ``n``; the primary interaction has depth 0. A daughter continues if one
rule of its parent matches it and, where the Vertex has ``continue_if``, that
function returns True for it.

``compile_expansion`` turns the rules of all Vertices into the stopping
condition of the injector: called as ``(tree, parent, i)``, it returns True if
daughter ``i`` of ``parent`` ends. Without ``continue_if`` functions the result
is a ``siren.injection.SecondaryExpansion``, which an injector file can hold.
With them it is a Python object, which only pickle can store.

The functions here read a ``VertexSpec`` for each Vertex, the primary first.
``Vertex.as_vertex_spec`` builds it.
"""

from collections import namedtuple
import math

from . import particles as _particles

__all__ = [
    "child",
    "depth_below",
    "compile_expansion",
    "VertexSpec",
]


_VertexSpecBase = namedtuple(
    "VertexSpec", ["particle", "expand", "continue_if", "secondary_types",
                   "secondary_signatures"]
)
_VertexSpecBase.__new__.__defaults__ = (None, None)


class VertexSpec(_VertexSpecBase):
    """What the expansion needs to know about one Vertex.

    particle: the particle type of the Vertex.
    expand: its rules, made by child() and depth_below().
    continue_if: None, or a function (tree, parent, i) -> bool that returns
        False to end daughter i in one event.
    secondary_types: the daughter types of all its signatures (optional).
    secondary_signatures: the daughter types of each signature, in order
        (optional). The last two are used only to check the rules.
    """


class _ChildRule:
    """Continue the daughters of one particle type, at one position if `index` is given."""

    __slots__ = ("name", "index")

    def __init__(self, name, index=None):
        self.name = name
        self.index = index

    def _matches(self, ptype, i):
        if self.index is not None and i != self.index:
            return False
        return ptype == _particles.resolve(self.name)

    def __repr__(self):
        if self.index is None:
            return f"child({self.name!r})"
        return f"child({self.name!r}, index={self.index!r})"


class _DepthBelowRule:
    """Continue every daughter while the depth of the parent is below n."""

    __slots__ = ("n",)

    def __init__(self, n):
        self.n = n

    def _matches_depth(self, depth):
        return depth < self.n

    def __repr__(self):
        return f"depth_below({self.n!r})"


def child(name, index=None):
    """Continue the daughters of particle type `name` (a name or a ParticleType).

    With `index`, only the daughter at that position in the signature of the
    parent continues.
    """
    return _ChildRule(name, index=index)


def depth_below(n):
    """Continue every daughter while the depth of the parent is below `n`.

    The primary interaction has depth 0.
    """
    return _DepthBelowRule(n)


def _index_vertices_by_particle(vertices):
    """The Vertex of each particle type, and the primary if a secondary has its type.

    Returns (by_particle, primary). `primary` is None unless a secondary
    Vertex has the particle type of the primary; then the primary keeps its
    own rules, which hold at depth 0 only.
    """
    by_particle = {}
    for vertex in vertices[1:]:
        ptype = _particles.resolve(vertex.particle)
        if ptype in by_particle:
            from .errors import ConfigurationError
            raise ConfigurationError("Duplicate secondary vertex for {!r}".format(ptype))
        by_particle[ptype] = vertex
    primary = None
    if vertices:
        ptype = _particles.resolve(vertices[0].particle)
        if ptype in by_particle:
            primary = vertices[0]
        else:
            by_particle[ptype] = vertices[0]
    return by_particle, primary


def _rule_permits(rule, ptype, i, depth):
    if isinstance(rule, _ChildRule):
        return rule._matches(ptype, i)
    if isinstance(rule, _DepthBelowRule):
        return rule._matches_depth(depth)
    return False


def compile_expansion(vertices):
    """The stopping condition of the injector for the rules of `vertices`.

    `vertices` are VertexSpec records, the primary first. The result is called
    as (tree, parent, i) and returns True if daughter i of parent ends. It can
    be given to the Injector as stopping_condition.
    """
    vertices = list(vertices)
    from .errors import ConfigurationError
    for vertex in vertices:
        if any(not isinstance(rule, (_ChildRule, _DepthBelowRule)) for rule in vertex.expand):
            raise ConfigurationError("expand entries must be child() or depth_below() rules")
        if vertex.continue_if is not None and not callable(vertex.continue_if):
            raise ConfigurationError("continue_if must be callable or None")
    by_particle, primary = _index_vertices_by_particle(vertices)

    if any(vertex.continue_if is not None for vertex in vertices):
        return _ExpansionCallback(by_particle, primary)
    from . import injection
    rules = _archivable_rules(by_particle)
    if primary is None:
        return injection.SecondaryExpansion(rules)
    return injection.SecondaryExpansion(
        rules, _archivable_rules({_particles.resolve(primary.particle): primary}))


def _archivable_rules(by_particle):
    """The rules of each Vertex as siren.injection.SecondaryExpansion.Rule objects."""
    from . import injection
    Rule = injection.SecondaryExpansion.Rule
    rules = []
    for parent, vertex in by_particle.items():
        for rule in vertex.expand:
            if isinstance(rule, _ChildRule):
                index = -1 if rule.index is None else rule.index
                if rule.index is not None and (not 0 <= index < 2**63 or index != int(index)):
                    continue  # no daughter position matches this rule
                rules.append(Rule(parent, child=_particles.resolve(rule.name),
                                  child_index=int(index)))
            else:
                n = rule.n
                if not n > 0:  # also NaN: no depth is below it
                    continue
                rules.append(Rule(parent, any_child=True,
                                  max_parent_depth=-1 if n >= 2**63 else math.ceil(n)))
    return rules


class _ExpansionCallback:
    """The stopping condition when a Vertex has continue_if.

    It can be pickled if the continue_if functions can.
    """
    def __init__(self, by_particle, primary):
        self.by_particle = by_particle
        self.primary = primary

    def __call__(self, tree, parent, i):
        primary_type = parent.record.signature.primary_type
        depth = parent.depth(tree)
        vertex = (self.primary if self.primary is not None and depth == 0
                  else self.by_particle.get(primary_type))
        if vertex is None or _particles.resolve(vertex.particle) != primary_type:
            return True

        secondary_types = parent.record.signature.secondary_types
        ptype = secondary_types[i]

        matched = any(
            _rule_permits(rule, ptype, i, depth) for rule in vertex.expand
        )
        if not matched:
            return True

        if vertex.continue_if is not None:
            if not vertex.continue_if(tree, parent, i):
                return True

        return False
