"""Rules that state which daughters of a Vertex continue.

    Vertex(..., expand=[siren.expand.child("N4")])
    Vertex(..., expand=[siren.expand.depth_below(2)])

``child(name)`` continues the daughters of that particle type.
``depth_below(n)`` continues every daughter while the depth of the parent is
below ``n``; the primary interaction has depth 0. A daughter continues if one
rule of its parent matches it. ``expand=[]`` continues no daughter.

An Injector takes ``expand`` rules or a ``stopping_condition(tree, parent, i)``
function, not both.

The Injector describes each Vertex by a ``VertexSpec``, the primary first.
``check_expansion`` refuses rules that cannot work. ``compile_expansion`` turns
the rules into the stopping condition of the injector, a
``siren.injection.SecondaryExpansion``, which an injector file can hold.
"""

from collections import namedtuple
import operator

from . import particles as _particles
from .errors import ConfigurationError

__all__ = [
    "child",
    "depth_below",
    "check_expansion",
    "compile_expansion",
    "VertexSpec",
]


# What the expansion needs to know about one Vertex.
#   particle: the ParticleType of the Vertex.
#   expand: its rules, made by child() and depth_below().
#   secondary_signatures: the daughter types of each signature that the Vertex
#       generates, in the order of the signature.
#   expand_given: False if the user gave no `expand` and the rules are the default.
VertexSpec = namedtuple(
    "VertexSpec", ["particle", "expand", "secondary_signatures", "expand_given"],
    defaults=[True])


class _ChildRule:
    """Continue the daughters of one particle type, at one position if `index` is given."""

    __slots__ = ("name", "index")

    def __init__(self, name, index=None):
        if index is not None:
            index = operator.index(index)
            if index < 0:
                raise ValueError("child(): index must not be negative, got {}".format(index))
        self.name = name
        self.index = index

    def matches(self, ptype, i, depth):
        """Return True if this rule continues daughter `i` of type `ptype`."""
        return (self.index is None or i == self.index) and ptype == _particles.resolve(self.name)

    def __repr__(self):
        if self.index is None:
            return f"child({self.name!r})"
        return f"child({self.name!r}, index={self.index!r})"


class _DepthBelowRule:
    """Continue every daughter while the depth of the parent is below n."""

    __slots__ = ("n",)

    def __init__(self, n):
        n = operator.index(n)
        if n < 0:
            raise ValueError("depth_below(): the depth must not be negative, got {}".format(n))
        self.n = n

    def matches(self, ptype, i, depth):
        """Return True if the parent, at `depth`, is above the limit of this rule."""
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

    The primary interaction has depth 0, so `n` is a whole number and
    ``depth_below(0)`` continues nothing.
    """
    return _DepthBelowRule(n)


def check_expansion(vertices):
    """Raise ConfigurationError for expand rules that cannot work.

    `vertices` are VertexSpec records, the primary first. A Vertex without
    `expand` arrives here with one child() rule per daughter that has a Vertex.
    """
    # The position in `vertices` of the secondary Vertex of each particle type.
    secondary = {}
    for position, vertex in enumerate(vertices[1:], 1):
        if vertex.particle in secondary:
            raise ConfigurationError("Duplicate secondary vertex for {!r}".format(vertex.particle))
        secondary[vertex.particle] = position

    # 1. A child() rule names a daughter of its Vertex that has a Vertex of
    # its own. A depth_below() rule needs at least one secondary Vertex.
    for vertex in vertices:
        daughters = {ptype for signature in vertex.secondary_signatures for ptype in signature}
        for rule in vertex.expand:
            if isinstance(rule, _DepthBelowRule):
                if rule.n > 0 and not secondary:
                    raise ConfigurationError("Expansion requires a registered secondary Vertex")
            elif isinstance(rule, _ChildRule):
                if _particles.resolve(rule.name) not in daughters:
                    raise ConfigurationError(
                        "Vertex {!r} does not produce the declared daughter {!r}".format(
                            vertex.particle, rule.name))
                if _particles.resolve(rule.name) not in secondary:
                    raise ConfigurationError(
                        "Vertex {!r} names child {!r}, but no secondary Vertex is registered".format(
                            vertex.particle, rule.name))
            else:
                raise TypeError("expand entries must be child() or depth_below() rules")

    def continued(vertex, depth, rules):
        """Return the daughter types of `vertex` that one of `rules` continues at `depth`."""
        return {ptype for signature in vertex.secondary_signatures
                for i, ptype in enumerate(signature)
                if any(rule.matches(ptype, i, depth) for rule in rules)}

    # 2. The rules lead from the primary to every secondary Vertex. Each
    # Vertex is visited at the smallest depth at which it can occur.
    reached = {0}
    pending = [(0, 0)]
    for position, depth in pending:
        vertex = vertices[position]
        for ptype in continued(vertex, depth, vertex.expand):
            if ptype in secondary and secondary[ptype] not in reached:
                reached.add(secondary[ptype])
                pending.append((secondary[ptype], depth + 1))
    for position, vertex in enumerate(vertices):
        if position not in reached:
            raise ConfigurationError(
                "Vertex {!r} is unreachable from the primary expand rules".format(vertex.particle))

    # 3. No chain of child() rules returns to a secondary Vertex without
    # `expand`. If every Vertex of the chain names its daughter, the user has
    # chosen the chain, as for a D meson that loses energy until it decays.
    children = {
        vertex.particle: continued(
            vertex, 0, [rule for rule in vertex.expand if isinstance(rule, _ChildRule)])
        for vertex in vertices[1:]}
    for vertex in vertices[1:]:
        if vertex.expand_given:
            continue
        start = vertex.particle
        pending = list(children[start])
        seen = set()
        while pending:
            ptype = pending.pop()
            if ptype == start:
                raise ConfigurationError(
                    "The secondary Vertex for {0!r} has no expand, and its daughters lead "
                    "to {0!r} again, possibly without end. Set expand on this Vertex: "
                    "[siren.expand.child(name)] to follow the daughter `name` each time, "
                    "[siren.expand.depth_below(n)] to stop at a depth, or [] to stop "
                    "here.".format(str(start)))
            if ptype not in seen:
                seen.add(ptype)
                pending.extend(children.get(ptype, ()))


def compile_expansion(vertices):
    """Return the stopping condition of the injector for the rules of `vertices`.

    `vertices` are VertexSpec records, the primary first, which
    check_expansion has accepted. The result is called as (tree, parent, i)
    and returns True if daughter i of parent ends.
    """
    from . import injection
    Rule = injection.SecondaryExpansion.Rule

    def rules_of(vertex):
        rules = []
        for rule in vertex.expand:
            if isinstance(rule, _ChildRule):
                rules.append(Rule(vertex.particle, child=_particles.resolve(rule.name),
                                  child_index=-1 if rule.index is None else rule.index))
            elif rule.n > 0:
                rules.append(Rule(vertex.particle, any_child=True, max_parent_depth=rule.n))
        return rules

    primary, secondaries = vertices[0], vertices[1:]
    secondary_rules = [rule for vertex in secondaries for rule in rules_of(vertex)]
    # A secondary Vertex of the primary's type serves that type below the
    # primary interaction. The rules of the primary then hold at depth 0 only.
    if any(vertex.particle == primary.particle for vertex in secondaries):
        return injection.SecondaryExpansion(secondary_rules, rules_of(primary))
    return injection.SecondaryExpansion(secondary_rules + rules_of(primary))
