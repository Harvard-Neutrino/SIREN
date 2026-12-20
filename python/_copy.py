"""Copy Python wrapper state without invoking archive guards."""

from copy import deepcopy
from types import MemberDescriptorType


def slot_values(obj):
    """(class, name, descriptor, value) of each slot of obj that holds a value."""
    cls = type(obj)
    for base in cls.__mro__:
        for name, member in vars(base).items():
            if isinstance(member, MemberDescriptorType):
                try:
                    yield base, name, member, member.__get__(obj, cls)
                except AttributeError:
                    continue


def copy_state(source, memo=None):
    """A new object of the class of source with its attributes and slots;
    deep copies of them when memo, the memo of copy.deepcopy, is given."""
    result = object.__new__(type(source))
    if memo is not None:
        memo[id(source)] = result
        result.__dict__ = deepcopy(source.__dict__, memo)
    else:
        result.__dict__ = source.__dict__.copy()
    for _, _, member, value in slot_values(source):
        member.__set__(result, value if memo is None else deepcopy(value, memo))
    return result
