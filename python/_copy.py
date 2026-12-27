"""A copy of a Python object that does not go through its pickle."""


def copy_state(source):
    """Return a new object of the class of `source` that shares its attributes."""
    result = object.__new__(type(source))
    result.__dict__ = source.__dict__.copy()
    return result
