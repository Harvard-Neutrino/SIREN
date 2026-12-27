"""siren.save and siren.load: write and read SIREN objects as a file.

    siren.save("run.siren", {"injector": injector, "weighter": weighter})
    objects = siren.load("run.siren")

The file has three parts:

    SIREN-SAVE 1                 the first line, fixed
    {"format_version": 1, ...}   the header, one line of JSON text
    <pickle of the object>

The header records the class of the saved object, the run of each injector
(also those inside a Weighter), and the versions of SIREN, Python and NumPy.
It ends with the length and the SHA-256 of the pickle, which siren.load checks
before it unpickles. `head -2 file` shows the header, and
siren.load(path, header_only=True) returns it without reading the object.

Loading the object unpickles it, which can run any code that the file names.
Load only files that you or a trusted colleague wrote. The first line and the
header are checked before anything is unpickled.
"""

import hashlib
import importlib.metadata
import json
import os
import pickle
import platform
import tempfile
import warnings

import numpy

from . import injection as _injection
from .errors import NotSerializableError

__all__ = ["save", "load"]

_FORMAT_VERSION = 1
_FIRST_LINE = b"SIREN-SAVE %d\n" % _FORMAT_VERSION


def save(path, obj, *, overwrite=False):
    """Write `obj` to the file `path`.

    The file is written to a temporary name and then renamed, so a failed save
    leaves no partial file. A lambda as event_factor is refused, because a pickle
    cannot store it. An event_factor defined in the run script itself gives a
    warning: the file can then be read only by a script that defines the same
    name.

    Args:
        path: The name of the file.
        obj: One object, or a list, tuple or dictionary of them, for example an
            Injector and a Weighter.
        overwrite: Whether to replace an existing file. Without it, an existing
            file raises FileExistsError.
    """
    path = os.fspath(path)
    if os.path.exists(path) and not overwrite:
        raise FileExistsError("%s exists; pass overwrite=True to replace it" % path)

    # 1. The event factors of every Weighter in obj. A pickle stores a
    # function by its module and name, so a lambda cannot be stored, and a
    # function of the run script can be read only by that script.
    top_level = (list(obj.values()) if isinstance(obj, dict)
                 else list(obj) if isinstance(obj, (list, tuple)) else [obj])
    for item in top_level:
        if not isinstance(item, _injection.Weighter):
            continue
        factors = item.event_factor
        for factor in (factors if isinstance(factors, (list, tuple))
                       else [] if factors is None else [factors]):
            if getattr(factor, "__name__", None) == "<lambda>":
                raise NotSerializableError(
                    "event_factor is a lambda function, which a pickle cannot store. "
                    "Define it with def in an importable module.",
                    offenders=["event_factor"])
            module = getattr(factor, "__module__", type(factor).__module__)
            if module == "__main__":
                name = getattr(factor, "__qualname__", type(factor).__qualname__)
                warnings.warn(
                    "__main__.%s is defined in the run script; the file can be read only "
                    "where __main__ defines %s as well. Move it to a module to keep the "
                    "file readable." % (name, name), UserWarning, stacklevel=2)

    # 2. Pickle the object.
    body = pickle.dumps(obj, protocol=pickle.HIGHEST_PROTOCOL)

    # 3. The header: the classes, the run of each injector, and the versions.
    def class_name(value):
        return "%s.%s" % (type(value).__module__, type(value).__qualname__)

    if isinstance(obj, dict):
        contents = {str(key): class_name(value) for key, value in obj.items()}
    elif isinstance(obj, (list, tuple)):
        contents = [class_name(value) for value in obj]
    else:
        contents = class_name(obj)
    # The run of each injector: its weights divide by total_attempts.
    named = (list(obj.items()) if isinstance(obj, dict)
             else [("[%d]" % i, value) for i, value in enumerate(obj)]
             if isinstance(obj, (list, tuple)) else [("object", obj)])
    runs = []
    for name, item in named:
        if isinstance(item, _injection.Injector):
            runs.append(_run_record(name, item.engine))
        elif isinstance(item, _injection.Weighter):
            for i, injector in enumerate(item.injectors or []):
                runs.append(_run_record("%s.injectors[%d]" % (name, i),
                                        getattr(injector, "engine", injector)))
    header = {
        "format_version": _FORMAT_VERSION,
        "object": contents,
        "runs": runs,
        "siren": _package_version("siren"),
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "pickle_bytes": len(body),
        "pickle_sha256": hashlib.sha256(body).hexdigest(),
    }

    # 4. Write header and body to a temporary file, then rename it.
    directory = os.path.dirname(os.path.abspath(path))
    handle, temporary = tempfile.mkstemp(dir=directory, prefix=".siren-save-")
    try:
        with os.fdopen(handle, "wb") as stream:
            stream.write(_FIRST_LINE)
            stream.write(json.dumps(header, sort_keys=True).encode("ascii") + b"\n")
            stream.write(body)
        os.replace(temporary, path)
    except BaseException:
        os.unlink(temporary)
        raise


def load(path, *, header_only=False):
    """Read an object written by siren.save.

    A file that does not start with the line "SIREN-SAVE 1", or whose object does
    not match the length and SHA-256 in the header, is refused before anything is
    unpickled. A file written by another version of SIREN gives a warning. Read
    only files from a trusted source: loading the object unpickles it, which can
    run code.

    Args:
        path: The name of the file.
        header_only: Whether to read only the header.

    Returns:
        The object, or the header as a dictionary if `header_only` is true.
    """
    with open(os.fspath(path), "rb") as stream:
        first = stream.readline(64)
        if first != _FIRST_LINE:
            raise ValueError("%s was not written by siren.save: its first line is %r, "
                             "not %r" % (path, first[:32], _FIRST_LINE))
        header = json.loads(stream.readline())
        if header_only:
            return header
        # Check the pickle against the header before anything is unpickled.
        body = stream.read()
    if (len(body) != header["pickle_bytes"]
            or hashlib.sha256(body).hexdigest() != header["pickle_sha256"]):
        raise ValueError("%s is damaged: its object has %d bytes and does not match the "
                         "SHA-256 of the %d bytes that were written"
                         % (path, len(body), header["pickle_bytes"]))
    obj = pickle.loads(body)

    if header["siren"] != _package_version("siren"):
        warnings.warn("%s was written by SIREN %s; this is SIREN %s"
                      % (path, header["siren"], _package_version("siren")),
                      UserWarning, stacklevel=2)
    return obj


def _run_record(where, engine):
    """Return the run of one C++ injector as a dictionary for the header.

    The 64-bit run_id is a hexadecimal string, because JSON readers keep only 53
    bits of an integer exactly.
    """
    plan, progress = engine.Plan(), engine.Progress()
    try:
        total = engine.TotalAttempts()
    except RuntimeError:
        total = None
    return {
        "where": where,
        "run_id": "%016x" % engine.RunID(),
        "run_index": engine.RunIndex(),
        "plan": ({"events": plan.events, "max_attempts": plan.max_attempts}
                 if plan.CountsEvents() else {"attempts": plan.attempts}),
        "progress": {"attempts": progress.attempts, "events": progress.events,
                     "finished": progress.finished},
        "total_attempts": total,
    }


def _package_version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None
