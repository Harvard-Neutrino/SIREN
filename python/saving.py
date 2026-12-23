"""siren.save and siren.load: write and read SIREN objects as a file.

    siren.save("run.siren", {"injector": injector, "weighter": weighter})
    objects = siren.load("run.siren")

The file has three parts:

    SIREN-SAVE 1                 the first line, fixed
    {"format_version": 1, ...}   the header, one line of JSON text
    <pickle of the object>

The header records the class of the saved object, the run of each injector
(also those inside a Weighter), the versions of SIREN,
Python and NumPy, and for each interaction model and each event_factor
written in Python: its module and name, its source file, the text of its
source and the SHA-256 of both, the version of its package, the git commit
of its source file, and the values of its parameters. The source text is a
record only; it is never executed. The header ends with the length and the
SHA-256 of the pickle, which siren.load checks before it unpickles. `head -2 file` shows the header, and
siren.load(path, header_only=True) returns it without reading the object.

Loading the object unpickles it, which can run any code that the file names.
Load only files that you or a trusted colleague wrote. The first line and the
header are checked before anything is unpickled.
"""

import hashlib
import importlib.metadata
import inspect
import io
import json
import os
import pickle
import platform
import subprocess
import sys
import tempfile
import types
import warnings

import numpy

from . import injection as _injection
from . import interactions as _interactions
from ._validation import is_python_subclass
from .errors import NotSerializableError

__all__ = ["save", "load"]

_FORMAT_VERSION = 1
_FIRST_LINE = b"SIREN-SAVE %d\n" % _FORMAT_VERSION


def save(path, obj, *, overwrite=False):
    """Write `obj` to the file `path`.

    obj: one object, or a list, tuple or dictionary of them, for example an
        Injector and a Weighter.
    overwrite: replace an existing file. Without it, an existing file raises
        FileExistsError.

    The file is written to a temporary name and then renamed, so a failed
    save leaves no partial file. A lambda as event_factor is refused, because
    a pickle cannot store it. A model or an event_factor defined in the run
    script itself gives a warning: the file can then be read only by a script
    that defines the same name.
    """
    path = os.fspath(path)
    if os.path.exists(path) and not overwrite:
        raise FileExistsError("%s exists; pass overwrite=True to replace it" % path)

    # 1. The event factors of every Weighter in obj. A lambda cannot be pickled.
    top_level = (list(obj.values()) if isinstance(obj, dict)
                 else list(obj) if isinstance(obj, (list, tuple)) else [obj])
    factors = []
    for item in top_level:
        if isinstance(item, _injection.Weighter):
            factor = item.event_factor
            factors.extend(factor if isinstance(factor, (list, tuple))
                           else [] if factor is None else [factor])
    for factor in factors:
        if getattr(factor, "__name__", None) == "<lambda>":
            raise NotSerializableError(
                "event_factor is a lambda function, which a pickle cannot store. "
                "Define it with def in an importable module.",
                offenders=["event_factor"])

    # 2. Pickle the object. The pickler notes each model written in Python
    # that it meets, at any depth.
    models = []

    class _Pickler(pickle.Pickler):
        def reducer_override(self, value):
            if isinstance(value, _interactions.Interaction) and is_python_subclass(value):
                models.append(value)
            return NotImplemented

    body = io.BytesIO()
    _Pickler(body, protocol=pickle.HIGHEST_PROTOCOL).dump(obj)

    # 3. The header: versions, and the provenance of each piece of Python.
    records = []
    for thing in models + factors:
        record = _provenance(thing)
        if record["module"] == "__main__":
            warnings.warn(
                "%s is defined in the run script; the file can be read only where "
                "__main__ defines %s as well. Move it to a module to keep the file "
                "readable." % (record["name"], record["name"]), UserWarning, stacklevel=2)
        records.append(record)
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
            runs.append(_run_record(name, item.engine, item.built_from))
        elif isinstance(item, _injection.Weighter):
            built_from = item.built_from or [None] * len(item.injectors or [])
            for i, injector in enumerate(item.injectors or []):
                runs.append(_run_record("%s.injectors[%d]" % (name, i),
                                        getattr(injector, "engine", injector),
                                        built_from[i]))
    header = {
        "format_version": _FORMAT_VERSION,
        "object": contents,
        "runs": runs,
        "siren": _package_version("siren"),
        "python": platform.python_version(),
        "numpy": numpy.__version__,
        "python_code": records,
        "pickle_bytes": len(body.getvalue()),
        "pickle_sha256": hashlib.sha256(body.getvalue()).hexdigest(),
    }

    # 4. Write header and body to a temporary file, then rename it.
    directory = os.path.dirname(os.path.abspath(path))
    handle, temporary = tempfile.mkstemp(dir=directory, prefix=".siren-save-")
    try:
        with os.fdopen(handle, "wb") as stream:
            stream.write(_FIRST_LINE)
            stream.write(json.dumps(header, sort_keys=True).encode("ascii") + b"\n")
            stream.write(body.getvalue())
        os.replace(temporary, path)
    except BaseException:
        os.unlink(temporary)
        raise


def load(path, *, header_only=False):
    """Read an object written by siren.save. Returns the object, or with
    header_only=True the header as a dictionary, without reading the object.

    A file that does not start with the line "SIREN-SAVE 1", or whose object
    does not match the length and SHA-256 in the header, is refused before
    anything is unpickled. Warns if the file was written by another version
    of SIREN, or if the source of a model or an event_factor differs now from
    the source recorded in the file. Read only files from a trusted source:
    loading the object unpickles it, which can run code.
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
    for record in header["python_code"]:
        current = _source_text(sys.modules.get(record["module"]), record["qualname"])
        if current is not None and _sha256(current) != record["source_sha256"]:
            warnings.warn("the source of %s differs from the source recorded in %s"
                          % (record["name"], path), UserWarning, stacklevel=2)
    return obj


def _run_record(where, engine, built_from=None):
    """The run of one C++ injector. The 64-bit run_id is a hexadecimal string,
    because JSON readers keep only 53 bits of an integer exactly."""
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
        "built_from": built_from,
    }


def _provenance(thing):
    """The record of one model instance or one event_factor."""
    kind = thing if isinstance(thing, (types.FunctionType, type)) else type(thing)
    module_name = kind.__module__
    module = sys.modules.get(module_name)
    source = _source_text(module, kind.__qualname__)
    try:
        source_path = inspect.getsourcefile(kind)
    except TypeError:
        source_path = None
    file_sha256 = None
    if source_path and os.path.isfile(source_path):
        with open(source_path, "rb") as stream:
            file_sha256 = hashlib.sha256(stream.read()).hexdigest()
    commit, uncommitted = _git_state(source_path)
    parameters = ({key: repr(value) for key, value in vars(thing).items()}
                  if not isinstance(thing, (types.FunctionType, type)) and hasattr(thing, "__dict__")
                  else {})
    return {
        "name": "%s.%s" % (module_name, kind.__qualname__),
        "module": module_name,
        "qualname": kind.__qualname__,
        "source_path": source_path,
        "source": source,
        "source_sha256": _sha256(source) if source is not None else None,
        "file_sha256": file_sha256,
        "package_version": _package_version(module_name.split(".")[0]),
        "git_commit": commit,
        "git_uncommitted": uncommitted,
        "parameters": parameters,
    }


def _source_text(module, qualname):
    """The source text of module.qualname, or None if it cannot be found."""
    target = module
    for part in qualname.split("."):
        target = getattr(target, part, None)
    if target is None:
        return None
    try:
        return inspect.getsource(target)
    except (OSError, TypeError):
        return None


def _sha256(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _package_version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def _git_state(source_path):
    """(commit, uncommitted) of the git checkout that holds source_path;
    ("unknown", "unknown") when git cannot tell."""
    if not source_path:
        return "unknown", "unknown"
    directory = os.path.dirname(os.path.abspath(source_path))
    try:
        commit = subprocess.run(["git", "-C", directory, "rev-parse", "HEAD"],
                                capture_output=True, text=True, timeout=10, check=True)
        status = subprocess.run(["git", "-C", directory, "status", "--porcelain", "--",
                                 os.path.abspath(source_path)],
                                capture_output=True, text=True, timeout=10, check=True)
    except (OSError, subprocess.SubprocessError):
        return "unknown", "unknown"
    return commit.stdout.strip(), bool(status.stdout.strip())
