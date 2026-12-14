# Saved DarkNews objects (pickled cross sections and decays, decay integrals)
# are kept in directories named after the particles and the helicity of a
# process. The name does not carry the masses or the couplings, so a directory
# can hold the object of another model. Each saved object is therefore
# compared with the requested process before it is used.
import os
import pickle
import warnings
import numpy as np

import DarkNews


# What identifies the model of a DarkNews process `case` (an upscattering or a
# decay case): the DarkNews version, and every number, string, particle and
# array that DarkNews holds on the case and on its model (masses, couplings,
# mixings, helicities), each written as text. Two cases with equal parameters
# give the same cross sections, widths and distributions.
def model_parameters(case):
    def as_text(value):
        if hasattr(value, "pdgid"):  # a particle or a nuclear target
            return "pdgid %d" % int(value.pdgid)
        if isinstance(value, (np.ndarray, np.generic)):
            value = value.tolist()
        if isinstance(value, (list, tuple, range)):
            items = [as_text(item) for item in value]
            return None if None in items else "[%s]" % ", ".join(items)
        if isinstance(value, (bool, int, float, complex, str)):
            return repr(value)
        return None  # functions and other objects: not parameters

    parameters = {"DarkNews": DarkNews.__version__}
    for holder_name, holder in (("case", case), ("model", case.TheoryModel)):
        for name, value in vars(holder).items():
            text = as_text(value)
            if text is not None:
                parameters["%s.%s" % (holder_name, name)] = text
    return parameters


# The cross section or decay pickled in pickle_file, if the file exists, was
# saved with the installed DarkNews and holds the object of the model of
# `case`. Otherwise None: the caller builds the object for the requested model.
# A pickle of another DarkNews can hold other numbers for the same model, or
# refer to functions this DarkNews no longer has.
def load_pickled(pickle_file, case):
    if not os.path.isfile(pickle_file):
        return None
    try:
        with open(pickle_file, "rb") as f:
            saved = pickle.load(f)
    except (AttributeError, ImportError, EOFError, pickle.UnpicklingError) as exc:
        warnings.warn("%s cannot be read with DarkNews %s (%s). It is not used; the object is "
                      "built for the requested model." % (pickle_file, DarkNews.__version__, exc))
        return None
    saved_version = getattr(saved, "darknews_version", None)
    if saved_version != DarkNews.__version__:
        saved_with = ("records no DarkNews version" if saved_version is None
                      else "was saved with DarkNews %s" % saved_version)
        warnings.warn("%s %s; DarkNews %s is installed. It is not used; the object is built "
                      "for the requested model." % (pickle_file, saved_with, DarkNews.__version__))
        return None
    saved_case = saved.ups_case if hasattr(saved, "ups_case") else saved.dec_case
    if model_parameters(saved_case) != model_parameters(case):
        warnings.warn("%s holds the object of another model. It is not used; the object is "
                      "built for the requested model." % pickle_file)
        return None
    return saved
