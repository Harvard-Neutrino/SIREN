# Saving and loading

```python
siren.save("run.siren", {"injector": injector, "weighter": weighter})
saved = siren.load("run.siren")
```

`siren.save(path, obj, overwrite=False)` writes one object, or a list, tuple
or dictionary of objects. The file has three parts: the line
`SIREN-SAVE 1`, a header of one line of JSON text, and the pickle of the
object. The header records the class of the object, the run of each
injector, and the versions of SIREN, Python and NumPy. It also describes each
interaction model and each `event_factor` written in Python: the module, the
source file and its git commit, the source text with its SHA-256, and the
parameter values. The
source text is a record only. It is never executed.

- An existing file is replaced only with `overwrite=True`.
- The file is written under a temporary name and then renamed. A failed save
  leaves no partial file.
- An `event_factor` must be a function or a callable object of an importable
  module. A lambda function is refused. A function defined in the run script
  gives a warning. Only a script that defines the same name can read such a
  file.
- `siren.load(path)` warns when the file was written by another version of
  SIREN, or when the source of a model or a factor has changed since.
- `siren.load(path, header_only=True)` returns the header as a dictionary
  and does not read the object. `head -2 run.siren` shows it as well.
- The entry `runs` of the header lists each injector of the saved object,
  also those inside a Weighter. For each it gives `where`, for example
  `weighter.injectors[0]`, and the run identifier `run_id` as a hexadecimal
  string. A JSON reader keeps only 53 bits of an integer exactly. It also
  gives the `run_index`, the `plan`, the `progress`, and `total_attempts`,
  the number that divides the weights of the run. `total_attempts` is null
  for a plan of events that is not complete.
- `built_from` in each entry of `runs` describes the Vertex objects the
  injector was built from: particle, models, distributions, final_state,
  weighting and expand. An object without a readable form is named by its
  class, without its parameters: two `PowerLaw` distributions with different
  indices give the same text. The description is for reading only; nothing is
  rebuilt from it.
- A file that does not start with the line `SIREN-SAVE 1` is refused before
  anything is unpickled. So is a file whose object does not match the length
  and the SHA-256 recorded in the header, for example a truncated copy.

Loading the object unpickles it, which can run code that the file names.
Load only files that you or a trusted colleague wrote.

The injector keeps the processes, the proposals, the `expand` rules, the plan
and the progress of the run, and the state of the random number generator. A
loaded injector continues where the saved one stopped, and has no Vertex
objects. A model or distribution written in Python cannot yet be saved inside
an injector or a weighter. SIREN then raises `NotSerializableError` and names
what could not be stored.

The methods `injector.save(path)`, `Injector.load(path)`, `weighter.save(path)`
and `weighter.load(path)` are deprecated. They still read and write their own
files, which hold no `event_factor` and no `stopping_condition` function.
