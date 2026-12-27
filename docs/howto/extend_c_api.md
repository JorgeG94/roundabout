# How to add to the C API and the Python interface

The Python package `python/rdb` calls the solver through C functions. One
function lives in four places that must agree.

| Place | What goes there |
|---|---|
| `src/api/rdb_ocean_api.F90` | the `bind(c)` function |
| `include/rdb_ocean.h` | its prototype and contract |
| `python/rdb/_ffi.py` | `argtypes` and `restype`, in `_declare_prototypes` |
| `python/rdb/_model.py` | the method or property |

## A config knob needs none of this

Every knob is already `model.config.<group>.<knob>`. After changing the
schema, regenerate the Python side with the two commands at the top of
`tools/gen_python_config.py`, and update the count in
`python/tests/test_config.py`. For a knob that deserves an argument, add it to
the object that writes its group (`forcing.py`, `ice.py`, ...). An object is a
class with `apply(config)` that sets knobs and nothing else. Leave a knob
unwritten when the user did not give it, so that the model default holds;
`_options.write_options` does that.

## A 2-D field at cell centres, faces or corners

1. Add a `case` to `find_field2d` in the API file, pointing at the array.
2. Add a row to `_NAMED_2D` in `_model.py`: location, units, long name.
3. If the array changes during a run, add it to `ocean_handle_refresh_host`.

No new C function is needed.

## Any other function

- Check the handle first (`handle_check`), then return a status. Report a
  failure with `fail(...)`, which keeps the reason for Python. Never
  `error stop`: it ends the interpreter.
- On a GPU build host and device memory are separate. A getter does not copy;
  `ocean_handle_refresh_host` does, one leaf array at a time, never a whole
  derived type. A setter updates the device after it writes the host array,
  and only the part it wrote.
- Pass strings as pointer and length, and arrays with their extents, which the
  function checks.
- If the signature or meaning of an existing function changes, raise the
  version in `rdb_ocean_abi_version`, in the header and in `_ffi.py`. A new
  function does not need it.

## Tests

Add to `python/tests/`, which runs in seconds and on every pull request:

```bash
cmake --build build_gfortran --target core_rdb_shared rdb_nml_json
RDB_LIB=$PWD/build_gfortran/librdb_core.so python3 -m pytest -q python/tests
```

Test the refusal as well as the success: a wrong argument must raise and leave
Python running. These tests run on a CPU, so they do not show a missing device
update. Say in the pull request whether it ran on a GPU.

Update the guide, `rdb_docs/source/python_interface.rst`, in the same change.
