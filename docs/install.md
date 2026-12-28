# Install

PanGate has two parts to build: `vg`, which does the mapping and surjection,
and PanGate's own index module, which is compiled against that same vg tree.

## What you need

| Thing | Notes |
|---|---|
| Linux, x86-64 | The only platform it has been run on. |
| g++ with C++17 and OpenMP | Tested with g++ 11. |
| Everything vg needs to build | See the vg README. |
| Python 3.9 or newer | With its headers and `python3-config` (the `python3-dev` or `python3-devel` package). |
| `pybind11` | `python3 -m pip install pybind11` |
| `pytest` | Only for the tests. `python3 -m pip install pytest` |
| zstd and OpenSSL headers | `libzstd-dev` and `libssl-dev`, or `libzstd-devel` and `openssl-devel`. |

The Python package itself uses only the standard library.

## 1. Build vg

PanGate needs a vg that has the `giraffe-server` subcommand. It is in
`vgteam/vg` master from commit `08ed905ac` (21 November 2026) on. It must be
built from source, because PanGate links the libraries in vg's `lib/` and
reads the headers in its `include/`.

```bash
git clone --recursive https://github.com/vgteam/vg.git
cd vg
make -j 16
```

To update a vg you already have, update the submodules too, or the build fails
in code that expects newer libraries:

```bash
git pull
git submodule update --init --recursive
make -j 16
```

Check the result:

```bash
bin/vg giraffe-server --help
```

It must print a usage text that has `--parameter-preset` and no
`--framed-output`. A vg with `--framed-output` is too old.

Two things that go wrong:

- **`cannot find -lz` (or `-lbz2`, `-llzma`, `-lprotobuf`, `-ljansson`) at the
  link step.** vg links these statically, and RHEL-family systems often have
  only the shared versions. Install the static packages, or change vg's
  `Makefile` to link them dynamically.
- **`bin/vg` does not start because a shared library is missing.** Put vg's
  own `lib/` on the path: `export LD_LIBRARY_PATH=/path/to/vg/lib:$LD_LIBRARY_PATH`.
  The service needs the same setting, because it starts `vg` itself.

## 2. Build PanGate

```bash
git clone https://github.com/parsaeskandar/PanGate.git
cd PanGate
make VG_DIR=/path/to/vg
```

`VG_DIR` is the top of the vg tree from step 1. This makes:

| File | What it is |
|---|---|
| `liftover_ext.so` | The index module that Python imports. It is in the repo root. |
| `bin/sri_build` | Builds the `.sri` index for a graph. |
| `bin/sri_anchors`, `bin/sequence_translate` | Command-line versions of the anchor and translation code. |

The module is built for one Python. If the service runs under a Python other
than `python3`, name it:

```bash
make VG_DIR=/path/to/vg PYTHON=/usr/bin/python3.9
```

Check it:

```bash
python3 -c "import liftover_ext, pangate; print('ok')"
```

Run this from the repo root. `liftover_ext.so` is found there and nowhere
else, unless you add the repo root to `PYTHONPATH`.

## 3. Run the tests

```bash
make VG_DIR=/path/to/vg test
```

This takes about a minute. It runs a C++ check of the interval folding and
the pytest suite on a small chrM graph, and uses the `vg` in `VG_DIR` to make
reads and graphs.

## After vg changes

Rebuild PanGate whenever vg is rebuilt, so both use the same libraries:

```bash
make VG_DIR=/path/to/vg clean
make VG_DIR=/path/to/vg
```

Then run `tests/giraffe_server/check.sh /path/to/vg/bin/vg` to see whether
the answers of `vg giraffe-server` changed.
