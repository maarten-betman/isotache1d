# Installation

There are two ways to use the model: the command line program `isotache`
and the Python package `isotache_settlement`. Both are built from the source
repository. No binaries have been released yet.

## Requirements

| For | Requirement | Where it is set |
|---|---|---|
| CLI | A Rust toolchain with `cargo`, edition 2021 | `Cargo.toml` (`edition = "2021"`) |
| Python package | The same Rust toolchain | |
| Python package | Python 3.10 or newer | `crates/py/pyproject.toml` (`requires-python = ">=3.10"`) |
| Python package | NumPy 1.23 or newer | `crates/py/pyproject.toml` (`numpy>=1.23`) |
| Python package | maturin 1.9 or newer, below 2 | `crates/py/pyproject.toml` (`maturin>=1.9,<2`) |

The workspace does not declare a minimum Rust version (`rust-version`). The
continuous integration uses the current stable toolchain. The outputs in
this documentation were produced with Rust 1.97.0 and Python 3.13.

The solver core (`crates/core`) and the fit crate (`crates/fit`) have no
third-party dependencies. The CLI uses `clap`, `serde` and `toml`. The
Python bindings use `pyo3`, `numpy` and `pythonize`. `cargo` downloads these
on the first build.

## Get the source

```
git clone https://github.com/maarten-betman/isotache1d
cd isotache1d
```

## Command line program

Build the release binary:

```
cargo build --release
```

The binary is `target/release/isotache` (`isotache.exe` on Windows). Check
it:

```
$ target/release/isotache --version
isotache 0.1.0
```

You can also build and run in one step. Everything after `--` goes to the
program:

```
cargo run --release -- run examples/embankment.toml
```

To put `isotache` on your `PATH`, install it from the CLI crate:

```
cargo install --path crates/cli
```

The rest of this documentation writes `isotache` for the binary.

!!! note "Always build with `--release`"
    A debug build is many times slower. The example case takes about 0.1
    second in a release build.

## Python package

The Python package is built with [maturin](https://www.maturin.rs/) from
`crates/py`. Use a virtual environment; `maturin develop` installs into the
active one.

```
python3 -m venv .venv
source .venv/bin/activate
pip install maturin numpy
cd crates/py
maturin develop --release
```

Alternatively, let `pip` drive the build. From the repository root:

```
pip install ./crates/py
```

Check the installation:

```
$ python3 -c "import isotache_settlement as iso; print(iso.run('examples/embankment.toml'))"
SectionResult(13 verticals, 4 output times)
```

The extension module is built for the stable Python ABI (`abi3`, from
Python 3.10), so one build serves every later Python version on the same
platform.

!!! warning "Not on PyPI yet"
    The name `isotache-settlement` is reserved for a release on PyPI. That
    release has not been published. Once released, the package will install
    with:

    ```
    pip install isotache-settlement
    ```

    Until then, build from source as described above.

The Python package is left out of the default workspace members, so
`cargo build` and `cargo test` work without a Python interpreter.

## Run the tests

```
cargo test --release
```

This runs the unit tests, the verification tests against closed-form
solutions and the MSettle manual benchmarks. See
[Validation](../validation/index.md).

The Python tests need the package installed and `pytest`:

```
pip install pytest
pytest crates/py/python/tests
```

## Figures in this documentation

The scripts in `docs/scripts/` rebuild the figures. They need the Python
package, NumPy and matplotlib, and run from the repository root:

```
pip install matplotlib
python3 docs/scripts/index_example.py
```

## References

This page cites no publications.
