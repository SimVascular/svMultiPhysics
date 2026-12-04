# svbenchmark


`svbenchmark` is a work-in-progress harness for running benchmarks in svMultiPhysics.

## Installation

Install `svbenchmark` in a Python 3.12+ virtual environment. If you already have
an environment, activate it and skip the first two commands. Otherwise, from the
repository root, use Python's built-in `venv`:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install ./benchmarks/svbenchmark
```

If you're developing `svbenchmark`, use an editable install instead of the last
command so changes to the source take effect without reinstalling:

```bash
python -m pip install -e ./benchmarks/svbenchmark
```

