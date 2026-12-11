from pathlib import Path
import tomllib
import pytest
from svbenchmark.manifest import Benchmark
from svbenchmark import load_benchmark


# use the clean_manifest toml to create a clean data_dict
@pytest.fixture
def clean_manifest():
    path = Path(__file__).parent / "fixtures" / "clean_manifest.toml"

    with path.open("rb") as f:
        return tomllib.load(f)


def test_from_toml(clean_manifest):
    Benchmark.from_toml_dict(Path(""), clean_manifest)


@pytest.mark.parametrize("path_type", [Path, str])
def test_load_benchmark(path_type):
    path = Path(__file__).resolve().parent / "fixtures" / "clean_manifest.toml"

    benchmark = load_benchmark(path_type(path))

    assert benchmark.name == "Poiseuille_cylinder_bc_neuman"
    assert benchmark.base_directory == path.parent


@pytest.mark.parametrize(
    "missing_key", ("schema", "name", "reference_source", "solver", "evaluation")
)
def test_missing_key(clean_manifest, missing_key):
    data_dict = clean_manifest
    data_dict.pop(missing_key)

    with pytest.raises((KeyError, ValueError)):
        Benchmark.from_toml_dict(Path(""), data_dict)


@pytest.mark.parametrize("optional_key", ("preprocess", "postprocess", "cleanup"))
def test_optional_phases(clean_manifest, optional_key):
    """
    Test the optional phases, they should still be populated, even if omitted
    """
    data_dict = clean_manifest
    data_dict.pop(optional_key)

    # should still be populated
    b = Benchmark.from_toml_dict(Path(""), data_dict)
    assert b.__dict__[optional_key] == tuple()


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("schema", "1."),
        ("name", 2),
        ("reference_source", 2),
        ("solver", "text"),
        ("evaluation", "text"),
    ],
)
def test_wrong_type_schema(clean_manifest, key, value):
    data_dict = clean_manifest
    clean_manifest[key] = value
    with pytest.raises(ValueError):
        Benchmark.from_toml_dict(Path(""), data_dict)


@pytest.mark.parametrize("schema_value", [0, 2, 999])
def test_wrong_schema_version(clean_manifest, schema_value):
    data_dict = clean_manifest
    clean_manifest["schema"] = schema_value
    with pytest.raises(ValueError):
        Benchmark.from_toml_dict(Path(""), data_dict)


def test_rejects_unknown_root_key(clean_manifest):
    clean_manifest["preproces"] = clean_manifest.pop("preprocess")

    with pytest.raises(ValueError):
        Benchmark.from_toml_dict(Path(""), clean_manifest)


@pytest.mark.parametrize(
    "phase", ("solver", "evaluation", "preprocess", "postprocess", "cleanup")
)
def test_rejects_unknown_entry_field(clean_manifest, phase):
    entry = next(iter(clean_manifest[phase].values()))
    entry["unexpected"] = "typo"

    with pytest.raises(ValueError):
        Benchmark.from_toml_dict(Path(""), clean_manifest)


def test_solver_cwd_is_optional(clean_manifest):
    entry = next(iter(clean_manifest["solver"].values()))
    entry.pop("cwd")

    benchmark = Benchmark.from_toml_dict(Path(""), clean_manifest)

    assert benchmark.solver[0].cwd == Path(".")


@pytest.mark.parametrize("phase", ("preprocess", "postprocess", "cleanup"))
def test_accepts_empty_optional_phase(clean_manifest, phase):
    clean_manifest[phase] = {}

    benchmark = Benchmark.from_toml_dict(Path(""), clean_manifest)

    assert getattr(benchmark, phase) == ()


@pytest.mark.parametrize("phase", ("solver", "evaluation"))
def test_rejects_empty_required_phase(clean_manifest, phase):
    clean_manifest[phase] = {}

    with pytest.raises(ValueError):
        Benchmark.from_toml_dict(Path(""), clean_manifest)


def test_rejects_flat_evaluation_table(clean_manifest):
    clean_manifest["evaluation"] = {
        "argv": ["python", "evaluate.py"],
        "reference": 0,
        "atol": 0.001,
    }

    with pytest.raises(ValueError):
        Benchmark.from_toml_dict(Path(""), clean_manifest)
