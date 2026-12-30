"""The wrapper generator core: the verb table, the model and the regeneration diff."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))

from wrappers import common  # noqa: E402

LISTING = ROOT / "integrations" / "tools.json"
TABLE = ROOT / "tools" / "wrappers" / "verbs.toml"
GENERATOR = ROOT / "tools" / "gen_wrappers.py"
SYSTEMS = ("nextflow", "snakemake", "galaxy", "wdl", "cwl")


@pytest.fixture(scope="module")
def model() -> common.Model:
    return common.load(LISTING, TABLE)


@pytest.fixture(scope="module")
def listing() -> dict:
    return json.loads(LISTING.read_bytes())


def test_every_listing_verb_has_one_group(listing):
    tools = {t["verb"] for t in listing["tools"]}
    assert len(tools) == 136
    table = common.tomllib.loads(TABLE.read_text(encoding="utf-8"))
    grouped = {name for name, cfg in table["verb"].items() if "group" in cfg} & tools
    excluded = set(table["excluded"])
    assert grouped | excluded == tools
    assert not grouped & excluded
    assert excluded == {"fifo-buffer", "illumina-lane", "check-illumina-directory", "hi-seq-x-pf-fail",
                        "extract-illumina-barcodes", "illumina-basecalling",
                        "illumina-basecalls-to-fastq", "illumina-basecalls-to-sam"}
    assert set(table["verb"]) - tools == {"chain", "qc", "plan", "doctor", "report", "check", "convert"}
    in_groups = [v for names in common.load(LISTING, TABLE).groups.values() for v in names]
    assert len(in_groups) == len(set(in_groups))


def test_group_sizes(model):
    assert {g: len(v) for g, v in model.groups.items()} == {
        "metrics": 44, "duplicates": 6, "sort-and-edit": 21, "split-and-merge": 7,
        "intervals": 12, "vcf": 29, "formats": 4, "checks": 6,
        "chain": 1, "doctor": 1, "qc": 2, "report": 2,
    }
    assert list(model.groups) == [
        "metrics", "duplicates", "sort-and-edit", "split-and-merge", "intervals", "vcf",
        "formats", "checks", "chain", "doctor", "qc", "report",
    ]


def test_every_verb_has_an_output_rule(model):
    for verb in model.verbs.values():
        assert any(not o.optional for o in verb.outputs), verb.name
        for o in verb.outputs:
            assert o.pattern.startswith("{prefix}"), (verb.name, o)
            assert o.kind in {"metrics", "bam", "vcf", "interval", "bed", "text", "manifest", "index"}, (verb.name, o)
    assert model.verbs["sort-sam"].outputs[0].pattern == "{prefix}.bam"
    assert model.verbs["insert-size"].outputs[0].pattern == "{prefix}.insert_size_metrics"
    assert model.verbs["split-sam-by-library"].outputs[0].pattern == "{prefix}.d"
    multiple = {o.pattern: o.optional for o in model.verbs["multiple-metrics"].outputs}
    assert multiple["{prefix}.alignment_summary_metrics"] is False
    assert multiple["{prefix}.telomere_metrics"] is True
    assert all(o.absent_ok for o in model.verbs["multiple-metrics"].outputs if not o.optional)
    assert model.verbs["insert-size"].outputs[0].absent_ok
    patterns = {o.pattern for o in model.verbs["chain"].outputs}
    assert patterns == {"{prefix}.*", "{prefix}.manifest.json"}


def test_fingerprint_tools(model):
    """The three tools of wave W26: group, outputs, input roles, accepted exit codes."""
    check = model.verbs["check-fingerprint"]
    assert check.group == "metrics" and check.output_mode == "prefix"
    assert {o.pattern for o in check.outputs} == {
        "{prefix}.fingerprinting_summary_metrics", "{prefix}.fingerprinting_detail_metrics"}
    assert all(o.kind == "metrics" and not o.optional for o in check.outputs)
    roles = {i.id: i.role for i in check.inputs}
    assert roles == {"input": "bam", "genotypes": "vcf", "haplotype_map": "text"}
    assert check.ok_codes == (0, 2)
    convert = model.verbs["convert-haplotype-database-to-vcf"]
    assert convert.group == "vcf" and convert.outputs[0].pattern == "{prefix}.vcf"
    assert convert.reference and convert.reference_required
    lift = model.verbs["lift-over-haplotype-map"]
    assert lift.group == "vcf" and lift.outputs[0].pattern == "{prefix}.haplotype_map.txt"
    assert {i.id: i.role for i in lift.inputs} == {"input": "text", "chain": "text",
                                                   "sequence_dictionary": "text"}
    assert lift.ok_codes == (0, 101)


def test_required_and_repeated_inputs(model):
    compare = model.verbs["compare-s-a-ms"].inputs
    assert [(i.role, i.required, i.repeated) for i in compare] == [("bam", True, True)]
    concordance = {i.id: i for i in model.verbs["genotype-concordance"].inputs}
    assert concordance["truth_vcf"].required and concordance["call_vcf"].required
    assert any(i.role == "bam" and i.repeated for i in model.verbs["merge-sam-files"].inputs)
    metrics = [o for o in model.verbs["mark-duplicates"].outputs if o.kind == "metrics"]
    assert len(metrics) == 1 and not metrics[0].optional


def test_rule_flags(model, listing):
    def has_value(tool, name):
        return any(o["names"][0] == name and o["kind"] == "value" for o in tool["options"])

    tools = {t["verb"]: t for t in listing["tools"]}
    with_reference = {n for n, t in tools.items() if has_value(t, "REFERENCE_SEQUENCE")}
    with_tmp = {n for n, t in tools.items() if has_value(t, "TMP_DIR")}
    # 25 with TMP_DIR: EstimateLibraryComplexity (library-complexity) took
    # Picard's TMP_DIR when its pairs went through the spilling sorter
    # (commit 170f1c7b); `picard EstimateLibraryComplexity --help` lists it.
    assert len(with_reference) == 51 and len(with_tmp) == 25
    assert "library-complexity" in with_tmp
    for name in tools:
        if name in model.verbs:
            assert model.verbs[name].reference == (name in with_reference), name
            assert model.verbs[name].tmp_dir == (name in with_tmp), name
    arrays = ["arrays-variant-calling", "create-baf-regress-file", "create-verify-i-d-intensity-contamination-file"]
    assert all(model.verbs[n].env == {"TZ": "UTC"} for n in arrays)
    assert sum(1 for v in model.verbs.values() if v.env) == 3
    assert model.verbs["check-terminator-block"].ok_codes == (0, 100)
    for name in ("compare-metrics", "compare-s-a-ms", "check-duplicate-marking",
                 "crosscheck-fingerprints", "crosscheck-read-group-fingerprints"):
        assert model.verbs[name].ok_codes == (0, 1)
    assert model.verbs["qc"].ok_codes == (0, 10, 11)
    assert model.verbs["validate-sam-file"].ok_codes == (0, 1, 2, 3)
    assert model.verbs["chain"].tmp_dir and not model.verbs["qc"].tmp_dir


@pytest.mark.parametrize("text", ["a b", "it's", "$HOME", "+", "", "a\"b`c\\d", "x\ny", "*?[z]"])
def test_quoting(text):
    q = common.quote_sh(text)
    done = subprocess.run(["sh", "-c", "printf %s " + q], capture_output=True, check=True)
    assert done.stdout == text.encode()


def test_header(model):
    line = common.header(model, "#")
    assert "1.7.0" in line
    sha = re.search(r"sha256 ([0-9a-f]{64});", line)
    assert sha and sha.group(1) == common.hashlib.sha256(LISTING.read_bytes()).hexdigest()
    assert line.startswith("# generated by tools/gen_wrappers.py from bammetrics 1.7.0")
    assert common.header(model, "<!--", " -->").endswith("do not edit -->")


def modules() -> list[str]:
    return [s for s in SYSTEMS if (ROOT / "tools" / "wrappers" / f"{s}.py").exists()]


def run_generator(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(GENERATOR), *args], capture_output=True, text=True)


def tree(base: Path) -> dict[str, bytes]:
    skip = {"tools.json", "README.md", "GENERATED_ELSEWHERE"}
    elsewhere = common.generated_elsewhere(base)
    return {
        p.relative_to(base).as_posix(): b"link " + os.readlink(p).encode() if p.is_symlink() else p.read_bytes()
        for p in sorted(base.rglob("*"))
        if (p.is_file() or p.is_symlink()) and p.relative_to(base).as_posix() not in skip | elsewhere
    }


@pytest.mark.skipif(not modules(), reason="no system module yet")
def test_regenerate_gives_no_diff(tmp_path):
    done = run_generator("--out", str(tmp_path))
    assert done.returncode == 0, done.stderr
    fresh, committed = tree(tmp_path), tree(ROOT / "integrations")
    assert sorted(fresh) == sorted(committed)
    for path in fresh:
        assert fresh[path] == committed[path], path


def test_check_mode_fails_on_an_edit(tmp_path):
    copy = tmp_path / "integrations"
    shutil.copytree(ROOT / "integrations", copy, symlinks=True)
    clean = run_generator("--check", "--out", str(copy))
    assert clean.returncode == 0, clean.stderr
    generated = sorted(p for p in copy.rglob("*") if p.is_file() and common.GENERATED_MARK in p.read_text(errors="ignore")[:400])
    if generated:
        victim = generated[0]
        with victim.open("ab") as f:
            f.write(b"\n")
    else:  # no system module yet: a generated file the generator would not write now is a difference too
        victim = copy / "wdl" / "gone.wdl"
        victim.parent.mkdir()
        victim.write_text("# generated by tools/gen_wrappers.py from bammetrics 0.0.0, listing sha256 x; do not edit\n")
    done = run_generator("--check", "--out", str(copy))
    assert done.returncode == 1
    assert victim.relative_to(copy).as_posix() in done.stderr


def test_generated_elsewhere_is_left_alone(tmp_path):
    copy = tmp_path / "integrations"
    shutil.copytree(ROOT / "integrations", copy, symlinks=True)
    keep = copy / "nextflow" / "tests" / "main.nf.test.snap"
    keep.parent.mkdir(parents=True, exist_ok=True)
    keep.write_text("# generated by tools/gen_wrappers.py from bammetrics 0.0.0\n")
    with (copy / "GENERATED_ELSEWHERE").open("a") as f:
        f.write("nextflow/tests/main.nf.test.snap\n")
    assert run_generator("--out", str(copy)).returncode == 0
    assert keep.exists()


def test_listing_check_ignores_only_the_commit(tmp_path):
    raw = LISTING.read_bytes()
    commit = re.search(rb'"commit": "[0-9a-f]*"', raw)
    assert commit, "the committed listing names its commit"

    def binary(content: bytes) -> Path:
        body = tmp_path / "body.json"
        body.write_bytes(content)
        fake = tmp_path / f"fake{len(content)}"
        fake.write_text(f"#!/bin/sh\ncat {body}\n")
        fake.chmod(0o755)
        return fake

    other = raw.replace(commit.group(0), b'"commit": "abcdef0"')
    assert run_generator("--check-listing", str(binary(other))).returncode == 0
    changed = raw.replace(b'"version": "1.7.0"', b'"version": "0.38.1"')
    done = run_generator("--check-listing", str(binary(changed)))
    assert done.returncode == 1 and "differs" in done.stderr


def test_nextflow_modules(model):
    sys.path.insert(0, str(ROOT / "tools"))
    from wrappers import nextflow

    files = nextflow.generate(model)
    base = "nextflow/modules/bammetrics/bammetrics"
    assert len(model.groups) == 12
    for group, verbs in model.groups.items():
        module = group.replace("-", "")  # nf-core lint refuses punctuation in a module name
        main = files[f"{base}/{module}/main.nf"]
        name = "BAMMETRICS_" + module.upper()
        assert main.splitlines()[0].startswith("// " + common.GENERATED_MARK)
        assert f"process {name} " in main
        for verb in verbs:
            assert main.count(f"(verb == '{verb}')") == 1, (group, verb)
        assert "topic: versions" in main
        assert "\n    stub:\n" in main
        for part in ("meta.yml", "environment.yml", "tests/main.nf.test", "tests/nextflow.config"):
            assert f"{base}/{module}/{part}" in files
        env = files[f"{base}/{module}/environment.yml"]
        assert "bioconda::bammetrics=1.7.0" in env
        meta = files[f"{base}/{module}/meta.yml"]
        assert "versions_bammetrics:" in meta and "\ntopics:\n  versions:" in meta
        for verb in verbs:
            assert f"`{verb}`" in meta
    for rel in ("nextflow/.nf-core.yml", "nextflow/nf-test.config", "nextflow/tests/config/nf-test.config"):
        assert rel in files
    assert "failing ? '-1' : '10|11'" in files[f"{base}/qc/main.nf"]


def test_snakemake_wrappers(model):
    from wrappers import snakemake

    files = snakemake.generate(model)
    assert len([p for p in files if p.endswith("/wrapper.py")]) == 12
    for group, verbs in model.groups.items():
        d = f"snakemake/{group}"
        wrapper = files[f"{d}/wrapper.py"]
        assert wrapper.splitlines()[0].startswith("# " + common.GENERATED_MARK)
        scope: dict = {}
        tuple_text = wrapper.split("VERBS = ", 1)[1].split("\n\nTABLE", 1)[0]
        assert tuple(eval(tuple_text, scope)) == tuple(verbs)  # noqa: S307  the generator's own text
        compile(wrapper, f"{d}/wrapper.py", "exec")
        assert "raise ValueError" in wrapper and "log_fmt_shell(stdout=not redirect, stderr=True)" in wrapper
        assert "snakemake.params.get(\"extra\", \"\")" in wrapper
        snakefile = files[f"{d}/test/Snakefile"]
        assert 'wrapper:\n        f"file:{workflow.basedir}/.."' in snakefile
        assert "    log:\n" in snakefile
        assert "bammetrics =1.7" in files[f"{d}/environment.yaml"]
        assert files[f"{d}/meta.yaml"].count("verb: one of") == 1


def test_snakemake_wrapper_rejects_an_unknown_verb(model, tmp_path):
    from wrappers import snakemake

    code = snakemake.generate(model)["snakemake/duplicates/wrapper.py"]
    stub = tmp_path / "snakemake"
    (stub / "shell.py").parent.mkdir(parents=True)
    (stub / "__init__.py").write_text("")
    (stub / "shell.py").write_text("def shell(cmd):\n    print('SHELL ' + cmd)\n")

    class Params(dict):
        def __getattr__(self, name):
            return self[name]

    class Named(dict):
        def __getitem__(self, key):
            return list(self.values())[key] if isinstance(key, int) else super().__getitem__(key)

        def __getattr__(self, name):
            return self[name]

    def run(verb, **extra):
        scope = {
            "snakemake": type("S", (), {
                "params": Params(verb=verb, **extra), "threads": 3, "resources": {},
                "input": Named(input="a.bam"), "output": Named(main="o.bam", metrics_file="o.m"),
                "log_fmt_shell": lambda self=None, stdout=True, stderr=True: "> l 2>&1" if stdout else "2> l",
            })(),
        }
        old = sys.path[:]
        sys.path.insert(0, str(tmp_path))
        try:
            exec(compile(code, "wrapper.py", "exec"), scope)  # noqa: S102  the generator's own text
        finally:
            sys.path[:] = old

    with pytest.raises(ValueError, match="mark-duplicates"):
        run("sort-sam")
    run("mark-duplicates", extra="--remove-duplicates")


def test_galaxy_tools(model):
    import xml.etree.ElementTree as ET

    from wrappers import galaxy

    files = galaxy.generate(model)
    tools = {p: t for p, t in files.items() if p != "galaxy/macros.xml"}
    assert len(tools) == 12
    macros = ET.fromstring(files["galaxy/macros.xml"])
    assert macros.find("token").text == "1.7.0"
    stdio = macros.find("xml[@name='stdio']/stdio")
    assert [(e.get("range"), e.get("level")) for e in stdio] == [(":-1", "fatal"), ("1:", "fatal")]
    assert {p.get("name") for p in macros.findall("xml[@name='reference_inputs']/param")} == {
        "reference_fasta", "reference_fai", "reference_dict"}
    for group, verbs in model.groups.items():
        text = files[f"galaxy/bammetrics_{group.replace('-', '_')}.xml"]
        assert text.startswith('<?xml version="1.0"?>\n<!-- ' + common.GENERATED_MARK)
        assert text.index("<!--") < text.index("<tool ")
        root = ET.fromstring(text)
        assert root.get("profile") == "24.2" and root.get("version") == "@TOOL_VERSION@+galaxy0"
        whens = [w.get("value") for w in root.findall("inputs/conditional[@name='verb_cond']/when")]
        assert whens == verbs
        assert [o.get("value") for o in root.findall("inputs/conditional/param[@name='verb']/option")] == verbs
        assert len(root.findall("tests/test")) == 1
        assert root.find("stdio") is None and root.find("expand[@macro='stdio']") is not None
        assert root.find("tests/test//has_text") is not None or root.find("tests/test//has_size") is not None
    links = galaxy.links(model)
    assert links and all(t.startswith("../../../tests/data/") for t in links.values())
    for link, target in links.items():
        assert (ROOT / "tests" / "data" / target.removeprefix("../../../tests/data/")).exists(), link


def galaxy_block(model, verb: str) -> str:
    """The command text of one verb of a Galaxy tool, from its `#if` or `#elif` to the next."""
    from wrappers import galaxy

    group = model.verbs[verb].group
    text = galaxy.generate(model)[f"galaxy/{galaxy.tool_id(group)}.xml"]
    command = text[text.index("<command>"):text.index("</command>")]
    start = re.search(rf"#(el)?if \$verb_cond.verb == '{verb}'", command).end()
    end = re.search(r"\n\s*#(elif \$verb_cond.verb|end if\n\s*\]\])", command[start:])
    return command[start:start + end.start()]


def test_galaxy_exit_codes_per_verb(model):
    from wrappers import galaxy

    accept = {
        "compare-metrics": "1", "compare-s-a-ms": "1", "compare-gtc-files": "1", "check-duplicate-marking": "1",
        "lift-over-interval-list": "1", "check-fingerprint": "2", "lift-over-haplotype-map": "101",
        "crosscheck-fingerprints": "1", "crosscheck-read-group-fingerprints": "1",
        "check-terminator-block": "100", "validate-sam-file": "1|2|3", "chain": "10|11",
    }
    for name, verb in model.verbs.items():
        block = galaxy_block(model, name)
        cases = re.findall(r"case \\\$rc in ([0-9|]+)\)", block)
        if name in ("qc", "check", "doctor"):
            assert cases == ["10|11"], name
            assert "#if str($verb_cond.o_fail_on) in ('', 'None')" in block, name
        elif name in accept:
            assert cases == [accept[name]], name
        else:
            assert cases == [], name
    for name in ("mark-duplicates", "duplicate-metrics", "bam-index-stats", "convert", "accumulate-quality-yield"):
        assert "rc=" not in galaxy_block(model, name), name
    assert galaxy.exit_lines(model.verbs["plan"]) == []


@pytest.mark.parametrize(("code", "accepted", "want"), [
    (0, "1", 0), (1, "1", 0), (2, "1", 2), (100, "100", 0), (1, "100", 1), (10, "10|11", 0), (11, "10|11", 0), (12, "10|11", 12),
])
def test_galaxy_exit_shell(code, accepted, want):
    from wrappers import galaxy

    class Verb:
        ok_codes = (0, *map(int, accepted.split("|")))
        options = ()

    line = galaxy.exit_lines(Verb)[0].strip().replace("\\$", "$")
    done = subprocess.run(["sh", "-c", f"(exit {code}) {line}"])
    assert done.returncode == want


def test_galaxy_chain_steps_are_words_only(model):
    import xml.etree.ElementTree as ET

    from wrappers import galaxy

    root = ET.fromstring(galaxy.generate(model)["galaxy/bammetrics_chain.xml"])
    steps = root.find("inputs/conditional/when[@value='chain']/param[@name='steps']")
    pattern = steps.find("validator[@type='regex']").text
    assert pattern == galaxy.STEP_WORDS
    for good in ("insert-size", "insert-size quality-yield", "mark-duplicates + insert-size", "sort-sam + write"):
        assert re.match(pattern, good), good
    for bad in ("insert-size -o /abs", "write /abs/file", "--plan f", "write ../x.bam", "a;b", "a $(x)", " a", "a\nb", ""):
        assert not re.match(pattern, bad), bad
    assert root.find("inputs/conditional/when[@value='chain']/param[@name='o_resume']") is None
    assert "o_resume" not in galaxy_block(model, "chain")


def test_wdl_tasks(model):
    from wrappers import wdl

    files = wdl.generate(model)
    assert len(files) == 12
    for group, verbs in model.groups.items():
        text = files[f"wdl/bammetrics_{group.replace('-', '_')}.wdl"]
        lines = text.splitlines()
        assert lines[0].startswith("# " + common.GENERATED_MARK)
        assert next(ln for ln in lines if not ln.startswith("#")) == "version 1.1"
        assert re.findall(r"^task (\w+) \{$", text, re.M) == [v.replace("-", "_") for v in verbs]
        assert "container:" not in text.replace("add `container:", "")
        assert "returnCodes: [0, 10, 11" in text
        assert "set -euo pipefail" in text
    chain = files["wdl/bammetrics_chain.wdl"]
    assert "File? manifest" in chain and 'Array[File] files = glob("~{prefix}.*")' in chain
    assert "File? manifest_out" in chain and "args+=(--resume)" in chain
    assert "String? fail_on" in files["wdl/bammetrics_qc.wdl"]
    assert "export TZ='UTC'" in files["wdl/bammetrics_vcf.wdl"]
    assert "returnCodes: [0, 1, 10, 11]" in files["wdl/bammetrics_formats.wdl"]
    assert "returnCodes: [0, 10, 11, 100]" in files["wdl/bammetrics_checks.wdl"]
    metrics = files["wdl/bammetrics_metrics.wdl"]
    assert 'File? insert_size_metrics = "~{prefix}.insert_size_metrics"' in metrics
    multiple = metrics[metrics.index("task multiple_metrics {"):]
    multiple = multiple[: multiple.index("\n}\n")]
    assert "File? alignment_summary_metrics" in multiple and "    File " not in multiple.split("output {")[1]


@pytest.mark.parametrize("text", ["a b", "it's", "$HOME", "+", "", "a\"b`c\\d", "x\ny", "*?[z]"])
def test_wdl_quoting(text):
    from wrappers import wdl

    made = wdl.quote_text(text)
    done = subprocess.run(["sh", "-c", "printf %s " + made], capture_output=True, check=True)
    assert done.stdout == text.encode()
    assert wdl.QUOTE_REPLACEMENT == '"\'\\"\'\\"\'"'  # the WDL literal of '"'"'
    assert wdl.quoted("x") == '"\'" + sub(x, "\'", "\'\\"\'\\"\'") + "\'"'


def test_wdl_chain_steps_are_words_only(model, tmp_path):
    from wrappers import wdl

    text = wdl.generate(model)["wdl/bammetrics_chain.wdl"]
    start = text.index("    steps_text=")
    end = text.index("set +f", start) + len("set +f")
    body = "\n".join(ln.strip() for ln in text[start:end].splitlines())

    def run(steps: str) -> subprocess.CompletedProcess:
        script = body.replace(body.splitlines()[0], "steps_text=" + wdl.quote_text(steps), 1)
        return subprocess.run(["bash", "-c", "set -euo pipefail\nargs=()\n" + script + '\nprintf "%s|" "${args[@]}"'], capture_output=True, text=True)

    ok = run("insert-size + quality-yield")
    assert ok.returncode == 0 and ok.stdout == "insert-size|+|quality-yield|"
    for bad in ("insert-size -o /tmp/x", "write /abs.bam", "write ../x.bam", "--plan f", "a -x"):
        done = run(bad)
        assert done.returncode == 2 and "not allowed" in done.stderr, bad


def test_cwl_tools(model):
    from wrappers import cwl

    files = cwl.generate(model)
    assert len(files) == len(model.verbs) == 135
    for name, verb in model.verbs.items():
        text = files[f"cwl/{name}.cwl"]
        lines = text.splitlines()
        assert lines[0] == "#!/usr/bin/env cwl-runner"
        assert lines[1].startswith("# " + common.GENERATED_MARK)
        assert "cwlVersion: v1.2" in lines and "class: CommandLineTool" in lines
        gated = any(o.id == "fail_on" for o in cwl.settable(verb))
        if gated:
            assert lines[6].startswith('baseCommand: [sh, "-c", ') and lines[6].endswith(f", bammetrics, {name}]"), name
            assert cwl.FAIL_ON_ENV in text
        else:
            assert f"baseCommand: [bammetrics, {name}]" in lines
        assert not any("\t" in ln for ln in lines)
        codes = sorted({0, 10, 11, *verb.ok_codes})
        assert "successCodes: [" + ", ".join(str(c) for c in codes) + "]" in lines
        assert ('valueFrom: "--no-config"' in text) == verb.no_config
        assert ("coresMin" in text) and "DockerRequirement" in text
        assert text.index("hints:") < text.index("DockerRequirement") < text.index("successCodes")
        assert text.count("DockerRequirement") == 1
        assert ("secondaryFiles:" in text) == (verb.reference or any(i.role in ("fasta", "prefix") for i in verb.inputs))
        if verb.env:
            assert "EnvVarRequirement:" in text and 'TZ: UTC' in text
    chain = files["cwl/chain.cwl"]
    assert "InitialWorkDirRequirement" in chain and '"$(inputs.manifest ? \\"--resume\\" : null)"' in chain
    assert "not allowed" in chain and "manifest_out:" in chain
    assert "type: stdout" in files["cwl/doctor.cwl"] and "stdout:" in files["cwl/doctor.cwl"]
    for name in ("insert-size", "multiple-metrics"):
        outputs = files[f"cwl/{name}.cwl"].split("\noutputs:\n")[1]
        assert "type: File\n" not in outputs, name


@pytest.mark.parametrize(("code", "fail_on", "want"), [
    (0, "", 0), (10, "", 10), (11, "", 11), (1, "", 1),
    (0, "1", 0), (10, "1", 1), (11, "1", 1), (2, "1", 2),
])
def test_cwl_fail_on_gate(tmp_path, code, fail_on, want):
    from wrappers import cwl

    fake = tmp_path / "bammetrics"
    fake.write_text(f'#!/bin/sh\nprintf "%s|" "$@" > "{tmp_path}/argv"\nexit {code}\n')
    fake.chmod(0o755)
    env = {**os.environ, "PATH": f"{tmp_path}:{os.environ['PATH']}", cwl.FAIL_ON_ENV: fail_on}
    done = subprocess.run(["sh", "-c", cwl.GATE, "bammetrics", "qc", "a b", "it's"], env=env)
    assert done.returncode == want
    assert (tmp_path / "argv").read_text() == "qc|a b|it's|"


def test_smoke_equal(tmp_path):
    sys.path.insert(0, str(ROOT / "tests" / "harness"))
    import smoke_equal

    body = "## METRICS CLASS\tpicard.analysis.InsertSizeMetrics\nA\tB\n1\t2\n\n## HISTOGRAM\tjava.lang.Integer\nk\tv\n3\t4\n"
    one, two, three = tmp_path / "a.txt", tmp_path / "b.txt", tmp_path / "c.txt"
    one.write_text("# net.sf.picard CMD I=/x/in.bam\n# Started on: Mon\n\n" + body)
    two.write_text("# net.sf.picard CMD I=/staged/in.bam O=out\n# Started on: Tue\n\n" + body)
    three.write_text("# other\n\n" + body.replace("1\t2", "1\t9"))
    assert smoke_equal.compare(one, two) == []
    found = smoke_equal.compare(one, three)
    assert len(found) == 1 and "line 3" in found[0], found
    missing = smoke_equal.compare(one, tmp_path / "none.txt")
    assert len(missing) == 1 and "missing" in missing[0]
    plain, other = tmp_path / "p.json", tmp_path / "q.json"
    plain.write_text("{}\n")
    other.write_text("{ }\n")
    assert smoke_equal.compare(plain, other)
