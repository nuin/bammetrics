"""Snakemake wrappers: one folder per verb group under integrations/snakemake/<group>/.

Each folder holds wrapper.py (a table of the group's verbs and the code that turns a rule into
one bammetrics command line), meta.yaml, environment.yaml and test/Snakefile, which runs the
group's first verb on a fixture of tests/data. The environment.linux-64.pin.txt of the upstream
layout needs a conda package and snakedeploy, so it is left out until the package exists.
"""

from __future__ import annotations

import json

from .common import Model, Verb, header
from .nextflow import FIXTURES, PLAIN

BASE = "snakemake"
HOME = "https://github.com/nuin/bammetrics"
# A glob output of a verb (`{prefix}.*`) is named by the file the fixture's step writes.
GLOB_FILE = {"chain": "insert_size_metrics"}


def folder(group: str) -> str:
    return f"{BASE}/{group}"


def rule_name(group: str) -> str:
    return "bammetrics_" + group.replace("-", "_")


def input_style(verb: Verb) -> tuple[str, str]:
    """How the main input reaches the command: join (positional, several joined), flag (--input
    for each file) or first_flag (a verb with no positional input takes it as its first flag)."""
    positional = [i for i in verb.inputs if i.positional]
    if positional:
        if verb.name in PLAIN or not positional[0].repeated:
            return "join", ""
        return "flag", "--input"
    required = [i for i in verb.inputs if i.required]
    if required:
        return "first_flag", required[0].flag
    return "join", ""


def spec_of(verb: Verb) -> dict:
    style, flag = input_style(verb)
    skip = {
        i.flag
        for i in verb.inputs
        if i.positional or (style == "first_flag" and i.flag == flag)
    }
    return {
        "style": style,
        "input_flag": flag,
        "inputs": {i.id: i.flag for i in verb.inputs if i.flag not in skip},
        "reference": verb.reference,
        "threads": verb.threads,
        "tmp_dir": verb.tmp_dir,
        "no_config": verb.no_config,
        "mode": verb.output_mode,
        "outputs": {o.id: o.flag for o in verb.outputs if o.flag},
        "suffixes": {
            o.id: o.pattern.removeprefix("{prefix}")
            for o in verb.outputs
            if verb.output_mode == "prefix" and "*" not in o.pattern
        },
        "ok": [c for c in verb.ok_codes if c != 0],
        "env": dict(sorted(verb.env.items())),
        "steps": verb.name == "chain",
    }


WRAPPER = '''\
"""Snakemake wrapper for the BAMmetrics {group} group: {verbs}.

params.verb names the verb. params.extra is added to the command line, params.fail_on adds
--fail-on VALUE (and then exit codes 10 and 11 fail the rule). Inputs: `input` (the main
input, a list for a verb that takes several), `ref` (-R) and the names of the table below
(the verb's other input options). Outputs: `main` (else the first) is what -o names, a
verb that writes several files gets its prefix from an output named as in the table's
`suffixes` (the output with that suffix cut off), from params.suffix (the suffix of `main`) or
from params.prefix, and an output named as in the table's `outputs` is passed with its flag.
"""

__author__ = "BAMmetrics"
__license__ = "MIT"

import shlex
import tempfile

from snakemake.shell import shell

VERBS = {verbs_tuple}

TABLE = {table}

verb = snakemake.params.get("verb", "")
if verb not in VERBS:
    raise ValueError(
        f"bammetrics {group}: verb {{verb!r}} is not in this group; one of: {{', '.join(VERBS)}}"
    )
spec = TABLE[verb]


def paths(value):
    if value is None:
        return []
    return [str(value)] if isinstance(value, str) else [str(v) for v in value]


extra = snakemake.params.get("extra", "")
fail_on = snakemake.params.get("fail_on", "")
if fail_on:
    extra = f"--fail-on {{shlex.quote(str(fail_on))}} {{extra}}".strip()
failing = "--fail-on" in extra

main = paths(snakemake.input.get("input") or snakemake.input[0])
argv = ["bammetrics", verb]
if spec["style"] == "join":
    argv += [shlex.quote(p) for p in main]
elif spec["style"] == "flag":
    for p in main:
        argv += ["--input", shlex.quote(p)]
else:
    argv += [spec["input_flag"], shlex.quote(main[0])]
if spec["steps"]:
    argv.append(snakemake.params.get("steps", ""))
for name, flag in spec["inputs"].items():
    for p in paths(snakemake.input.get(name)):
        argv += [flag, shlex.quote(p)]
if spec["reference"] and snakemake.input.get("ref"):
    argv += ["-R", shlex.quote(str(snakemake.input.ref))]
if spec["no_config"]:
    argv.append("--no-config")
if spec["threads"]:
    argv += ["--threads", str(snakemake.threads)]
if spec["tmp_dir"]:
    argv += [
        "--tmp-dir",
        shlex.quote(str(snakemake.resources.get("tmpdir", tempfile.gettempdir()))),
    ]

output = str(snakemake.output.get("main") or snakemake.output[0])
redirect = ""
if spec["mode"] == "prefix":
    prefix = snakemake.params.get("prefix", "")
    named = [
        (str(snakemake.output.get(n)), s)
        for n, s in spec["suffixes"].items()
        if snakemake.output.get(n)
    ]
    for found, suffix in [*named, (output, snakemake.params.get("suffix", ""))]:
        if not prefix and suffix and found.endswith(suffix):
            prefix = found[: -len(suffix)]
    if not prefix:
        raise ValueError(
            f"bammetrics {{verb}} writes several files: name an output after one of its suffixes, or set params.suffix or params.prefix"
        )
    argv += ["-o", shlex.quote(str(prefix))]
elif spec["mode"] == "stdout":
    redirect = f"> {{shlex.quote(output)}}"
else:
    argv += ["-o", shlex.quote(output)]
for name, flag in spec["outputs"].items():
    if snakemake.output.get(name):
        argv += [flag, shlex.quote(str(snakemake.output.get(name)))]
if extra:
    argv.append(extra)

ok = [c for c in spec["ok"] if not (failing and c in (10, 11))]
accepted = "|".join(str(c) for c in ok) or "-1"
pre = "".join(f"export {{k}}={{shlex.quote(v)}}; " for k, v in spec["env"].items())
command = " ".join(argv)
log = snakemake.log_fmt_shell(stdout=not redirect, stderr=True)

shell(
    "{{pre}}{{command}} {{redirect}} {{log}} || {{{{ rc=$?; case $rc in {{accepted}}) ;; *) exit $rc;; esac; }}}}"
)
'''


def _py_literal(val, indent: int = 0, prefix_len: int = 0) -> str:
    if isinstance(val, str):
        return json.dumps(val)
    if isinstance(val, bool) or isinstance(val, int):
        return repr(val)
    if isinstance(val, tuple):
        if len(val) == 1:
            return f"({json.dumps(val[0])},)"
        one = "(" + ", ".join(json.dumps(x) for x in val) + ")"
        if prefix_len + len(one) <= 88:
            return one
        pad = " " * (indent + 4)
        end = " " * indent
        return "(\n" + "".join(f"{pad}{json.dumps(x)},\n" for x in val) + f"{end})"
    if isinstance(val, list):
        one = "[" + ", ".join(_py_literal(x) for x in val) + "]"
        if prefix_len + len(one) <= 88:
            return one
        pad = " " * (indent + 4)
        end = " " * indent
        return (
            "[\n"
            + "".join(f"{pad}{_py_literal(x, indent + 4)},\n" for x in val)
            + f"{end}]"
        )
    if isinstance(val, dict):
        if not val:
            return "{}"
        if all(not isinstance(v, dict) for v in val.values()):
            one = (
                "{"
                + ", ".join(
                    f"{json.dumps(k)}: {_py_literal(v)}" for k, v in val.items()
                )
                + "}"
            )
            if prefix_len + len(one) + 1 <= 88:
                return one
        pad = " " * (indent + 4)
        end = " " * indent
        parts = []
        for k, v in val.items():
            key_s = f"{pad}{json.dumps(k)}: "
            parts.append(f"{key_s}{_py_literal(v, indent + 4, len(key_s))},\n")
        return "{\n" + "".join(parts) + f"{end}}}"
    return repr(val)


def wrapper_py(model: Model, group: str) -> str:
    names = model.groups[group]
    table = {n: spec_of(model.verbs[n]) for n in names}
    return (
        header(model, "#")
        + "\n"
        + WRAPPER.format(
            group=group,
            verbs=", ".join(names),
            verbs_tuple=_py_literal(tuple(names), prefix_len=len("VERBS = ")),
            table=_py_literal(table, prefix_len=len("TABLE = ")),
        )
    )


def meta_yaml(model: Model, group: str) -> str:
    verbs = [model.verbs[n] for n in model.groups[group]]
    lines = [
        header(model, "#"),
        f"name: {json.dumps('bammetrics ' + group)}",
        f"description: {json.dumps('BAMmetrics verbs of the ' + group + ' group: ' + ', '.join(v.name for v in verbs) + '.')}",
        f"url: {HOME}",
        "authors:",
        "  - BAMmetrics",
        "input:",
        "  - input: the main input of the verb (BAM, CRAM, SAM, VCF, interval list or metrics, by verb); a list for a verb that takes several",
        "  - ref: optional reference FASTA with its .fai (and .dict), passed as -R",
        "  - other names: the verb's further input options, named as in wrapper.py's table (for example `dbsnp`)",
        "output:",
        "  - main: the file -o names (a verb that writes several files takes params.prefix and any output beside it)",
        "  - other names: an output a verb writes through its own flag (for example `metrics_file` of mark-duplicates)",
        "params:",
        f"  - verb: one of {', '.join(v.name for v in verbs)}",
        "  - extra: additional arguments of the verb (not --threads, -R, -o, --no-config)",
        "  - fail_on: value of --fail-on; with it exit codes 10 and 11 fail the rule, without it they pass",
        "  - prefix: output prefix of a verb that writes several files (else cut from an output; see wrapper.py)",
        "  - suffix: suffix of `main`, to cut the prefix of a verb whose files carry no fixed suffix (chain)",
        *(
            ["  - steps: the steps of a chain, in the short grammar"]
            if group == "chain"
            else []
        ),
        "notes: |",
        "  Each verb's options are in `bammetrics VERB --help`; pass them in `extra`.",
        "",
    ]
    return "\n".join(lines)


def environment_yaml(model: Model) -> str:
    major_minor = ".".join(model.version.split(".")[:2])
    return "\n".join(
        [
            header(model, "#"),
            "channels:",
            "  - conda-forge",
            "  - bioconda",
            "  - nodefaults",
            "dependencies:",
            f"  - bammetrics ={major_minor}",
            "",
        ]
    )


def fixture_inputs(model: Model, group: str) -> tuple[Verb, dict[str, list[str]], str]:
    """The group's first verb, its inputs by name (file names under tests/data) and its extra arguments."""
    fx = FIXTURES[group]
    verb = model.verbs[fx["verb"]]
    inputs: dict[str, list[str]] = {"input": list(fx["main"])}
    tokens = fx["args"].split()
    rest: list[str] = []
    flags = {i.flag: i.id for i in verb.inputs if not i.positional}
    n = 0
    while n < len(tokens):
        if tokens[n] in flags and n + 1 < len(tokens):
            inputs[flags[tokens[n]]] = [
                tokens[n + 1] if "/" in tokens[n + 1] else fx_path(fx, tokens[n + 1])
            ]
            n += 2
        else:
            rest.append(tokens[n])
            n += 1
    staged = {p for names in inputs.values() for p in names}
    for name in fx["extra"]:
        if name not in staged and not any(name.endswith(s) for s in (".dict",)):
            inputs["index"] = [name]
    return verb, inputs, " ".join(rest)


def fx_path(fx: dict, name: str) -> str:
    """A fixture named in ext.args is staged under its own name; find where tests/data keeps it."""
    for full in fx["extra"] + fx["main"]:
        if full.split("/")[-1] == name:
            return full
    return name


def py_value(names: list[str]) -> str:
    one = [f'f"{{DATA}}/{n}"' for n in names]
    return one[0] if len(one) == 1 else "[" + ", ".join(one) + "]"


def test_snakefile(model: Model, group: str) -> str:
    verb, inputs, extra = fixture_inputs(model, group)
    fx = FIXTURES[group]
    stem = f"results/{group}/test"
    outs: list[str] = []
    for o in verb.outputs:
        if o.optional:
            continue
        path = o.pattern.replace("{prefix}", stem).replace(
            "*", GLOB_FILE.get(verb.name, "stub")
        )
        if verb.output_mode == "stdout" or (
            not o.flag and verb.output_mode in ("file", "dir")
        ):
            outs.append(
                (
                    "main",
                    f'directory("{path}")'
                    if verb.output_mode == "dir"
                    else f'"{path}"',
                )
            )
        else:
            outs.append((o.id, f'"{path}"'))
    lines = [
        header(model, "#"),
        "# Run from any directory: snakemake -s test/Snakefile --cores 2 -d WORKDIR",
        'DATA = f"{workflow.basedir}/../../../../tests/data"',
        "",
        "",
        f"rule {rule_name(group)}:",
        "    input:",
        *[f"        {k}={py_value(v)}," for k, v in inputs.items()],
        "    output:",
    ]
    lines += [f"        {k}={v}," for k, v in outs]
    lines += [
        "    log:",
        f'        "logs/{group}.log",',
        "    params:",
        f'        verb="{verb.name}",',
        *(
            [f'        extra="{extra}",  # Optional: extra arguments.']
            if extra
            else ['        extra="",  # Optional: extra arguments.']
        ),
        *(
            [
                f'        steps="{fx["steps"]}",',
                f'        suffix=".{GLOB_FILE[verb.name]}",',
            ]
            if group == "chain"
            else []
        ),
        "    threads: 2",
        "    wrapper:",
        '        f"file:{workflow.basedir}/.."',
        "",
    ]
    return "\n".join(lines)


def generate(model: Model) -> dict[str, str]:
    files: dict[str, str] = {}
    for group in model.groups:
        d = folder(group)
        files[f"{d}/wrapper.py"] = wrapper_py(model, group)
        files[f"{d}/meta.yaml"] = meta_yaml(model, group)
        files[f"{d}/environment.yaml"] = environment_yaml(model)
        files[f"{d}/test/Snakefile"] = test_snakefile(model, group)
    return files
