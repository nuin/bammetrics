"""CWL v1.2 tools: one CommandLineTool per verb under integrations/cwl/<verb>.cwl.

Arguments are separate words, so no value needs quoting. `-o` is always set from the input
`prefix`; an output is found by its name under that prefix. Exit codes 10 and 11 are in
`successCodes`, which CWL cannot make depend on an input. A verb with a `fail_on` input runs
through `sh -c GATE`: with `fail_on` set, GATE turns exit 10 or 11 into exit 1.
`DockerRequirement` sits under `hints`, so an engine without containers runs the host's bammetrics.
"""

from __future__ import annotations

import json
import re

from .common import Model, Option, Verb, header
from .wdl import PAIRED, PREFIX_SOURCE

BASE = "cwl"
PLAIN = {"chain", "doctor", "qc", "plan", "report", "check", "convert"}
OWN = {"prefix", "threads", "reference", "manifest", "steps"}
POS_INPUT, POS_STEPS, POS_ARGS, POS_OPTS = 1, 2, 5, 10
# A step word of `chain.cwl`: no option, no absolute path, no `..` (the options go in a plan file).
STEP_CHECK = (
    "${ var w = inputs.steps.split(/\\s+/).filter(function(x){ return x.length > 0; });"
    " w.forEach(function(x){ if (/^[-\\/]/.test(x) || x.indexOf('..') >= 0) {"
    " throw 'bammetrics chain: step word ' + x + ' is not allowed (no option, no absolute path, no ..)'; } });"
    " return w; }"
)


# The command of a verb with a `fail_on` input: `sh -c GATE bammetrics VERB ARGS...`. The words
# stay separate arguments, so no value is quoted. FAIL_ON_ENV is set when `fail_on` is.
FAIL_ON_ENV = "BAMMETRICS_WRAPPER_FAIL_ON"
GATE = (
    'rc=0; bammetrics "$@" || rc=$?; '
    f'if [ -n "${FAIL_ON_ENV}" ]; then case $rc in 10|11) exit 1;; esac; fi; exit $rc'
)


PLAIN_WORD = re.compile(r"^[A-Za-z_][A-Za-z0-9_.\-]*$")
YAML_WORDS = {"true", "false", "null", "yes", "no", "on", "off", "y", "n", "~"}


def scalar(value) -> str:
    """A YAML scalar: a plain word where one is safe, else a double-quoted JSON string."""
    if (
        isinstance(value, str)
        and PLAIN_WORD.match(value)
        and value.lower() not in YAML_WORDS
    ):
        return value
    return json.dumps(value, ensure_ascii=True)


def emit(obj, indent: int = 0) -> list[str]:
    """Block YAML of dicts, lists and scalars (a dict keeps its order)."""
    pad = "  " * indent
    lines: list[str] = []
    if isinstance(obj, dict):
        for key, value in obj.items():
            if (
                isinstance(value, list)
                and value
                and not any(isinstance(v, (dict, list)) for v in value)
            ):
                lines.append(f"{pad}{key}: [{', '.join(scalar(v) for v in value)}]")
            elif isinstance(value, (dict, list)) and value:
                lines.append(f"{pad}{key}:")
                lines += emit(value, indent + 1)
            elif isinstance(value, dict):
                lines.append(f"{pad}{key}: {{}}")
            elif isinstance(value, list):
                lines.append(f"{pad}{key}: []")
            else:
                lines.append(f"{pad}{key}: {scalar(value)}")
    else:
        for item in obj:
            if isinstance(item, dict) and item:
                inner = emit(item, indent + 1)
                lines.append(f"{pad}- {inner[0].lstrip()}")
                lines += inner[1:]
            elif isinstance(item, list):
                raise ValueError("cwl: a list in a list")
            else:
                lines.append(f"{pad}- {scalar(item)}")
    return lines


def text_of(text: str) -> str:
    return " ".join(text.split())


def input_id(i) -> str:
    return i.id


def array_of(
    items: str, flag: str, position: int, value_from: str | None = None
) -> dict:
    binding: dict = {"prefix": flag, "position": position}
    if value_from:
        binding["valueFrom"] = value_from
    return {"type": "array", "items": items, "inputBinding": binding}


def option_input(o: Option, position: int) -> dict:
    kind = {"int": "int", "float": "float", "text": "string", "bool": "boolean"}[o.type]
    entry: dict = {}
    if o.help:
        entry["doc"] = text_of(o.help)
    if o.repeated:
        entry["type"] = array_of(kind, o.flag, position)
        if not o.required:
            entry["type"] = ["null", entry["type"]]
        entry["inputBinding"] = {"position": position}
        return entry
    entry["type"] = kind if o.required and o.type != "bool" else kind + "?"
    entry["inputBinding"] = {"prefix": o.flag, "position": position}
    return entry


def prefix_strip(source_suffix: str) -> str:
    return f"$(self.path.replace(/{source_suffix}$/, ''))"


def file_input(verb: Verb, i, source: str | None, model: Model) -> dict:
    required = i.required
    entry: dict = {}
    if i.role == "fasta":
        entry["type"] = "File" if required else "File?"
        entry["secondaryFiles"] = [".fai", {"pattern": "^.dict", "required": False}]
        entry["inputBinding"] = {"prefix": i.flag, "position": POS_OPTS}
        return entry
    if i.role == "prefix":
        if source is None:
            raise ValueError(f"cwl: {verb.name} has a prefix input and no source verb")
        suffixes = [
            o.pattern.removeprefix("{prefix}")
            for o in model.verbs[source].outputs
            if "*" not in o.pattern
        ]
        main = suffixes[0]
        entry["doc"] = (
            f"One of the files PREFIX{main} (the first file of the set; the others sit beside it)."
        )
        entry["secondaryFiles"] = [
            {"pattern": "^" + s, "required": False} for s in suffixes[1:]
        ]
        value = prefix_strip(main.replace(".", "\\\\."))
        binding_flag = "--input" if i.positional else i.flag
        if i.repeated:
            entry["type"] = {
                "type": "array",
                "items": "File",
                "inputBinding": {
                    "prefix": binding_flag,
                    "position": POS_OPTS,
                    "valueFrom": value,
                },
            }
            if not required:
                entry["type"] = ["null", entry["type"]]
            entry["inputBinding"] = {"position": POS_OPTS}
        else:
            entry["type"] = "File" if required else "File?"
            entry["inputBinding"] = {
                "prefix": binding_flag,
                "position": POS_OPTS,
                "valueFrom": value,
            }
        return entry
    plain = verb.name in PLAIN
    if (verb.name, i.id) in PAIRED:
        entry["type"] = "File[]?"
        entry["doc"] = f"files for {i.flag}, in pairs: baits then targets, for each run"
        return entry
    if i.positional and verb.input_kind == "DIR":
        entry["type"] = {"type": "array", "items": "File"} if i.repeated else "File"
        return entry
    position = POS_INPUT if i.positional else POS_OPTS
    flag_per_item = (not plain) and i.repeated and i.positional
    if i.positional and not flag_per_item:
        entry["type"] = (
            {"type": "array", "items": "File", "inputBinding": {"position": position}}
            if i.repeated
            else "File"
        )
        if not i.repeated:
            entry["inputBinding"] = {"position": position}
        return entry
    if i.repeated:
        entry["type"] = array_of(
            "File", "--input" if i.positional else i.flag, position
        )
        if not required:
            entry["type"] = ["null", entry["type"]]
        entry["inputBinding"] = {"position": position}
    else:
        entry["type"] = "File" if required else "File?"
        entry["inputBinding"] = {"prefix": i.flag, "position": position}
    return entry


def settable(verb: Verb) -> list[Option]:
    """The options an input carries: a chain resumes by its `manifest` input, not by `--resume`."""
    return [
        o
        for o in [*verb.options, *verb.shared]
        if not (verb.name == "chain" and o.id == "resume")
    ]


def inputs_of(model: Model, verb: Verb) -> dict:
    source = PREFIX_SOURCE.get(verb.name)
    out: dict = {}
    positional = [i for i in verb.inputs if i.positional]
    required = [i for i in verb.inputs if i.required and not i.positional]
    lead = required[0] if (not positional and required) else None
    for i in verb.inputs:
        entry = file_input(verb, i, source, model)
        if i is lead and "inputBinding" in entry:
            entry["inputBinding"]["position"] = POS_INPUT
        out[input_id(i)] = entry
    out["prefix"] = {
        "type": "string",
        "doc": "the prefix of every file the tool writes",
    }
    out["threads"] = {
        "type": "int",
        "default": 1,
        "doc": "cores for the tool (ResourceRequirement coresMin and --threads)",
    }
    if verb.reference and not any(i.role == "fasta" for i in verb.inputs):
        out["reference"] = {
            "type": "File" if verb.reference_required else "File?",
            "secondaryFiles": [".fai", {"pattern": "^.dict", "required": False}],
            "inputBinding": {"prefix": "-R", "position": POS_OPTS},
            "doc": "the reference FASTA with its .fai (and .dict), passed as -R",
        }
    if verb.name == "chain":
        out["steps"] = {
            "type": "string",
            "doc": "the steps of the chain as words (no option, no path): insert-size mark-duplicates",
        }
        out["manifest"] = {
            "type": "File?",
            "doc": "an earlier run's manifest, staged as PREFIX.manifest.json with --resume; in a new task directory every step reruns, because the manifest names the earlier run's directory",
        }
    for o in settable(verb):
        out[o.id] = option_input(o, POS_OPTS)
    for o in verb.outputs:
        if o.flag and o.optional:
            out["want_" + o.id] = {"type": "boolean?", "doc": f"write {o.flag}"}
    names = list(out)
    if len(names) != len(set(names)):
        raise ValueError(f"cwl: {verb.name} declares an input twice")
    return out


def arguments_of(verb: Verb) -> list:
    main = [o for o in verb.outputs if not o.flag][0]
    suffix = main.pattern.removeprefix("{prefix}")
    args: list = []

    def add(value, position=POS_ARGS):
        args.append(
            {"position": position, "valueFrom": value}
            if not isinstance(value, dict)
            else {"position": position, **value}
        )

    positional = [i for i in verb.inputs if i.positional]
    if positional and verb.input_kind == "DIR":
        add("in_dir", POS_INPUT)
    if verb.name == "chain":
        add(STEP_CHECK, POS_STEPS)
    if verb.no_config:
        add("--no-config")
    if verb.threads:
        add("--threads")
        add("$(runtime.cores)")
    if verb.tmp_dir:
        add("--tmp-dir")
        add("$(runtime.tmpdir)")
    for i in verb.inputs:
        if (verb.name, i.id) in PAIRED:
            add(
                "${ var h = inputs."
                + i.id
                + " || []; if (h.length % 2 !== 0) { throw 'bammetrics "
                + verb.name
                + ": "
                + i.flag
                + " takes baits and targets in pairs'; } var o = []; for (var k = 0; k < h.length; k += 2) {"
                + " o.push("
                + scalar(i.flag)
                + ", h[k].path, h[k + 1].path); } return o; }",
                POS_OPTS,
            )
    if verb.output_mode in ("prefix", "file", "dir"):
        add("-o")
        add(
            f"$(inputs.prefix + {scalar(suffix) if verb.output_mode != 'prefix' else scalar('')})"
        )
    for o in verb.outputs:
        if o.flag and not o.optional:
            add(o.flag)
            add(f"$(inputs.prefix + {scalar(o.pattern.removeprefix('{prefix}'))})")
        elif o.flag:
            add(
                f"$(inputs.want_{o.id} ? [{scalar(o.flag)}, inputs.prefix + {scalar(o.pattern.removeprefix('{prefix}'))}] : null)"
            )
    if verb.name == "chain":
        add('$(inputs.manifest ? "--resume" : null)')
    return args


def outputs_of(verb: Verb) -> dict:
    out: dict = {}
    taken = {i.id for i in verb.inputs} | {o.id for o in settable(verb)} | OWN
    for o in verb.outputs:
        suffix = o.pattern.removeprefix("{prefix}")
        if "*" in suffix:
            continue
        name = "manifest_out" if verb.name == "chain" and o.kind == "manifest" else o.id
        if name in taken:
            name += "_out"
        if verb.output_mode == "stdout":
            out[name] = {"type": "stdout"}
        elif suffix.endswith(".d"):
            out[name] = {
                "type": "Directory",
                "outputBinding": {"glob": f"$(inputs.prefix + {scalar(suffix)})"},
            }
        else:
            optional = (
                o.optional
                or o.absent_ok
                or (verb.name == "chain" and o.kind == "manifest")
            )
            out[name] = {
                "type": "File?" if optional else "File",
                "outputBinding": {"glob": f"$(inputs.prefix + {scalar(suffix)})"},
            }
    if verb.output_mode == "prefix":
        pattern = ".*" if verb.name == "chain" else "*"
        out["files"] = {
            "type": "File[]",
            "outputBinding": {"glob": f"$(inputs.prefix + {scalar(pattern)})"},
        }
    return out


def tool(model: Model, verb: Verb) -> str:
    codes = sorted({0, 10, 11, *verb.ok_codes})
    requirements: dict = {
        "InlineJavascriptRequirement": {},
        "ResourceRequirement": {"coresMin": "$(inputs.threads)"},
    }
    gated = any(o.id == "fail_on" for o in settable(verb))
    env = dict(verb.env)
    if gated:
        env[FAIL_ON_ENV] = '$(inputs.fail_on ? "1" : "")'
    if env:
        requirements["EnvVarRequirement"] = {"envDef": dict(sorted(env.items()))}
    listing: list = []
    positional = [i for i in verb.inputs if i.positional]
    if positional and verb.input_kind == "DIR":
        listing.append(
            {
                "entryname": "in_dir",
                "entry": f'$({{class: "Directory", basename: "in_dir", listing: inputs.{positional[0].id}}})',
            }
        )
    if verb.name == "chain":
        listing.append(
            {
                "entryname": '$(inputs.prefix + ".manifest.json")',
                "entry": "$(inputs.manifest)",
                "writable": True,
            }
        )
    if listing:
        requirements["InitialWorkDirRequirement"] = {"listing": listing}
    doc: dict = {
        "cwlVersion": "v1.2",
        "class": "CommandLineTool",
        "label": f"bammetrics {verb.name}",
        "doc": text_of(verb.summary),
        "baseCommand": ["sh", "-c", GATE, "bammetrics", verb.name]
        if gated
        else ["bammetrics", verb.name],
        "requirements": requirements,
        "hints": {
            "DockerRequirement": {
                "dockerPull": f"quay.io/biocontainers/bammetrics:{model.version}--hdfd78af_0"
            }
        },
        "successCodes": codes,
        "arguments": arguments_of(verb),
        "inputs": inputs_of(model, verb),
        "outputs": outputs_of(verb),
    }
    if verb.output_mode == "stdout":
        main = [o for o in verb.outputs if not o.flag][0]
        doc["stdout"] = (
            f"$(inputs.prefix + {scalar(main.pattern.removeprefix('{prefix}'))})"
        )
    lines = ["#!/usr/bin/env cwl-runner", header(model, "#")]
    lines += emit(doc)
    return "\n".join(lines) + "\n"


def generate(model: Model) -> dict[str, str]:
    return {
        f"{BASE}/{name}.cwl": tool(model, verb) for name, verb in model.verbs.items()
    }
