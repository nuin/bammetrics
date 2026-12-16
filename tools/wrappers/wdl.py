"""WDL 1.1 tasks: one file per verb group under integrations/wdl/, one task per verb.

Each task stages the reference trio into one directory, builds the command line in a bash array
and runs `bammetrics VERB`. A value reaches the program unchanged: a text or number goes through
`quoted`, a list of values through a file written by `write_lines`. Exit codes 10 and 11 pass
unless the task has a `fail_on` input that is set, then they become exit 1.
"""

from __future__ import annotations

import json

from .common import Model, Option, Verb, header, quote_sh  # noqa: F401  (quote_sh: the shell helper the tests compare with)

BASE = "wdl"
HOME = "https://github.com/nuin/bammetrics"
RESERVED = {
    "input",
    "output",
    "command",
    "runtime",
    "task",
    "workflow",
    "struct",
    "import",
    "as",
    "alias",
    "call",
    "scatter",
    "if",
    "then",
    "else",
    "true",
    "false",
    "null",
    "None",
    "version",
    "meta",
    "parameter_meta",
    "object",
    "in",
    "env",
    "requirements",
    "hints",
    "after",
    "left",
    "right",
    "Boolean",
    "Int",
    "Float",
    "String",
    "File",
    "Array",
    "Map",
    "Pair",
    "Directory",
}
# The names the task itself declares; an option of a verb may not take one.
OWN = {
    "prefix",
    "cpu",
    "memory",
    "reference",
    "reference_fai",
    "reference_dict",
    "fail_on",
    "steps",
    "manifest",
    "files",
}
# A verb whose input names the files another verb wrote under one prefix.
# An option that takes two values at each use: `--hs BAITS TARGETS`. The input lists them in pairs.
PAIRED = {("qc", "hs"), ("plan", "hs")}
PREFIX_SOURCE = {
    "accumulate-variant-calling": "variant-calling",
    "convert-sequencing-artifact-to-oxo-g": "sequencing-artifact",
}
CONTAINER_NOTE = [
    "# No `container` key: Sprocket refuses an optional one and WDL 1.1 does not need one.",
    '# To run in a container, add `container: "quay.io/biocontainers/bammetrics:{version}--hdfd78af_0"`',
    "# to the `runtime` section of a task (or pass the same value through your engine's runtime defaults).",
]
# One WDL string literal: the text `'"'"'`, which ends a shell quote, adds a quote and opens the quote again.
QUOTE_REPLACEMENT = '"\'\\"\'\\"\'"'


def quoted(expr: str) -> str:
    """A WDL expression: the value of `expr` in POSIX single quotes (shell text of a value)."""
    return f'"\'" + sub({expr}, "\'", {QUOTE_REPLACEMENT}) + "\'"'


def qopt(name: str, kind: str = "text") -> str:
    """`quoted` for an optional input, valid only where `defined(name)` holds."""
    if kind == "text":
        return quoted(f"select_first([{name}])")
    return f"\"'~{{select_first([{name}])}}'\""


def quote_text(text: str) -> str:
    """What `quoted` makes of `text`, as Python: the helper the tests run through sh."""
    return "'" + text.replace("'", "'\"'\"'") + "'"


def task_name(verb: str) -> str:
    return verb.replace("-", "_")


def string(text: str) -> str:
    """A WDL string literal that holds `text` and starts no placeholder."""
    one = " ".join(text.split()).replace("~{", "~ {").replace("${", "$ {")
    return json.dumps(one, ensure_ascii=True)


TASKS: set[str] = (
    set()
)  # the task names of the file being written: an input may not share one


def wid(name: str) -> str:
    return name + "_opt" if name in RESERVED or name in TASKS else name


def input_name(i) -> str:
    if i.id == "input":
        return f"{i.role}_inputs" if i.repeated else f"{i.role}_input"
    return wid(i.id)


def wtype(i, required: bool, base: str = "File") -> str:
    if i.repeated:
        return f"Array[{base}]+" if required else f"Array[{base}]?"
    return base if required else f"{base}?"


def opt_type(o: Option) -> str:
    if o.repeated:
        return "Array[String]+" if o.required else "Array[String]?"
    base = {"bool": "Boolean", "int": "Int", "float": "Float", "text": "String"}[o.type]
    return base if o.required and o.type != "bool" else f"{base}?"


def trio_input(verb: Verb):
    """The verb's own FASTA input (`--reference`), which takes the reference trio's place."""
    return next((i for i in verb.inputs if i.role == "fasta"), None)


def settable(verb: Verb) -> list[Option]:
    """The options an input carries: a chain resumes by its `manifest` input, not by `--resume`."""
    return [
        o
        for o in [*verb.options, *verb.shared]
        if not (verb.name == "chain" and o.id == "resume")
    ]


def flag_lines(verb: Verb) -> list[str]:
    """The bash lines that add every option to `args`."""
    lines: list[str] = []
    for o in settable(verb):
        name = wid(o.id)
        flag = o.flag
        if o.type == "bool":
            lines.append(
                f'~{{if select_first([{name}, false]) then "args+=({flag})" else ""}}'
            )
        elif o.repeated:
            source = name if o.required else f"select_first([{name}, []])"
            lines.append(
                f"while IFS= read -r v; do args+=({flag} \"$v\"); done < '~{{write_lines({source})}}'"
            )
        elif o.required:
            value = quoted(name) if o.type == "text" else f"\"'~{{{name}}}'\""
            lines.append(f"args+=({flag} ~{{{value}}})")
        else:
            lines.append(
                f'~{{if defined({name}) then "args+=({flag} " + {qopt(name, o.type)} + ")" else ""}}'
            )
    return lines


def input_lines(verb: Verb, source: str | None) -> list[str]:
    """Positional input, further input files, the reference trio."""
    lines: list[str] = []
    positional = [i for i in verb.inputs if i.positional]
    required = [i for i in verb.inputs if i.required and not i.positional]
    plain = verb.name in {"chain", "doctor", "qc", "plan", "report", "check", "convert"}
    lead = None
    if positional:
        i = positional[0]
        name = input_name(i)
        if verb.input_kind == "DIR":
            lines += [
                "mkdir -p in_dir",
                f'while IFS= read -r f; do ln -s "$f" "in_dir/$(basename "$f")"; done < \'~{{write_lines({name})}}\'',
                "args+=(in_dir)",
            ]
        elif i.role == "prefix":
            lines += prefix_lines(
                verb, i, name, source, "--input" if i.repeated else ""
            )
        elif i.repeated:
            flag = "" if plain else "--input "
            lines.append(
                f"while IFS= read -r f; do args+=({flag}\"$f\"); done < '~{{write_lines({name})}}'"
            )
        else:
            lines.append(f"args+=(~{{{quoted(name)}}})")
    elif required:
        lead = required[0]
        value = (
            "ref/ref.fa" if lead.role == "fasta" else f"~{{{quoted(input_name(lead))}}}"
        )
        lines.append(f"args+=({lead.flag} {value})")
    if verb.name == "chain":
        lines += [
            f"steps_text=~{{{quoted('steps')}}}",
            "set -f",
            "for w in $steps_text; do",
            '  case "$w" in -*|/*|*..*) echo "bammetrics chain: step word $w is not allowed (no option, no absolute path, no ..); pass options in a plan file" >&2; exit 2;; esac',
            '  args+=("$w")',
            "done",
            "set +f",
        ]
    for i in verb.inputs:
        if i.positional or i is lead:
            continue
        name = input_name(i)
        if i.role == "fasta":
            lines.append(
                f'~{{if defined({name}) then "args+=({i.flag} ref/ref.fa)" else ""}}'
                if not i.required
                else f"args+=({i.flag} ref/ref.fa)"
            )
        elif i.role == "prefix":
            lines += prefix_lines(verb, i, name, source, i.flag)
        elif (verb.name, i.id) in PAIRED:
            lines.append(
                f'while IFS= read -r b && IFS= read -r t; do args+=({i.flag} "$b" "$t"); done < \'~{{write_lines(select_first([{name}, []]))}}\''
            )
        elif i.repeated:
            src = name if i.required else f"select_first([{name}, []])"
            lines.append(
                f"while IFS= read -r f; do args+=({i.flag} \"$f\"); done < '~{{write_lines({src})}}'"
            )
        elif i.required:
            lines.append(f"args+=({i.flag} ~{{{quoted(name)}}})")
        else:
            lines.append(
                f'~{{if defined({name}) then "args+=({i.flag} " + {qopt(name)} + ")" else ""}}'
            )
    return lines


def prefix_lines(verb: Verb, i, name: str, source: str | None, flag: str) -> list[str]:
    """Files named PREFIX.<suffix> are linked into one directory; each distinct PREFIX is passed."""
    if source is None:
        raise ValueError(
            f"wdl: {verb.name} has a prefix input and no source verb in PREFIX_SOURCE"
        )
    if i.repeated:
        listed = name if i.required else f"select_first([{name}, []])"
    else:
        listed = (
            f"[{name}]"
            if i.required
            else f"if defined({name}) then [select_first([{name}])] else []"
        )
    return [
        "mkdir -p shards",
        f'while IFS= read -r f; do ln -sf "$f" "shards/$(basename "$f")"; done < \'~{{write_lines({listed})}}\'',
        "for f in shards/*; do",
        '  p="${f%.*}"',
        f'  case " $seen " in *" $p "*) ;; *) seen="$seen $p"; args+=({flag + " " if flag else ""}"$p");; esac',
        "done",
    ]


def reference_lines(verb: Verb) -> list[str]:
    own = trio_input(verb)
    if not verb.reference and own is None:
        return []
    lines = ["mkdir -p ref"]
    if own is not None:
        main = input_name(own)
        required = own.required
    else:
        main, required = "reference", verb.reference_required
    for name, target in (
        (main, "ref/ref.fa"),
        ("reference_fai", "ref/ref.fa.fai"),
        ("reference_dict", "ref/ref.dict"),
    ):
        link = f"ln -s ~{{{quoted(name)}}} {target}"
        lines.append(
            link
            if required and name != "reference_dict"
            else f'~{{if defined({name}) then "ln -s " + {qopt(name)} + " {target}" else ""}}'
        )
    if own is None:
        lines.append(
            '~{if defined(reference) then "args+=(-R ref/ref.fa)" else ""}'
            if not required
            else "args+=(-R ref/ref.fa)"
        )
    return lines


def command(verb: Verb, source: str | None) -> list[str]:
    main = [o for o in verb.outputs if not o.flag][0]
    suffix = main.pattern.removeprefix("{prefix}")
    lines = ["set -euo pipefail", "args=()"]
    if any(i.role == "prefix" for i in verb.inputs):
        lines.append("seen=''")
    for key, value in sorted(verb.env.items()):
        lines.append(f"export {key}={quote_sh(value)}")
    lines += reference_lines(verb)
    lines += input_lines(verb, source)
    if verb.name == "chain":
        target = quoted('prefix + ".manifest.json"')
        lines += [
            f'~{{if defined(manifest) then "cp " + {qopt("manifest")} + " " + {target} + " && chmod u+w " + {target} else ""}}',
            '~{if defined(manifest) then "args+=(--resume)" else ""}',
        ]
    if verb.no_config:
        lines.append("args+=(--no-config)")
    if verb.threads:
        lines.append("args+=(--threads ~{cpu})")
    if verb.tmp_dir:
        lines.append("args+=(--tmp-dir .)")
    redirect = ""
    if verb.output_mode == "prefix":
        lines.append(f"args+=(-o ~{{{quoted('prefix')}}})")
    elif verb.output_mode == "stdout":
        redirect = f" > ~{{{quoted(f'prefix + {json.dumps(suffix)}')}}}"
    elif verb.output_mode == "dir":
        lines.append(f"args+=(-o ~{{{quoted('prefix + ' + json.dumps(suffix))}}})")
    else:
        lines.append(f"args+=(-o ~{{{quoted('prefix + ' + json.dumps(suffix))}}})")
    for o in verb.outputs:
        if not o.flag:
            continue
        path = quoted(f"prefix + {json.dumps(o.pattern.removeprefix('{prefix}'))}")
        if o.optional:
            lines.append(
                f'~{{if select_first([want_{o.id}, false]) then "args+=({o.flag} " + {path} + ")" else ""}}'
            )
        else:
            lines.append(f"args+=({o.flag} ~{{{path}}})")
    lines += flag_lines(verb)
    lines += ["rc=0", f'bammetrics {verb.name} "${{args[@]}}"{redirect} || rc=$?']
    if any(o.id == "fail_on" for o in verb.options):
        lines.append(
            '~{if defined(fail_on) then "if [ $rc -eq 10 ] || [ $rc -eq 11 ]; then exit 1; fi" else ""}'
        )
    lines.append("exit $rc")
    return lines


def output_lines(verb: Verb, taken: set[str]) -> list[str]:
    lines: list[str] = []
    for o in verb.outputs:
        suffix = o.pattern.removeprefix("{prefix}")
        name = (
            "manifest_out"
            if verb.name == "chain" and o.kind == "manifest"
            else wid(o.id)
        )
        if name in taken:
            name += "_out"
        if "*" in suffix:
            continue
        if suffix.endswith(".d"):
            lines.append(f'Array[File] {name} = glob("~{{prefix}}{suffix}/*")')
        elif o.optional and o.flag:
            lines.append(
                f'File? {name} = if select_first([want_{o.id}, false]) then "~{{prefix}}{suffix}" else None'
            )
        elif o.optional or o.absent_ok:
            lines.append(f'File? {name} = "~{{prefix}}{suffix}"')
        else:
            lines.append(f'File {name} = "~{{prefix}}{suffix}"')
    if verb.output_mode == "prefix":
        pattern = "~{prefix}.*" if verb.name == "chain" else "~{prefix}*"
        lines.append(f'Array[File] files = glob("{pattern}")')
    return lines


def output_docs(verb: Verb, out: list[str]) -> list[tuple[str, str]]:
    """(name, description) of every declared output."""
    docs = []
    for ln in out:
        name = ln.split(" = ")[0].split()[-1]
        if name == "files":
            text = "every file the task wrote under the prefix"
        elif name == "manifest_out":
            text = "the manifest of the run"
        else:
            text = "the " + name.replace("_", " ") + " the verb wrote"
        docs.append((name, text))
    return docs


def task(model: Model, verb: Verb) -> list[str]:
    source = PREFIX_SOURCE.get(verb.name)
    own = trio_input(verb)
    inputs: list[tuple[str, str, str]] = []  # (declaration, name, help)

    def add(decl: str, name: str, text: str) -> None:
        inputs.append((decl, name, text))

    required = [i for i in verb.inputs if i.required and i is not own]
    for i in required:
        add(
            f"{wtype(i, True)} {input_name(i)}",
            input_name(i),
            "the input file" + ("s" if i.repeated else "")
            if i.positional
            else f"input file for {i.flag}",
        )
    add("String prefix", "prefix", "the prefix of every file the task writes")
    add("Int cpu = 1", "cpu", "cores for the task and for --threads")
    add('String memory = "4 GiB"', "memory", "memory of the task")
    if verb.reference or own is not None:
        main_required = own.required if own is not None else verb.reference_required
        main = input_name(own) if own is not None else "reference"
        add(f"File{'' if main_required else '?'} {main}", main, "the reference FASTA")
        add(
            f"File{'' if main_required else '?'} reference_fai",
            "reference_fai",
            "the .fai index of the reference",
        )
        add(
            "File? reference_dict",
            "reference_dict",
            "the .dict of the reference, linked beside the FASTA",
        )
    if verb.name == "chain":
        add(
            "String steps",
            "steps",
            "the steps of the chain as words (no option, no path): insert-size mark-duplicates",
        )
        add(
            "File? manifest",
            "manifest",
            "an earlier run's manifest, staged as PREFIX.manifest.json with --resume; in a new task directory every step reruns, because the manifest names the earlier run's directory",
        )
    for i in verb.inputs:
        if i.required or i is own:
            continue
        text = (
            f"input files for {i.flag}, in pairs: baits then targets, for each run"
            if (verb.name, i.id) in PAIRED
            else f"input file for {i.flag}"
        )
        add(f"{wtype(i, False)} {input_name(i)}", input_name(i), text)
    for o in settable(verb):
        add(f"{opt_type(o)} {wid(o.id)}", wid(o.id), o.help or o.flag)
    for o in verb.outputs:
        if o.flag and o.optional:
            add(f"Boolean? want_{o.id}", f"want_{o.id}", f"write {o.flag}")
    names = [n for _, n, _ in inputs]
    clash = {n for n in names if names.count(n) > 1}
    if clash:
        raise ValueError(f"wdl: {verb.name} declares {sorted(clash)} twice")
    codes = sorted({0, 10, 11, *verb.ok_codes})
    out = output_lines(verb, set(names))
    out_names = [ln.split(" = ")[0].split()[-1] for ln in out]
    shared_names = set(names) & set(out_names)
    if shared_names:
        raise ValueError(
            f"wdl: {verb.name} has an input and an output named {sorted(shared_names)}"
        )
    lines = [
        f"task {task_name(verb.name)} {{",
        "  meta {",
        f"    description: {string(verb.summary)}",
        "    outputs: {",
    ]
    docs = output_docs(verb, out)
    lines += [
        f"      {n}: {string(d)}{',' if k < len(docs) - 1 else ''}"
        for k, (n, d) in enumerate(docs)
    ]
    lines += ["    }", "  }", "  parameter_meta {"]
    for _, name, text in inputs:
        lines.append(f"    {name}: {string(text)}")
    lines += [
        "  }",
        "  input {",
        *[f"    {d}" for d, _, _ in inputs],
        "  }",
        "  command <<<",
    ]
    lines += ["    " + ln for ln in command(verb, source)]
    lines += [
        "  >>>",
        "  output {",
        *[f"    {ln}" for ln in out],
        "  }",
        "  runtime {",
        "    cpu: cpu",
        "    memory: memory",
        f"    returnCodes: [{', '.join(str(c) for c in codes)}]",
        "  }",
        "}",
    ]
    return lines


def group_file(model: Model, group: str) -> str:
    names = model.groups[group]
    TASKS.clear()
    TASKS.update(task_name(n) for n in names)
    text = [
        header(model, "#"),
        f"# BAMmetrics {group} group: {', '.join(names)}.",
        *[ln.format(version=model.version) for ln in CONTAINER_NOTE],
        "# Exit codes 10 and 11 (a verdict that warns or fails) pass; set `fail_on` where a task has it to make them fail the task.",
        "version 1.1",
        "",
    ]
    for n, name in enumerate(names):
        text += task(model, model.verbs[name])
        text.append("")
    return "\n".join(text).rstrip("\n") + "\n"


def generate(model: Model) -> dict[str, str]:
    return {
        f"{BASE}/bammetrics_{g.replace('-', '_')}.wdl": group_file(model, g)
        for g in model.groups
    }
