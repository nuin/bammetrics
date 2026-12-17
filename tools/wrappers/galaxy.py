"""Galaxy tools: one XML per verb group, with a macros file and a test-data directory.

Each bammetrics_<group>.xml has a `verb` select inside a conditional, one <when> per verb of
the group holding that verb's typed options, and outputs filtered by the chosen verb. The
reference is three optional data inputs (FASTA, .fai, .dict) linked as ref.fa, ref.fa.fai and
ref.dict in the job. test-data/ holds symbolic links to tests/data, made by `links`.

Galaxy's <stdio> holds for the whole group, so it fails every nonzero exit code, and each verb
accepts its own codes in the command (`exit_lines`): 10 and 11 unless `fail_on` is set, 1 for a
compare verb, 100 for check-terminator-block. The chain `steps` text reaches the command unquoted,
so a validator lets through only step words and `+` (`STEP_WORDS`).
"""

from __future__ import annotations

from xml.sax.saxutils import escape, quoteattr

from .common import Model, Option, Verb, header
from .nextflow import FIXTURES

BASE = "galaxy"
PROFILE = "24.2"
RES = "res"  # the directory a verb that writes a family of files writes into, collected whole
DATA_FORMATS = {
    "bam": "bam,cram,sam",
    "vcf": "vcf,vcf_bgzip",
    "fasta": "fasta",
    "interval": "interval,bed,tabular,txt",
    "text": "txt,tabular,data",
    "metrics": "tabular,txt",
    "prefix": "data",
}
OUT_FORMATS = {
    "metrics": "tabular",
    "bam": "bam",
    "index": "bai",
    "vcf": "vcf",
    "interval": "interval",
    "bed": "bed",
    "text": "txt",
    "manifest": "json",
}
# The chain steps: words of lower-case letters, digits and `-` that start with a letter or a
# digit, and `+`. No option (a word starting with `-`), no path (`/`, `.`).
STEP_WORDS = r"^[a-z0-9][a-z0-9-]*( +(\+|[a-z0-9][a-z0-9-]*))*$"
FTYPES = {".bam": "bam", ".vcf": "vcf", ".bed": "bed", ".dict": "txt", ".txt": "txt"}

# The test of each group: the verb, its inputs (file names under tests/data) and the text its
# first output must hold (a column name; a binary file is checked by size).
TESTS = {
    "metrics": {
        "verb": "insert-size",
        "out": "insert_size_metrics",
        "text": "MEDIAN_INSERT_SIZE",
    },
    "duplicates": {"verb": "mark-duplicates", "out": "metrics_file", "text": "LIBRARY"},
    "sort-and-edit": {"verb": "sort-sam", "out": "bam", "text": None},
    "split-and-merge": {
        "verb": "split-sam-by-library",
        "out": "all",
        "element": "lib1.bam",
        "text": None,
    },
    "intervals": {
        "verb": "bed-to-interval-list",
        "out": "interval_list",
        "text": "@HD",
    },
    "vcf": {
        "verb": "variant-calling",
        "out": "variant_calling_detail_metrics",
        "text": "SAMPLE_ALIAS",
    },
    "formats": {
        "verb": "accumulate-quality-yield",
        "out": "quality_yield_metrics",
        "text": "TOTAL_READS",
    },
    "checks": {
        "verb": "check-terminator-block",
        "main": ["insert_size.bam"],
        "args": "",
        "out": "terminator_txt",
        "text": "HAS_TERMINATOR_BLOCK",
    },
    "chain": {
        "verb": "chain",
        "out": "all",
        "element": "out.insert_size_metrics",
        "text": "MEDIAN_INSERT_SIZE",
    },
    "doctor": {"verb": "doctor", "out": "report", "text": "BAM"},
    "qc": {
        "verb": "qc",
        "out": "all",
        "element": "out.verdict.json",
        "text": "bammetrics.verdict/1",
    },
    "report": {
        "verb": "report",
        "out": "all",
        "element": "in_dir.verdict.json",
        "text": "bammetrics.verdict/1",
        "main": [
            "picard/NA12878/NA12878.alignment_summary_metrics",
            "picard/NA12878/NA12878.insert_size_metrics",
        ],
        "args": "",
    },
}


def tool_id(group: str) -> str:
    return "bammetrics_" + group.replace("-", "_")


def snake(name: str) -> str:
    return name.replace("-", "_")


def label(text: str) -> str:
    return text.replace("_", " ").strip().capitalize()


def suffix(pattern: str) -> str:
    return pattern.removeprefix("{prefix}")


def out_name(verb: Verb, oid: str) -> str:
    return f"{snake(verb.name)}__{oid}"


def family(verb: Verb) -> str:
    """How the verb's files are collected: glob (a pattern with `*`), dir, or declared (one data each)."""
    if any("*" in o.pattern for o in verb.outputs):
        return "glob"
    return "dir" if verb.output_mode == "dir" else "declared"


def stage_dir(verb: Verb) -> bool:
    return verb.input_kind == "DIR"


def data_format(role: str) -> str:
    return DATA_FORMATS[role]


def param_input(verb: Verb, i) -> str:
    pid = "i_" + i.id
    opt = ' optional="true"' if not i.required else ""
    multi = ' multiple="true"' if i.repeated else ""
    if i.positional and i.id == "input" and stage_dir(verb):
        multi = ' multiple="true"'
    what = "Input" if i.positional else label(i.id)
    return f'<param name="{pid}" type="data" format="{data_format(i.role)}"{opt}{multi} label={quoteattr(what)}/>'


def param_option(o: Option) -> list[str]:
    pid = "o_" + o.id
    lab = quoteattr(label(o.id))
    help_ = quoteattr(o.help) if o.help else quoteattr(o.flag)
    if o.type == "bool":
        return [
            f'<param name="{pid}" type="boolean" truevalue="{o.flag}" falsevalue="" checked="false" label={lab} help={help_}/>'
        ]
    kind = {"int": "integer", "float": "float", "text": "text"}[o.type]
    if o.repeated:
        return [
            f'<repeat name="{pid}" title={lab}>',
            f'    <param name="value" type="{kind}" label={lab} help={help_}/>',
            "</repeat>",
        ]
    optional = "" if o.required else ' optional="true"'
    return [f'<param name="{pid}" type="{kind}"{optional} label={lab} help={help_}/>']


def want_param(verb: Verb, o) -> str:
    return (
        f'<param name="want_{o.id}" type="boolean" truevalue="{o.flag} out{suffix(o.pattern)}" falsevalue="" '
        f'checked="false" label={quoteattr("Write " + label(o.id))}/>'
    )


def options_of(verb: Verb) -> list[Option]:
    """The options a param carries. A chain has no --resume: a Galaxy job starts in a new
    directory, where an earlier run's manifest skips no step."""
    return [o for o in verb.options if not (verb.name == "chain" and o.id == "resume")]


def exit_lines(verb: Verb) -> list[str]:
    """The shell after the verb that accepts its ok codes; every other nonzero code stays fatal."""
    accepted = [c for c in verb.ok_codes if c != 0]
    static = [c for c in accepted if c not in (10, 11)]

    def accept(codes: list[int]) -> str:
        return (
            "    || { rc=\\$?; case \\$rc in "
            + "|".join(map(str, codes))
            + ") ;; *) exit \\$rc;; esac; }"
        )

    gated = any(o.id == "fail_on" for o in verb.options) and len(static) < len(accepted)
    if not gated:
        return [accept(accepted)] if accepted else []
    lines = ["#if str($verb_cond.o_fail_on) in ('', 'None')", accept(accepted)]
    if static:
        lines += ["#else", accept(static)]
    return lines + ["#end if"]


def when_block(verb: Verb) -> list[str]:
    lines = [f'<when value="{verb.name}">']
    for i in verb.inputs:
        lines.append("    " + param_input(verb, i))
    if verb.name == "chain":
        lines += [
            '    <param name="steps" type="text" label="Steps" help="The steps of the chain in the short grammar, for example mark-duplicates insert-size: step words and +, no option and no path">',
            f'        <validator type="regex" message="step words (a-z, 0-9, -) and + only">{escape(STEP_WORDS)}</validator>',
            "    </param>",
        ]
    for o in options_of(verb):
        lines += ["    " + ln for ln in param_option(o)]
    for o in verb.outputs:
        if o.flag and o.optional:
            lines.append("    " + want_param(verb, o))
    lines.append("</when>")
    return lines


def command_lines(verb: Verb) -> list[str]:
    vc = "$verb_cond"
    pad = "    "
    out = [f"#if {vc}.verb == '{verb.name}'"]

    def add(line: str) -> None:
        out.append(pad + line)

    for key, value in sorted(verb.env.items()):
        add(f"export {key}={value} &&")
    fam = family(verb)
    if fam == "glob":
        add(f"mkdir -p {RES} &&")
    main = [o for o in verb.outputs if not o.flag]
    if stage_dir(verb):
        add("mkdir in_dir &&")
        out.append(f"{pad}#for $n, $f in enumerate({vc}.i_input)")
        add("    ln -s '$f' in_dir/m${n}.txt &&")
        out.append(f"{pad}#end for")
    add(f"bammetrics {verb.name}")
    positional = [i for i in verb.inputs if i.positional]
    lead = None  # the input a verb with no positional input takes as its first required flag
    if stage_dir(verb):
        add("    in_dir")
    elif positional:
        if positional[0].repeated:
            out.append(f"{pad}    #for $f in {vc}.i_input")
            add(
                ("        --input " if verb.name not in PLAIN_VERBS else "        ")
                + "'$f'"
            )
            out.append(f"{pad}    #end for")
        else:
            add(f"    '{vc}.i_input'")
    else:
        required = [i for i in verb.inputs if i.required]
        if required:
            lead = required[0]
            add(f"    {lead.flag} '{vc}.i_{lead.id}'")
    if verb.name == "chain":
        add(f"    {vc}.steps")
    for i in verb.inputs:
        if i.positional or i is lead:
            continue
        if i.repeated:
            guard = "" if i.required else f"{pad}    #if {vc}.i_{i.id}"
            if guard:
                out.append(guard)
            out.append(f"{pad}    #for $f in {vc}.i_{i.id}")
            add(f"        {i.flag} '$f'")
            out.append(f"{pad}    #end for")
            if guard:
                out.append(f"{pad}    #end if")
        elif i.required:
            add(f"    {i.flag} '{vc}.i_{i.id}'")
        else:
            out.append(f"{pad}    #if {vc}.i_{i.id}")
            add(f"        {i.flag} '{vc}.i_{i.id}'")
            out.append(f"{pad}    #end if")
    if verb.reference:
        out.append(f"{pad}    #if $reference_fasta")
        add("        -R ref.fa")
        out.append(f"{pad}    #end if")
    if verb.no_config:
        add("    --no-config")
    if verb.threads:
        add("    --threads \\${GALAXY_SLOTS:-1}")
    if verb.tmp_dir:
        add("    --tmp-dir .")
    if fam == "glob":
        add(f"    -o {RES}/out")
    elif verb.output_mode == "prefix":
        add("    -o out")
    elif fam == "dir":
        add("    -o out.d")
    elif verb.output_mode == "file":
        add(f"    -o out{suffix(main[0].pattern)}")
    for o in verb.outputs:
        if o.flag and not o.optional:
            add(f"    {o.flag} out{suffix(o.pattern)}")
        elif o.flag:
            add(f"    {vc}.want_{o.id}")
    for o in options_of(verb):
        pid = f"{vc}.o_{o.id}"
        if o.type == "bool":
            add(f"    {pid}")
        elif o.repeated:
            out.append(f"{pad}    #for $r in {pid}")
            add(f"        {o.flag} '$r.value'")
            out.append(f"{pad}    #end for")
        elif o.required:
            add(f"    {o.flag} '{pid}'")
        else:
            out.append(f"{pad}    #if str({pid}) not in ('', 'None')")
            add(f"        {o.flag} '{pid}'")
            out.append(f"{pad}    #end if")
    if verb.output_mode == "stdout":
        add(f"    > out{suffix(main[0].pattern)}")
    out += [pad + ln for ln in exit_lines(verb)]
    return out


PLAIN_VERBS = {"chain", "doctor", "qc", "plan", "report", "check", "convert"}


def output_lines(model: Model, group: str) -> list[str]:
    lines: list[str] = []
    for name in model.groups[group]:
        verb = model.verbs[name]
        flt = f"<filter>verb_cond['verb'] == '{verb.name}'</filter>"
        fam = family(verb)
        lab = quoteattr(f"${{tool.name}} on ${{on_string}}: {verb.name}")
        if fam in ("glob", "dir"):
            where = RES if fam == "glob" else "out.d"
            lines += [
                f'<collection name="{out_name(verb, "all")}" type="list" label={lab}>',
                f"    {flt}",
                f'    <discover_datasets pattern="(?P&lt;designation&gt;.+)" directory="{where}" recurse="true" ext="data"/>',
                "</collection>",
            ]
            continue
        for o in verb.outputs:
            if o.optional and not o.flag:
                continue
            fmt = OUT_FORMATS[o.kind]
            if o.pattern.endswith(".vcf.gz"):
                fmt = "vcf_bgzip"
            path = f"out{suffix(o.pattern)}"
            lines += [
                f'<data name="{out_name(verb, o.id)}" format="{fmt}" from_work_dir="{path}" label={quoteattr(f"${{tool.name}} on ${{on_string}}: {verb.name} {o.id}")}>'
            ]
            cond = f"verb_cond['verb'] == '{verb.name}'"
            if o.flag and o.optional:
                cond += f" and verb_cond['want_{o.id}']"
            lines += [f"    <filter>{escape(cond)}</filter>", "</data>"]
    return lines


def test_inputs(model: Model, group: str) -> tuple[Verb, list[str], list[str]]:
    """The conditional's params of the group's test, and the data files it links."""
    t = TESTS[group]
    fx = FIXTURES[group]
    verb = model.verbs[t["verb"]]
    main = t.get("main", fx["main"])
    args = t.get("args", fx["args"]).split()
    extra = fx["extra"] if "main" not in t else []
    files: list[str] = []
    params = [f'<param name="verb" value="{verb.name}"/>']

    def data(pid: str, paths: list[str]) -> str:
        names = [p.split("/")[-1] for p in paths]
        files.extend(paths)
        ext = FTYPES.get(
            "." + names[0].rsplit(".", 1)[-1],
            "tabular" if group in ("report", "formats") else "txt",
        )
        value = ",".join(names)
        return f'<param name="{pid}" value="{value}" ftype="{ext}"/>'

    params.append(data("i_input", main))
    n = 0
    flags = {i.flag: i for i in verb.inputs if not i.positional}
    options = {o.flag: o for o in verb.options}
    while n < len(args):
        a = args[n]
        if a in flags:
            want = [p for p in extra if p.split("/")[-1] == args[n + 1]] or [
                args[n + 1]
            ]
            params.append(data("i_" + flags[a].id, want))
            n += 2
        elif a in options and options[a].type != "bool":
            params.append(f'<param name="o_{options[a].id}" value="{args[n + 1]}"/>')
            n += 2
        else:
            n += 1
    if verb.name == "chain":
        params.append(f'<param name="steps" value="{fx["steps"]}"/>')
    return verb, params, files


def test_block(model: Model, group: str) -> tuple[list[str], list[str]]:
    t = TESTS[group]
    verb, params, files = test_inputs(model, group)
    shown = (
        1
        if family(verb) != "declared"
        else sum(1 for o in verb.outputs if not o.optional)
    )
    lines = [
        "<tests>",
        f'    <test expect_num_outputs="{shown}">',
        '        <conditional name="verb_cond">',
    ]
    lines += ["            " + p for p in params]
    lines.append("        </conditional>")
    name = out_name(verb, t["out"])
    check = (
        f"<has_text text={quoteattr(t['text'])}/>"
        if t["text"]
        else '<has_size min="100"/>'
    )
    if t["out"] == "all":
        lines += [
            f'        <output_collection name="{name}" type="list">',
            f'            <element name="{t["element"]}"><assert_contents>{check}</assert_contents></element>',
            "        </output_collection>",
        ]
    else:
        lines.append(
            f'        <output name="{name}"><assert_contents>{check}</assert_contents></output>'
        )
    lines += ["    </test>", "</tests>"]
    return lines, files


def tool_xml(model: Model, group: str) -> tuple[str, list[str]]:
    verbs = [model.verbs[n] for n in model.groups[group]]
    has_reference = any(v.reference for v in verbs)
    cmd: list[str] = []
    if has_reference:
        cmd += [
            "#if $reference_fasta",
            "    ln -s '$reference_fasta' ref.fa &&",
            "    #if $reference_fai",
            "        ln -s '$reference_fai' ref.fa.fai &&",
            "    #end if",
            "    #if $reference_dict",
            "        ln -s '$reference_dict' ref.dict &&",
            "    #end if",
            "#end if",
        ]
    for v in verbs:
        cmd += command_lines(v)
    # one if/elif chain: turn each later "#if" of a verb into "#elif"
    chain: list[str] = []
    first = True
    for ln in cmd:
        if ln.startswith("#if $verb_cond.verb =="):
            chain.append(ln if first else ln.replace("#if", "#elif", 1))
            first = False
        elif ln:
            chain.append(ln)
    chain.append("#end if")
    tests, files = test_block(model, group)
    verb_options = [
        f'<option value="{v.name}">{escape(v.name)}</option>' for v in verbs
    ]
    help_items = "\n".join(f"* **{v.name}**: {v.summary}" for v in verbs)
    xml = [
        '<?xml version="1.0"?>',
        f"<!-- {header(model, '', '')[1:].strip()} -->",
        f'<tool id="{tool_id(group)}" name={quoteattr("BAMmetrics " + group)} profile="{PROFILE}" version="@TOOL_VERSION@+galaxy0">',
        f"    <description>{escape('the ' + group + ' verbs')}</description>",
        "    <macros>",
        "        <import>macros.xml</import>",
        "    </macros>",
        '    <expand macro="requirements"/>',
        '    <expand macro="stdio"/>',
        "    <version_command>bammetrics --version</version_command>",
        "    <command><![CDATA[",
        *["        " + ln for ln in chain],
        "    ]]></command>",
        "    <inputs>",
        *(['        <expand macro="reference_inputs"/>'] if has_reference else []),
        '        <conditional name="verb_cond">',
        '            <param name="verb" type="select" label="Verb">',
        *["                " + o for o in verb_options],
        "            </param>",
    ]
    for v in verbs:
        xml += ["            " + ln for ln in when_block(v)]
    xml += [
        "        </conditional>",
        "    </inputs>",
        "    <outputs>",
        *["        " + ln for ln in output_lines(model, group)],
        "    </outputs>",
        *["    " + ln for ln in tests],
        "    <help><![CDATA[",
        f"Runs one verb of the BAMmetrics {group} group, chosen in the select. The output is identical to Picard 3.5.0",
        "where the verb is a Picard tool. The verbs:",
        "",
        help_items,
        "",
        "A verb that writes a family of files returns them as one list. Exit codes 10 and 11 (a verdict that warns or fails)",
        "end the job well unless Fail on is set. A compare verb that finds files that differ (exit 1) and check-terminator-block",
        "on a defective BGZF terminator (exit 100) end it well too. Any other nonzero exit code fails the job.",
        "    ]]></help>",
        '    <expand macro="citations"/>',
        "</tool>",
        "",
    ]
    return "\n".join(xml), files


def macros_xml(model: Model) -> str:
    return "\n".join(
        [
            '<?xml version="1.0"?>',
            f"<!-- {header(model, '', '')[1:].strip()} -->",
            "<macros>",
            f'    <token name="@TOOL_VERSION@">{model.version}</token>',
            '    <xml name="requirements">',
            "        <requirements>",
            '            <requirement type="package" version="@TOOL_VERSION@">bammetrics</requirement>',
            "        </requirements>",
            "    </xml>",
            '    <xml name="reference_inputs">',
            '        <param name="reference_fasta" type="data" format="fasta" optional="true" label="Reference FASTA" help="Passed as -R to a verb that reads a reference; the index below is linked beside it"/>',
            '        <param name="reference_fai" type="data" format="tabular,txt" optional="true" label="Reference FASTA index (.fai)" help="Linked as ref.fa.fai"/>',
            '        <param name="reference_dict" type="data" format="txt,data" optional="true" label="Reference sequence dictionary (.dict)" help="Linked as ref.dict"/>',
            "    </xml>",
            '    <xml name="stdio">',
            "        <stdio>",
            '            <exit_code range=":-1" level="fatal"/>',
            '            <exit_code range="1:" level="fatal"/>',
            "        </stdio>",
            "    </xml>",
            '    <xml name="citations">',
            "        <citations>",
            '            <citation type="bibtex">@misc{bammetrics, title={BAMmetrics}, author={Nuin, Paulo}, year={2026}, url={https://github.com/nuin/bammetrics}}</citation>',
            "        </citations>",
            "    </xml>",
            "</macros>",
            "",
        ]
    )


def generate(model: Model) -> dict[str, str]:
    files = {f"{BASE}/macros.xml": macros_xml(model)}
    for group in model.groups:
        files[f"{BASE}/{tool_id(group)}.xml"] = tool_xml(model, group)[0]
    return files


def links(model: Model) -> dict[str, str]:
    """test-data/NAME -> a relative link to tests/data/FIXTURE, for each file a test stages."""
    found: dict[str, str] = {}
    for group in model.groups:
        for path in tool_xml(model, group)[1]:
            found[f"{BASE}/test-data/{path.split('/')[-1]}"] = (
                f"../../../tests/data/{path}"
            )
    return found
