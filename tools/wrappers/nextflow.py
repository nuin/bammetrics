"""Nextflow wrappers in the nf-core module layout: one module per verb group.

Each group is one process, BAMMETRICS_<GROUP>, with a `val verb` input and a Groovy
switch over the group's verbs that sets the verb's inputs, flags and -o value from
verbs.toml. nf-test files, a repo-level nf-core configuration and a stub pipeline that
calls every module once come with them. The snapshots (tests/main.nf.test.snap) are made
by nf-test and listed in integrations/GENERATED_ELSEWHERE.
"""

from __future__ import annotations

import json

from .common import Model, Verb, header

BASE = "nextflow/modules/bammetrics/bammetrics"
HOME = "https://github.com/nuin/bammetrics"
DYNAMIC_CODES = (10, 11)
PLAIN = {"chain", "doctor", "qc", "plan", "report", "check", "convert"}

# Which fixture each group's first verb runs on in its test and in the pipeline.
# main: the input (a list is staged as several files); extra: files staged as extra_inputs;
# args: ext.args of that run; steps: the chain's steps; label: nf-core resource label.
FIXTURES = {
    "metrics": {
        "verb": "insert-size",
        "main": ["insert_size.bam"],
        "extra": [],
        "args": "",
        "label": "process_low",
    },
    "duplicates": {
        "verb": "mark-duplicates",
        "main": ["markdup.bam"],
        "extra": [],
        "args": "",
        "label": "process_medium",
    },
    "sort-and-edit": {
        "verb": "sort-sam",
        "main": ["insert_size.bam"],
        "extra": [],
        "args": "--sort-order coordinate",
        "label": "process_medium",
    },
    "split-and-merge": {
        "verb": "split-sam-by-library",
        "main": ["markdup.bam"],
        "extra": [],
        "args": "",
        "label": "process_medium",
    },
    "intervals": {
        "verb": "bed-to-interval-list",
        "main": ["targets.bed"],
        "extra": ["chr1.dict"],
        "args": "--sequence-dictionary chr1.dict",
        "label": "process_single",
    },
    "vcf": {
        "verb": "variant-calling",
        "main": ["vcf_writer/calls.vcf"],
        "extra": ["vcf_writer/dbsnp.vcf"],
        "args": "--dbsnp dbsnp.vcf",
        "label": "process_low",
    },
    "formats": {
        "verb": "accumulate-quality-yield",
        "main": ["quality_yield_a.txt", "quality_yield_b.txt"],
        "extra": [],
        "args": "",
        "label": "process_single",
    },
    "checks": {
        "verb": "bam-index-stats",
        "main": ["insert_size.bam"],
        "extra": ["insert_size.bam.bai"],
        "args": "",
        "label": "process_single",
    },
    "chain": {
        "verb": "chain",
        "main": ["insert_size.bam"],
        "extra": [],
        "args": "",
        "steps": "insert-size",
        "label": "process_medium",
    },
    "doctor": {
        "verb": "doctor",
        "main": ["insert_size.bam"],
        "extra": [],
        "args": "",
        "label": "process_single",
    },
    "qc": {
        "verb": "qc",
        "main": ["insert_size.bam"],
        "extra": [],
        "args": "",
        "label": "process_medium",
    },
    "report": {
        "verb": "report",
        "main": ["picard/NA12878"],
        "extra": [],
        "args": "",
        "label": "process_single",
    },
}

EMITS = ("metrics", "bam", "bai", "vcf", "interval", "text", "manifest", "verdict")
KIND_EMIT = {
    "metrics": "metrics",
    "bam": "bam",
    "index": "bai",
    "vcf": "vcf",
    "interval": "interval",
    "bed": "interval",
    "text": "text",
    "manifest": "manifest",
}
EMIT_DESCRIPTION = {
    "metrics": "Picard-format metrics files",
    "bam": "Alignment files the verb wrote (BAM, SAM or CRAM)",
    "bai": "BAM index files",
    "vcf": "VCF files the verb wrote",
    "interval": "Interval lists and BED files the verb wrote",
    "text": "Text files, reports and directories of per-library or per-sample files",
    "manifest": "The run manifest (PREFIX.manifest.json)",
    "verdict": "The verdict file (PREFIX.verdict.json)",
}


def module_name(group: str) -> str:
    """nf-core lint refuses punctuation in a module name, so sort-and-edit is sortandedit."""
    return group.replace("-", "")


def process_name(group: str) -> str:
    return "BAMMETRICS_" + module_name(group).upper()


def suffix(pattern: str) -> str:
    return pattern.removeprefix("{prefix}")


def groovy(pattern: str) -> str:
    return pattern.replace("{prefix}", "${prefix}")


def emit_of(verb_output) -> str:
    if verb_output.id == "verdict":
        return "verdict"
    return KIND_EMIT[verb_output.kind]


def emit_globs(model: Model, group: str) -> dict[str, str]:
    """emit name -> the one glob that matches every file of that kind in the group."""
    found: dict[str, list[str]] = {}
    for name in model.groups[group]:
        for o in model.verbs[name].outputs:
            patterns = found.setdefault(emit_of(o), [])
            if suffix(o.pattern) not in patterns:
                patterns.append(suffix(o.pattern))
    globs = {}
    for emit in EMITS:
        if emit in found:
            parts = found[emit]
            globs[emit] = "${prefix}" + (
                parts[0] if len(parts) == 1 else "{" + ",".join(parts) + "}"
            )
    return globs


def ok_expression(verb: Verb) -> str:
    extra = [c for c in verb.ok_codes if c != 0]
    static = [str(c) for c in extra if c not in DYNAMIC_CODES]
    dynamic = [str(c) for c in extra if c in DYNAMIC_CODES]
    if not dynamic:
        return "'" + "|".join(static or ["-1"]) + "'"
    return (
        "failing ? '"
        + "|".join(static or ["-1"])
        + "' : '"
        + "|".join(static + dynamic)
        + "'"
    )


def input_line(verb: Verb) -> str:
    positional = [i for i in verb.inputs if i.positional]
    if positional:
        if verb.name in PLAIN:  # these take their inputs as positional arguments only
            return (
                "inputs = [input].flatten().join(' ')"
                if positional[0].repeated
                else 'inputs = "${input}"'
            )
        if positional[0].repeated:
            line = "[input].flatten().collect { f -> \"--input ${f}\" }.join(' ')"
            return "inputs = " + line
        return 'inputs = "${input}"'
    required = [i for i in verb.inputs if i.required]
    if required:
        return f'inputs = "{required[0].flag} ' + '${input}"'
    return "inputs = ''"


def case_lines(verb: Verb, first: bool) -> list[str]:
    """One branch of the verb chain. Nextflow's strict syntax has no switch, so it is if and else if."""
    pad = "        "
    lines = [f"    {'if' if first else '} else if'} (verb == '{verb.name}') {{"]
    if verb.name == "chain":
        lines.append(pad + 'inputs = "${input} ${steps}"')
    else:
        lines.append(pad + input_line(verb))
    flags = []
    if verb.threads:
        flags.append("--threads ${task.cpus}")
    if verb.tmp_dir:
        flags.append("--tmp-dir .")
    if verb.reference:
        flags.append("${reference}")
    if verb.no_config:
        flags.append("--no-config")
    if verb.name == "chain":
        flags.append("${resume}")
    lines.append(pad + 'flags = "' + " ".join(flags) + '"')
    main = [o for o in verb.outputs if not o.flag][0]
    if verb.output_mode == "prefix":
        lines.append(pad + 'output = "-o ${prefix}"')
    elif verb.output_mode == "stdout":
        lines.append(pad + 'redirect = "> ' + groovy(main.pattern) + '"')
    else:
        lines.append(pad + 'output = "-o ' + groovy(main.pattern) + '"')
    for o in verb.outputs:
        if not o.flag:
            continue
        if (
            not o.optional
        ):  # an optional file is asked for in ext.args, named as its glob
            lines.append(pad + 'output += " ' + o.flag + " " + groovy(o.pattern) + '"')
    for key, value in sorted(verb.env.items()):
        lines.append(pad + f"pre = 'export {key}={value}'")
    if ok_expression(verb) != "'-1'":
        lines.append(pad + "ok = " + ok_expression(verb))
    return lines


def stub_lines(model: Model, group: str) -> list[str]:
    first = model.verbs[model.groups[group][0]]
    lines = []
    for o in first.outputs:
        if o.optional:
            continue
        path = groovy(o.pattern).replace("*", "stub")
        lines.append(("mkdir -p " if o.pattern.endswith(".d") else "touch ") + path)
    return lines


def main_nf(model: Model, group: str) -> str:
    name = process_name(group)
    verbs = [model.verbs[v] for v in model.groups[group]]
    fx = FIXTURES[group]
    chain = group == "chain"
    inputs = ["tuple val(meta), path(input)", "val verb"]
    if chain:
        inputs.append("val steps")
    inputs += [
        "tuple val(meta2), path(fasta), path(fai), path(dict)",
        "path(extra_inputs)",
    ]
    if chain:
        inputs.append("path(manifest)")
    out = [
        f'tuple val(meta), path("{glob}"), emit: {emit}, optional: true'
        for emit, glob in emit_globs(model, group).items()
    ]
    out.append(
        "tuple val(\"${task.process}\"), val('bammetrics'), "
        "eval(\"bammetrics --version | sed 's/^bammetrics //'\"), topic: versions, emit: versions_bammetrics"
    )
    verb_names = ", ".join(v.name for v in verbs)
    cases = [line for n, v in enumerate(verbs) for line in case_lines(v, n == 0)]
    stub = stub_lines(model, group)
    text = [
        header(model, "//"),
        f"process {name} {{",
        '    tag "${meta.id}"',
        f"    label '{fx['label']}'",
        "",
        '    conda "${moduleDir}/environment.yml"',
        "    container \"${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container",
        f"        ? 'https://depot.galaxyproject.org/singularity/bammetrics:{model.version}--hdfd78af_0'",
        f"        : 'quay.io/biocontainers/bammetrics:{model.version}--hdfd78af_0'}}\"",
        "",
        "    input:",
        *["    " + i for i in inputs],
        "",
        "    output:",
        *["    " + o for o in out],
        "",
        "    when:",
        "    task.ext.when == null || task.ext.when",
        "",
        "    script:",
        "    def args = task.ext.args ?: ''",
        "    def failing = args.contains('--fail-on')",
        '    prefix = task.ext.prefix ?: "${meta.id}"',
        "    def reference = fasta ? \"-R ${fasta}\" : ''",
    ]
    if chain:
        text.append("    def resume = manifest ? '--resume' : ''")
    text += [
        "    def inputs = ''",
        "    def flags = ''",
        "    def output = ''",
        "    def redirect = ''",
        "    def pre = ''",
        "    def ok = '-1'",
        *cases,
        "    } else {",
        f"        error \"{name}: verb '${{verb}}' is not in this group; one of: {verb_names}\"",
        "    }",
        '    """',
        "    ${pre}",
        "    bammetrics ${verb} ${inputs} ${flags} ${output} ${args} ${redirect} \\\\",
        "        || { rc=\\$?; case \\$rc in ${ok}) ;; *) exit \\$rc;; esac; }",
        '    """',
        "",
        "    stub:",
        '    prefix = task.ext.prefix ?: "${meta.id}"',
        '    """',
        *["    " + s for s in stub],
        '    """',
        "}",
        "",
    ]
    return "\n".join(text)


def yaml_str(s: str) -> str:
    return json.dumps(s)


def tuple_input(items: list[tuple[str, str, str, str]]) -> list[str]:
    lines = []
    for n, (key, kind, desc, pattern) in enumerate(items):
        lines.append(("  - - " if n == 0 else "    - ") + key + ":")
        lines.append(f"        type: {kind}")
        lines.append(f"        description: {yaml_str(desc)}")
        if pattern:
            lines.append(f"        pattern: {yaml_str(pattern)}")
            lines.append("        ontologies: []")
    return lines


def meta_yml(model: Model, group: str) -> str:
    verbs = [model.verbs[v] for v in model.groups[group]]
    chain = group == "chain"
    meta_map = "Groovy Map containing sample information. e.g. `[ id:'sample1' ]`"
    first = verbs[0]
    description = (
        f"Run one BAMmetrics verb of the {group} group (the first is `{first.name}`: {first.summary}). "
        "Options go in ext.args. Exit codes 10 and 11 count as success unless ext.args holds --fail-on. "
        "A file a verb writes only when asked (for example a per-target coverage file) is declared as an optional output "
        "and is named by ext.args as the module's glob says."
    )
    lines = [
        header(model, "#"),
        "# yaml-language-server: $schema=https://raw.githubusercontent.com/nf-core/modules/master/modules/meta-schema.json",
        f"name: {yaml_str('bammetrics_' + module_name(group))}",
        f"description: {yaml_str(description)}",
        "keywords:",
        "  - bam",
        "  - qc",
        "  - bammetrics",
        *([] if group in ("qc", "chain", "doctor", "report") else [f"  - {group}"]),
        "tools:",
        '  - "bammetrics":',
        '      description: "Picard BAM QC metrics reimplemented in Rust, one binary"',
        f"      homepage: {yaml_str(HOME)}",
        f"      documentation: {yaml_str(HOME)}",
        f"      tool_dev_url: {yaml_str(HOME)}",
        '      licence: ["MIT"]',
        '      identifier: ""',
        "",
        "input:",
    ]
    lines += tuple_input(
        [
            ("meta", "map", meta_map, ""),
            (
                "input",
                "file",
                "The input the verb reads (BAM, CRAM, SAM, VCF or a metrics file or directory, by verb); "
                "several files for a verb that takes several inputs",
                "*",
            ),
        ]
    )
    verb_text = "\n".join(f"        - `{v.name}`: {v.summary}" for v in verbs)
    lines += [
        "  - verb:",
        "      type: string",
        "      description: |",
        "        The BAMmetrics verb to run. One of:",
        verb_text,
    ]
    if chain:
        lines += [
            "  - steps:",
            "      type: string",
            "      description: The steps of the chain in the short grammar, for example `mark-duplicates insert-size`",
        ]
    lines += tuple_input(
        [
            (
                "meta2",
                "map",
                "Groovy Map containing reference information. e.g. `[ id:'genome' ]`",
                "",
            ),
            (
                "fasta",
                "file",
                "Reference FASTA for a verb that takes one (`-R`); `[]` when unused",
                "*.{fa,fasta,fna}",
            ),
            (
                "fai",
                "file",
                "Index of the FASTA, staged beside it; `[]` when unused",
                "*.fai",
            ),
            (
                "dict",
                "file",
                "Sequence dictionary of the FASTA, staged beside it; `[]` when unused",
                "*.dict",
            ),
        ]
    )
    lines += [
        "  - extra_inputs:",
        "      type: file",
        "      description: Further files a verb names in `ext.args` (an interval list, a dbSNP VCF, a BAM index); `[]` when unused",
        '      pattern: "*"',
        "      ontologies: []",
    ]
    if chain:
        lines += [
            "  - manifest:",
            "      type: file",
            "      description: The manifest of an earlier run; its presence adds `--resume`, `[]` otherwise",
            '      pattern: "*.manifest.json"',
            "      ontologies: []",
        ]
    lines.append("output:")
    for emit, glob in emit_globs(model, group).items():
        lines += [
            f"  {emit}:",
            "    - - meta:",
            "          type: map",
            f"          description: {yaml_str(meta_map)}",
            f"      - {yaml_str(glob)}:",
            "          type: file",
            f"          description: {yaml_str(EMIT_DESCRIPTION[emit])}",
            f"          pattern: {yaml_str('*')}",
            "          ontologies: []",
        ]
    version_entries = [
        ("${task.process}", "The process the versions were collected from"),
        ("bammetrics", "The tool name"),
        (
            "bammetrics --version | sed 's/^bammetrics //'",
            "The command used to generate the version of the tool",
        ),
    ]
    for top in ("  versions_bammetrics:", "topics:\n  versions:"):
        lines.append(top)
        for n, (key, desc) in enumerate(version_entries):
            lines.append(("    - - " if n == 0 else "      - ") + yaml_str(key) + ":")
            lines.append("          type: string")
            lines.append(f"          description: {yaml_str(desc)}")
    lines += ["authors:", '  - "@nuin"', "maintainers:", '  - "@nuin"', ""]
    return "\n".join(lines)


def environment_yml(model: Model) -> str:
    return "\n".join(
        [
            header(model, "#"),
            "# yaml-language-server: $schema=https://raw.githubusercontent.com/nf-core/modules/master/modules/environment-schema.json",
            "channels:",
            "  - conda-forge",
            "  - bioconda",
            "dependencies:",
            f"  - bioconda::bammetrics={model.version}",
            "",
        ]
    )


def data_file(name: str) -> str:
    return (
        "${System.getenv('BAMMETRICS_TEST_DATA') ?: projectDir + '/../../tests/data'}/"
        + name
    )


def file_expr(name: str, base: str) -> str:
    return f'file("{base}/{name}", checkIfExists: true)'


def input_expr(names: list[str], base: str) -> str:
    one = [file_expr(n, base) for n in names]
    return one[0] if len(one) == 1 else "[ " + ", ".join(one) + " ]"


def test_file(model: Model, group: str) -> str:
    name = process_name(group)
    fx = FIXTURES[group]
    chain = group == "chain"
    base = (
        "${System.getenv('BAMMETRICS_TEST_DATA') ?: projectDir + '/../../tests/data'}"
    )
    extra = (
        "[ " + ", ".join(file_expr(n, base) for n in fx["extra"]) + " ]"
        if fx["extra"]
        else "[]"
    )
    body = [
        "                input[0] = [",
        "                    [ id:'test' ],",
        f"                    {input_expr(fx['main'], base)}",
        "                ]",
        f"                input[1] = '{fx['verb']}'",
    ]
    n = 2
    if chain:
        body.append(f"                input[2] = '{fx['steps']}'")
        n = 3
    body += [
        f"                input[{n}] = [[], [], [], []]",
        f"                input[{n + 1}] = {extra}",
    ]
    if chain:
        body.append(f"                input[{n + 2}] = []")
    when = "\n".join(body)
    snap = """                { assert snapshot(
                    process.out.findAll { key, val -> !key.isNumber() && !key.startsWith('versions') }.collectEntries { key, val ->
                        [ key, val.collect { item -> [ item[1] ].flatten().collect { f -> file(f).name }.sort() } ]
                    },
                    process.out.findAll { key, val -> key.startsWith('versions') }
                ).match() }"""

    def test(title: str, options: str) -> str:
        return f"""    test("{fx["verb"]} - {title}") {{
{options}
        when {{
            process {{
                \"\"\"
{when}
                \"\"\"
            }}
        }}

        then {{
            assert process.success
            assertAll(
{snap}
            )
        }}
    }}
"""

    return "\n".join(
        [
            header(model, "//"),
            "nextflow_process {",
            "",
            f'    name "Test Process {name}"',
            '    script "../main.nf"',
            f'    process "{name}"',
            '    config "./nextflow.config"',
            "",
            '    tag "modules"',
            '    tag "modules_bammetrics"',
            '    tag "bammetrics"',
            f'    tag "bammetrics/{module_name(group)}"',
            "",
            test("bam", ""),
            test("stub", '        options "-stub"\n'),
            "}",
            "",
        ]
    )


def module_config(model: Model, group: str) -> str:
    args = FIXTURES[group]["args"]
    return "\n".join(
        [
            header(model, "//"),
            "process {",
            f"    withName: '{process_name(group)}' {{",
            f"        ext.args = {json.dumps(args)}",
            "    }",
            "}",
            "",
        ]
    )


def pipeline(model: Model) -> tuple[str, str]:
    base = "${System.getenv('BAMMETRICS_TEST_DATA') ?: projectDir + '/../../../../tests/data'}"
    inc, calls, conf = [], [], []
    for group in model.groups:
        fx = FIXTURES[group]
        name = process_name(group)
        inc.append(
            f"include {{ {name} }} from '../../modules/bammetrics/bammetrics/{module_name(group)}/main.nf'"
        )
        chain = group == "chain"
        extra = (
            "[ " + ", ".join(file_expr(n, base) for n in fx["extra"]) + " ]"
            if fx["extra"]
            else "[]"
        )
        args = [
            f"channel.of([ [ id:'{group}' ], {input_expr(fx['main'], base)} ])",
            f"'{fx['verb']}'",
        ]
        if chain:
            args.append(f"'{fx['steps']}'")
        args += ["[[], [], [], []]", extra]
        if chain:
            args.append("[]")
        calls.append(f"    {name}(" + ", ".join(args) + ")")
        conf += [
            f"    withName: '{name}' {{",
            f"        ext.args = {json.dumps(fx['args'])}",
            "    }",
        ]
    main = "\n".join(
        [
            header(model, "//"),
            "// Calls every module once on a fixture: `nextflow run main.nf -stub`, or without -stub for a real run.",
            "// BAMMETRICS_TEST_DATA names the tests/data directory of the BAMmetrics repository.",
            *inc,
            "",
            "workflow {",
            *calls,
            "}",
            "",
        ]
    )
    config = "\n".join([header(model, "//"), "process {", *conf, "}", ""])
    return main, config


NF_CORE = "repository_type: modules\norg_path: bammetrics\n"

ROOT_TEST_CONFIG = """config {
    // location for all nf-tests
    testsDir = "."

    // nf-test directory including temporary files for each test
    workDir = System.getenv("NFT_WORKDIR") ?: ".nf-test"

    // location of an optional nextflow.config file specific for executing tests
    configFile = "tests/config/nf-test.config"

    // run all test with the defined docker profile from the main nextflow.config
    profile = ""
}
"""

TESTS_CONFIG = """params {
    publish_dir_mode                  = "copy"
    singularity_pull_docker_container = false
}

aws.client.anonymous = true

nextflow.enable.strict = true

process {
    cpus   = 4
    memory = '15.GB'
    time   = '2.h'
}

profiles {
    conda {
        conda.enabled           = true
        conda.channels          = ['conda-forge', 'bioconda']
        apptainer.enabled       = false
    }
    docker {
        docker.enabled          = true
        docker.runOptions       = '-u $(id -u):$(id -g)'
    }
    singularity {
        singularity.enabled     = true
        singularity.autoMounts  = true
    }
    apptainer {
        apptainer.enabled       = true
        apptainer.autoMounts    = true
    }
}

docker.registry      = 'quay.io'
singularity.registry = 'quay.io'

manifest {
    nextflowVersion = '!>=24.10.2'
}
"""


def generate(model: Model) -> dict[str, str]:
    files = {
        "nextflow/.nf-core.yml": header(model, "#") + "\n" + NF_CORE,
        "nextflow/nf-test.config": header(model, "//") + "\n" + ROOT_TEST_CONFIG,
        "nextflow/tests/config/nf-test.config": header(model, "//")
        + "\n"
        + TESTS_CONFIG,
    }
    for group in model.groups:
        d = f"{BASE}/{module_name(group)}"
        files[f"{d}/main.nf"] = main_nf(model, group)
        files[f"{d}/meta.yml"] = meta_yml(model, group)
        files[f"{d}/environment.yml"] = environment_yml(model)
        files[f"{d}/tests/main.nf.test"] = test_file(model, group)
        files[f"{d}/tests/nextflow.config"] = module_config(model, group)
    main, config = pipeline(model)
    files["nextflow/tests/pipeline/main.nf"] = main
    files["nextflow/tests/pipeline/nextflow.config"] = config
    return files
