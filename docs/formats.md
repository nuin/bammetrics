# Output formats

Picard text is the default of every tool and stays byte-identical to Picard 3.5.0 after the
`StringHeader` lines. Every other format is a view of the same cells, written from one typed
table (`crates/formats`, docs/07 section 3).

```bash
bammetrics insert-size in.bam --format json                      # one format on stdout
bammetrics insert-size in.bam --format picard,json,csv -o is.txt  # is.txt, is.txt.json, is.txt.csv
bammetrics qc in.bam -o out/S1 --also json,markdown,junit,multiqc
bammetrics check out/ --format junit > junit.xml
bammetrics convert out/S1.hs_metrics --format csv                # Picard text in, CSV out
bammetrics convert out/S1.hs_metrics | bammetrics convert -      # the first file, byte for byte
bammetrics insert-size in.bam --format parquet -o is.parquet     # is.parquet and its companions
```

## Formats

| Format | Name | Extension | Reads back | Holds |
|---|---|---|---|---|
| Picard text | `picard` | `.txt` | yes | headers, metrics class, histogram |
| JSON | `json` | `.json` | yes | headers, metrics class, histogram, column types |
| JSON Lines | `jsonl` | `.jsonl` | no | one object per row, histogram rows marked |
| TSV | `tsv` | `.tsv` | no | one table |
| CSV | `csv` | `.csv` | no | one table |
| Markdown | `markdown`, `md` | `.md` | no | every table; the verdict first on `qc` and `check` |
| Aligned text | `human` | `.human.txt` | no | one table |
| JUnit XML | `junit` | `.junit.xml` | no | the checks of `check` and `qc` |
| MultiQC custom content | `multiqc` | `.verdict_mqc.json` | no | a verdict table, one row per sample |
| Parquet | `parquet` | `.parquet` | yes | headers, metrics class, histogram, column types, full doubles |
| XLSX | `xlsx` | `.xlsx` | no | headers, a sheet per metrics class, a histogram sheet; full doubles |
| DOCX | `docx` | `.docx` | no | headers and every table as Picard text, no plot |
| SQL dump | `sql` | `.sql` | no (`sqlite3` loads it) | headers, every table, column types; NaN and infinity as `NULL` |

The tool verbs and `convert` take the first seven, `parquet`, `xlsx`, `docx` and `sql`.
`check` takes `text`, `json`, `jsonl`, `junit`, `markdown` and `multiqc`. `qc --also` takes
`json`, `jsonl`, `tsv`, `csv`, `parquet`, `xlsx`, `docx`, `sql`, `markdown`, `junit` and
`multiqc`. Arrow comes in a later wave (docs/07 W46) and is written from the same table.

## The typed table

A table is one metrics class: `class`, `columns` (each a name and a type) and `rows`. The
type is `int`, `float` or `string` and comes from the glossary row of that class and column
(`crates/core/glossary.tsv`, 608 rows). The cell text does not decide it.
`MEDIAN_INSERT_SIZE` prints `310` and is a float. On the ten Picard files of
`tests/data/picard`, 1286 of 2424 non-empty cells read as another type from their text than
the glossary gives. With glossary types, two files of one class give frames with the same
dtypes.

- A column the glossary has no row for is typed from its cells: `int` when every cell is an
  integer, `float` when every cell is a number, else `string`. A column with no cell is
  `string`.
- A cell that does not fit its column widens the column: `int` to `float`, either to
  `string`. A column has one type for every row.
- An empty cell is null. `?` is NaN, `-?` is negative infinity, as htsjdk reads them.
- A boolean prints `Y` or `N`, as Picard prints it, and is a `string`.
- The histogram is a second table. Its key is an `int` under `java.lang.Integer` and
  `java.lang.Byte`, a `float` under `java.lang.Double`. Each series takes the glossary type
  of the program's histogram column, `float` without a row.
- The `StringHeader` texts travel as `headers`: the command line, then the `Started on` line.

## `--format` lists

`--format` takes one name or a list joined by commas. The first format goes to `-o`, or to
standard output without `-o`. Each further format is written beside `-o` as `FILE` plus `.`
plus the extension: `-o is.txt --format picard,json` writes `is.txt` and `is.txt.json`. A
list without `-o` is a usage error (exit 2), because standard output holds one file. A
format given twice is a usage error.

- A single-file verb takes any format first.
- A multi-file verb (`gc-bias`, `multiple-metrics`, the VCF tools) and `mark-duplicates`
  take `picard` first. Each further format is written beside every metrics file the verb
  writes: `multiple-metrics in.bam -o out/S1 --format picard,json` adds
  `out/S1.insert_size_metrics.json` and its siblings. A file that is not a metrics file
  (the BAM, a BED of gaps) gets no sibling.
- `chain` takes `picard` first too, on the chain and on a step (a step's own
  `--format` replaces the chain's list for that step). Each further format is written
  beside every metrics file a tap or `mark-duplicates` writes. `chain --also
  json|jsonl|tsv|csv|parquet|xlsx|docx|sql` adds the same siblings and `--also markdown` writes
  `PREFIX.report.md` with every metrics table of the run and no verdict. `junit` and
  `multiqc` are a usage error there: a chain has no verdict. The siblings are written
  from the values in memory, as a verb's `--format picard,json` writes them, so a
  double keeps its full precision; `qc --also` reads each Picard file back
  ([docs/chaining.md](chaining.md) section 2.4).
- `check` takes `-o FILE` for the first format. The further ones are `FILE.txt`,
  `FILE.json`, `FILE.jsonl`, `FILE.junit.xml`, `FILE.md` and `FILE.verdict_mqc.json`.
- `qc` and `plan` keep one `--format` (`text` or `jsonl`): it names the event stream on
  standard output, which is one stream. `qc` writes further file formats with `--also`.

The files of one list carry the same `Started on` time and the same command line. When
`picard` is in the list of a single-file verb, the command line names the Picard file as
`OUTPUT`: `-o is.txt` for `picard,json`, `-o is.json` plus `.txt` for `json,picard`. That
sibling is the file `-o is.json.txt` alone writes. A list without `picard` has no `OUTPUT`
in its headers.

Every file is written under a temporary name and renamed into place. A file that is
replaced keeps its permissions: a 0600 output stays 0600 under any umask. This holds for
`-o`, every sibling, `convert`, `check -o`, `report` and every file of `qc`. The temporary
name has a random part, and a file already at that name is an error and is left alone.
Three kinds of output are written in place: a path under `/dev` with no `..` in it
(`/dev/stdout`), a named pipe, socket or device the user owns, and a symbolic link the user
owns (the write follows it). Outside `/dev`, a symbolic link or a non-regular file another
user owns is an error that names the path.

## `qc --also`

```bash
bammetrics qc in.bam -o out/S1 --also json,csv --also markdown
```

| Value | Files |
|---|---|
| `json`, `jsonl`, `tsv`, `csv`, `xlsx`, `docx`, `sql` | `FILE.json` (`.jsonl`, `.tsv`, `.csv`, `.xlsx`, `.docx`, `.sql`) beside every metrics file of the run |
| `markdown` (`md`) | `out/S1.report.md`: the verdict, then every metrics table |
| `junit` | `out/S1.junit.xml`: one testcase per rule |
| `multiqc` | `out/S1.verdict_mqc.json`: MultiQC custom content |
| `parquet` | `FILE.parquet`, `FILE.histogram.parquet` (a file with a histogram) and `FILE.long.parquet` beside every metrics file |

The manifest lists the files under the step `also`, each with its format as `kind`. The
files are written from the metrics files on disk, so a file `--resume` kept is exported
like one the run wrote. They are rewritten on every run. A run without `--also` removes the
`--also` files the earlier manifest lists; a file no run of the prefix wrote stays. The
JSON forms carry the run's sample name.

`--also` does not change the exit code of the run. `CollectDuplicateMetrics` writes a file
with headers only for a BAM with no read. Its `.json` sibling is a document with the
headers, `class` null and no row; its `.tsv`, `.csv` and `.jsonl` siblings are empty files.
Its `.sql` sibling holds the `headers` table and empty `tables` and `columns` tables.
`junit` and `multiqc` print the verdict and read no metrics file.

## JSON, schema `bammetrics.metrics/1`

The JSON Schema is [docs/schema/metrics-1.json](schema/metrics-1.json). Until 1.0.0 the
schema changes only by adding members.

```json
{
  "schema": "bammetrics.metrics/1",
  "tool": "CollectInsertSizeMetrics",
  "sample": "NA12878",
  "headers": ["CollectInsertSizeMetrics INPUT=in.bam", "Started on: Tue Nov 10 14:28:14 UTC 2026"],
  "class": "picard.analysis.InsertSizeMetrics",
  "columns": ["MEDIAN_INSERT_SIZE", "READ_PAIRS", "PAIR_ORIENTATION", "SAMPLE"],
  "types": ["float", "int", "string", "string"],
  "metrics": [
    {"MEDIAN_INSERT_SIZE": 310, "READ_PAIRS": 5, "PAIR_ORIENTATION": "FR", "SAMPLE": null}
  ],
  "non_finite": [],
  "histogram": {
    "key_class": "java.lang.Integer",
    "columns": ["insert_size", "All_Reads.fr_count"],
    "types": ["int", "float"],
    "rows": [{"insert_size": 300, "All_Reads.fr_count": 1}],
    "non_finite": []
  }
}
```

- `tool` and `sample` are present when known. `convert` takes the tool from the first
  header, when it names a registry tool.
- `class` is null for a file with a histogram only; `columns`, `types` and `metrics` are
  then empty. `histogram` is null for a file without one.
- An `int` is a JSON integer, exact over the whole `i64` range. A `float` is a JSON number
  with the shortest digits that read back as the same double, so it has more digits than
  the 6 fraction digits of Picard text (`8.16496580927726` for `8.164966`).
- `null` is an empty cell. JSON has no NaN and no infinity, so such a cell is `null` too and
  `non_finite` lists it: `{"row": 0, "column": "GC_DROPOUT", "value": "NaN"}`, with the
  value `NaN`, `Infinity` or `-Infinity`. A reader that ignores `non_finite` sees a null.
  `convert` and `read_table` put the float back, so Picard text prints `?` where it had `?`.
- A file with more than one metrics class, which Picard never writes, carries the further
  ones under `more_classes`.
- `columns` holds the members of a row object, and no two are equal. A table that repeats a
  column name gets `.1`, `.2` after the repeats, and `picard_columns` holds the names of
  the file. The histogram of `CollectHsMetrics` with two units repeats its three columns:
  `columns` is `coverage_or_base_quality`, `high_quality_coverage_count`,
  `all_bases_coverage_count`, `coverage_or_base_quality.1`, `high_quality_coverage_count.1`,
  `all_bases_coverage_count.1`. `json.load` and `jq` keep one value per member, so each
  series needs a member of its own. `picard_columns` is absent when no name repeats.
  `non_finite` names a column as `columns` does. JSON Lines rows use the same members.

Changes from 0.19.0. New members: `schema`, `headers`, `columns`, `types`, `non_finite`,
`histogram.key_class`, `histogram.types` and `histogram.non_finite`. `tool`, `sample`,
`class`, `metrics` and `histogram` keep their place and shape. Three values differ. An int
column is a JSON integer over the whole `i64` range; it was a double. A boolean cell is
`"Y"` or `"N"`, the text Picard prints; it was `true` or `false`. The histogram of a file
with no bin is `null`; it was an object with empty lists.

## The round trip

Picard text to JSON to Picard text is byte for byte the first file. `convert` reads either
form and writes the other one by default. Text whose first character is `{` or `[` is JSON;
a byte order mark before either form is dropped:

```bash
bammetrics convert S1.insert_size_metrics -o S1.insert_size_metrics.json
bammetrics convert S1.insert_size_metrics.json | cmp - S1.insert_size_metrics
```

`crates/formats/tests/round_trip.rs` runs this on the 10 Picard 3.5.0 files of
`tests/data/picard` and on every metrics file in the golden records (the test prints the
count). It also fails when an object of the JSON or of the JSON Lines form repeats a
member. `crates/cli/tests/formats.rs` runs the round trip through the command. It holds for
a file Picard or BAMmetrics wrote. What does not come back as it was:

- A header class other than `StringHeader` is written as a `StringHeader`.
- `\r\n` line ends come back as `\n`. A row shorter than its column line is filled.
- A number in a form `FormatUtil` does not print is printed in Picard's form: `0,5`, `1.50`
  and `1e3` in a numeric column come back as `0.5`, `1.5` and `1000`. A string column keeps
  its text.

A JSON file from a tool run holds full doubles. Converted to Picard text it prints the 6
fraction digits the tool's own Picard file has.

Picard text has no escape. A JSON document can hold a string cell with a tab, a line feed
or a carriage return; written raw, the tab makes a further cell and the line feed a further
row. `--format picard` refuses such a document (exit 1, no file written) and names the
place: `Picard text cannot hold the tab in metrics row 0, column LIBRARY: "a\tb"`. The
same holds for a column name and a class, and for a line feed or carriage return in a
header. Two rows are refused for the same reason: a row whose line would be blank (a table
of one column with an empty cell), because a blank line ends the table, and a row whose
first cell starts with `## `, because that starts a section. `tsv`, `csv`, `jsonl` and
`markdown` hold all of these. A file read from Picard text never holds one.

## `convert`

```bash
bammetrics convert FILE [--format FORMAT[,FORMAT]] [-o FILE] [--table NAME] [--sample NAME]
```

- `FILE` is Picard text, `bammetrics.metrics/1` JSON or the main file of `--format
  parquet`; `-` reads standard input. A Parquet file with a histogram is read from a
  path: its histogram companion is read from beside it.
- `--format` defaults to `json` for Picard text and `picard` for JSON and Parquet.
- `-o FILE` writes the first format there (`-` is standard output); a list and
  `parquet` need it, and `xlsx` and `docx` need it when standard output is a terminal.
  `convert` refuses to write its input (exit 2).
- `--table` picks the table `tsv`, `csv` and `human` print: `metrics` (the first class),
  `histogram`, or a class name. Without it they print the metrics class, or the histogram of
  a file without one.
- `--sample` sets the sample of the `json`, `jsonl` and `sql` forms.
- Exit 1 for a file that is neither form, with the reason: the JSON error for text that
  starts with `{` or `[`, the SQL dump's own reason for a dump, `a zip (XLSX or DOCX) does
  not read back` after the first 4 bytes of a zip, else `not a metrics file`. `convert` does not read BAM, VCF or
  interval lists.
- Exit 1 for `--format picard` on a JSON cell Picard text cannot hold (see the round trip).

## TSV and CSV

Both print one table with a header line.

| | TSV | CSV |
|---|---|---|
| Numbers | Picard cell text, at most 6 fraction digits | every digit of the double |
| NaN, infinity | `?`, `-?` | `NaN`, `inf`, `-inf` |
| Empty cell | empty field | empty field |
| Line end | `\n` | `\r\n` |
| Special characters | tab, newline, carriage return and backslash in a string cell or a column name are written `\t`, `\n`, `\r`, `\\` | a field with a comma, a quote, `\r` or `\n` is quoted, a quote doubled (RFC 4180) |

A TSV row is always one line with one cell per column. `pandas.read_csv(path, sep="\t",
na_values=["?"])` reads the TSV. `pandas.read_csv(path)` and `polars.read_csv(path)` read
the CSV with NaN as NaN. An empty string and a null are the same empty field in both.

A spreadsheet runs a cell that starts with `=`, `+`, `-` or `@` as a formula, and a leading
tab or carriage return can hide one. Sample, library and read group names come from the BAM
header, so a file from elsewhere can carry such a cell. In both formats a string cell or a
column name whose first character is one of those six is written after a `'`:
`=HYPERLINK(...)` prints `'=HYPERLINK(...)`, and a library named `-80C` prints `'-80C`. A
number is never changed: `-3` prints `-3`, and negative infinity prints `-?` or `-inf`. A
cell or column name that is `+` or `-` alone, such as the strand of an interval, is not
changed either: it has no formula body and a spreadsheet reads it as text. No
flag turns the rule off. Such a cell does not come back from TSV or CSV as it was, because
a reader sees the `'`. JSON (`--format json`) holds every cell unchanged and reads back.

## JSON Lines

One object per row. A metrics row holds its columns. A histogram row has `"histogram": true`
first. `sample`, when known, comes before the columns. NaN and infinity are `null`. A
column name the table repeats gets `.1`, `.2` after it, as in `columns` of the JSON form.

```
{"sample":"S1","MEDIAN_INSERT_SIZE":310,"READ_PAIRS":5,"PAIR_ORIENTATION":"FR"}
{"histogram":true,"sample":"S1","insert_size":300,"All_Reads.fr_count":1}
```

Through 0.19.0 the histogram rows of a tool with a metrics class were left out, and the rows
of a histogram-only tool had no `histogram` member.

## Markdown

GitHub Flavored Markdown: a `##` heading and a table per metrics class, then the histogram.
On `qc --also markdown` and `check --format markdown` the verdict comes first: a `#` line
with the sample and the band, the preset and the counts, then one table row per check.

- A table with more than 8 columns and at most 8 rows is written on its side, one line per
  column, so a 70-column `HsMetrics` row reads in a pull request comment.
- Numeric columns are right-aligned. Cells hold the Picard text. `|`, `*`, `` ` ``, `[`,
  `]`, `~` and `\` are escaped, an underscore only outside a word, `<` only where it would
  open a tag.
- The text is at most 65,536 characters, the limit of a GitHub comment. Rows that do not
  fit are left out and the last line says how many.

## XLSX

`--format xlsx` writes an Office Open XML workbook. The XML is written by hand into a zip
of stored entries: no compression, no dependency. The same document gives the same bytes:
every entry carries the date 1980-01-01 00:00, and the parts come in a fixed order.

| Sheet | Holds |
|---|---|
| `Headers` | the `StringHeader` texts, one per row in column A |
| one per metrics class | named by the class after its last `.` or `$` (`InsertSizeMetrics`): row 1 the column names in bold and frozen, then one row per metrics row |
| `Histogram` | the histogram: the key and one column per series |

- An `int` cell is a number with every digit. A `float` cell is a number with the shortest
  digits that read back as the same double, always with a point or an exponent (`310.0`,
  `8.16496580927726`, `1e300`), so openpyxl gives a Python `float`.
- NaN and infinity have no spreadsheet number. They are the text Picard prints: `?` for NaN
  and positive infinity, `-?` for negative infinity, so NaN and positive infinity share the
  text `?`. `pandas.read_excel(path, na_values=["?"])` reads them as NaN.
- A null cell and an empty string are no cell in an `int` or `float` column and an empty
  inline string in a `string` column. A reader that types a column by its first data row
  (DuckDB) then types a text column as text even where that row holds no value.
- A string is an inline string, XML-escaped. A character XML 1.0 cannot hold (a control
  character other than tab, line feed and carriage return) is written `_xHHHH_`, the escape
  of the OOXML string type that Excel decodes. A `_x` that would read as such an escape is
  written `_x005F_x`.
- A sheet name has at most 31 characters and none of `: \ / ? * [ ]`. A name equal to an
  earlier one in any case, or to `History`, gets ` (2)`, ` (3)` after it.
- A sheet holds at most 1,048,576 rows and 16,384 columns, as Excel does. A larger table is
  an error (exit 1) and no file is written. The file is at most 1 GiB, so it needs no zip64
  record. Each sheet is checked against what the earlier sheets left of the 1 GiB after
  every row, so an over-cap workbook fails before it is built whole. A multi-file verb
  renders every further format before it writes its Picard files, so this error leaves no
  file there either.
- A sheet name loses an apostrophe at either end, also one a cut to 31 characters leaves.
  `N` sheets of one class are named in `O(N)` tries.

What XLSX loses: the column types (a reader infers them from the cells), the histogram's key
class, the `sample` and `tool` of the JSON form, a string past 32,767 characters (it is
cut to the most an Excel cell holds), and the difference between null and an empty string.
Excel shows 15 significant digits: an int above 2^53 keeps every digit in the file and in
openpyxl, not on screen. openpyxl and pandas do not decode `_xHHHH_`; they show such a cell
as written. `pandas.read_excel` gives `int64` for a float column whose cells are all whole
numbers. `convert` and `read_table` do not read XLSX back: each reads the first 4 bytes and
refuses a zip with `a zip (XLSX or DOCX) does not read back` (`convert` exits 1, `read_table`
raises `InputError`).

DuckDB's `excel` extension (`read_xlsx`) types each column by the first data row. An `int`
column reads as `DOUBLE`, so an int above 2^53 loses digits there. A `?` or `-?` in a
number column fails the read (`Could not convert string '?' to DOUBLE`) unless `?` sits in
the first data row; read such a sheet with `all_varchar=true`, then `TRY_CAST`. `read_xlsx`
stops at the first row with no cell: a row whose every cell is a null number, in a table
with no `string` column.

`crates/formats/tests/ooxml.rs` reads every sheet of every metrics file under
`tests/data/picard` and `tests/golden` back from the zip and compares each cell with the
document. It also runs openpyxl and pandas (`tests/ooxml_readers.py`, the Python of
`OOXML_PYTHON` or `python3`) and DuckDB's `excel` extension on the same files when they are
installed, and skips each otherwise.

## DOCX

`--format docx` writes a WordprocessingML document of text and tables, A4 landscape, no
plot. Like XLSX it is a stored zip with fixed dates and the same bytes for the same document.

- A `Heading 1` with the tool and the sample when known, then one paragraph per
  `StringHeader` text.
- A `Heading 2` and a table per metrics class, then the histogram under the heading of the
  Markdown form (`Histogram of CLASS, by KEY`). The first row holds the column names in
  bold and repeats on every page. A class with no row is the line `No rows.`
- A table with more than 8 columns and at most 8 rows is turned on its side, as in Markdown:
  one row per column.
- Word holds at most 63 columns in a table. A table of more columns and more than 8 rows
  is cut into tables of at most 63 columns, each after the line `Columns A to B of N.`;
  every part holds every row in the same order.
- The document is at most 1 GiB. The body is checked after each paragraph and table row,
  so an over-cap document fails (exit 1, no file) before it is built whole.
- A cell holds the text Picard prints: at most 6 fraction digits, `?` for NaN. Numbers are
  right-aligned. A tab is a Word tab and a line end a line break.

What DOCX loses: every digit past the sixth fraction digit, the column types, the form of a
line end (`\r\n` and `\r` become a line break), and a character XML 1.0 cannot hold
(U+FFFD in its place). `convert` and `read_table` do not read DOCX back. `crates/formats/tests/ooxml.rs`
compares every table cell with the document, runs python-docx through
`tests/ooxml_readers.py`, and checks that pandoc converts each file to Markdown and finds
one table per table with a row.

## JUnit XML

`check --format junit` and `qc --also junit` write one `<testsuite>` per sample and one
`<testcase>` per rule (`classname="bammetrics.SAMPLE"`, `name` the rule id).

| Check | Element |
|---|---|
| pass | an empty `<testcase/>` |
| fail | `<failure type="fail" message="REASON">` with the rule, the value and the bounds |
| warn | `<system-out>WARN ...</system-out>`; a `<failure type="warn">` under `--fail-on warn` |
| not measured | `<skipped message="REASON"/>` |

The suite's `tests`, `failures` and `skipped` are the counts of its cases; `errors` is 0.
`<properties>` holds the preset and the verdict. The exit code of `check` is the gate's, as
for every format. `crates/formats/tests/junit.rs` checks the shape and runs `xmllint` over
the text when it is installed.

## MultiQC

MultiQC reads the Picard metrics files BAMmetrics writes with its own Picard module; they
need no change. `qc --also multiqc` adds `PREFIX.verdict_mqc.json`, a custom-content table
MultiQC finds by its `_mqc.json` name: one row per sample with the verdict, the count of
failed, warned and not-measured checks, and one column per rule with the value judged (no
cell for a rule not measured). `check DIR... --format multiqc` writes one file for every
sample given.

```bash
bammetrics qc in.bam -o run/S1 --also multiqc
multiqc run/          # section "bammetrics verdict", plus the Picard sections
```

`crates/cli/tests/formats.rs` runs MultiQC on such a directory when `multiqc` is on PATH
(or `MULTIQC` names it) and is skipped otherwise. MultiQC 1.35 reads the file as a table
with 1 sample.

## SQL dump

`--format sql` writes one text file that `sqlite3` loads into a database. It is the
`.dump` form: no database file is written (a native `.sqlite` is docs/07 wave W46).

```bash
bammetrics insert-size in.bam --format picard,sql -o is.txt      # is.txt and is.txt.sql
sqlite3 is.db < is.txt.sql
sqlite3 is.db 'SELECT MEDIAN_INSERT_SIZE, READ_PAIRS FROM InsertSizeMetrics'
duckdb is.duckdb < is.txt.sql
```

| Table | Columns | Rows |
|---|---|---|
| `headers` | `position`, `text` | the `StringHeader` texts, from 1 |
| `tables` | `name`, `kind`, `class`, `tool`, `sample` | one per table below; `kind` is `metrics` or `histogram` |
| `columns` | `table`, `position`, `column`, `name`, `type` | one per column of each table; `name` as the file has it, `type` `int`, `float` or `string` |
| a class, by its name after the last `.` or `$` | the class's columns | the metrics rows |
| `histogram` | the key, then one column per series | the histogram rows |

- A column is `BIGINT`, `DOUBLE` or `TEXT` by its glossary type. SQLite gives these the
  affinities INTEGER, REAL and TEXT. DuckDB reads 64-bit integers and doubles: its own
  `INTEGER` is 32 bits and its `REAL` a 32-bit float.
- The names `headers`, `tables`, `columns` and `histogram` are taken first. A class whose
  name is taken, in any case, gets `_2`, `_3`: SQLite and DuckDB compare names without case.
  A class name that starts with `sqlite_`, in any case, gets `_` before it
  (`_sqlite_x`): SQLite keeps such names for its own tables. No Picard class has one.
- A column name the table repeats, or repeats in another case, gets `.1`, `.2` (the
  histogram of `CollectHsMetrics` with two units), as the JSON form names it. `columns`
  keeps the name of the file.
- Identifiers are in double quotes with `"` doubled. Strings are in single quotes with `'`
  doubled. A carriage return or a NUL in a string is written `char(13)` or `char(0)`: the
  `sqlite3` shell drops a carriage return before a line end. `char` is SQLite's, so DuckDB
  does not load a dump with either character in a cell. A carriage return or a NUL in a name
  becomes U+240D or U+2400 in the identifier.
- A float keeps every digit: the shortest text that reads back as the same `f64`, with a
  point or an exponent (`310.0`, `1e-7`). An empty cell, NaN and infinity are all `NULL`.
  The form is lossy there: `?` and an empty cell read back the same. A `-0.0` is written
  as `-0.0`, and SQLite 3.54.0 and DuckDB 2.0.1 both read it back as `0.0`.
- Every statement is in one transaction, one `INSERT` per row. SQLite's default statement
  limit is 1,000,000,000 bytes. SQLite refuses a table of over 2,000 columns. The widest
  class of the glossary, `HsMetrics`, has 69. The histogram of `CollectHsMetrics` has 3
  columns per unit, so over 666 units it does not load.
- The `sqlite3` shell runs the statements after a failed one, so `COMMIT` keeps a partial
  load. `sqlite3 -bail DB < FILE.sql` stops at the first error and leaves no table.
- The text depends on the document only: the same file gives the same dump.
- On the tool verbs and `chain`, the `sample` column of `tables` comes from `--sample` only:
  without it the column is `NULL`, where the json, jsonl and parquet forms fall back to the
  header's `SM` or the file stem.
- A table with no column (a class block with no column, possible in JSON) gets no SQL table.
- `convert` does not read a dump back. It refuses a file whose first line is the dump's
  first line, `-- bammetrics SQL dump of one metrics file: sqlite3 DB < FILE.sql`.

`crates/formats/tests/sql.rs` loads the dump of every Picard file under `tests/data/picard`
and of every metrics file in `tests/golden` (373 files, 93,924 cells) into `sqlite3` 3.54.0
and DuckDB 2.0.1. `SELECT` gives back every cell, every declared type and every header
line. A reader that is not on PATH is skipped.

## Python

`read_table(path)` reads any readable form, the main file of a Parquet set too, and
returns a `Table` with plain lists and the glossary's dtypes; see [python.md](python.md).

## Parquet

```bash
bammetrics insert-size in.bam --format parquet -o is.parquet
bammetrics convert S1.insert_size_metrics --format parquet -o S1.parquet
bammetrics convert S1.parquet | cmp - S1.insert_size_metrics      # byte for byte
bammetrics qc in.bam -o out/S1 --also parquet
duckdb -c "SELECT sample, value::DOUBLE FROM 'out/*.long.parquet' WHERE column = 'MEAN_INSERT_SIZE'"
```

Parquet is the lossless binary form (docs/07 section 3.1). The `parquet` crate writes it
(feature `parquet`, on by default in `bammetrics-cli` and the wheel). One metrics file
becomes up to three files:

| File | Holds |
|---|---|
| `PATH` | the metrics class table, or the histogram of a file without a class |
| `STEM.histogram.parquet` | the histogram, for a file with a class and a histogram |
| `STEM.long.parquet` | every cell as a row: `sample`, `class`, `row_key`, `column`, `value` |

`STEM` is `PATH` less a last `.parquet`: `-o is.parquet` gives `is.histogram.parquet`, and
the sibling `is.txt.parquet` of `--format picard,parquet -o is.txt` gives
`is.txt.histogram.parquet`. Parquet writes several files, so it needs `-o` (exit 2
without). A multi-file verb and `chain` write it beside every metrics file, as the other
further formats.

- A column is `INT64` for an `int`, `DOUBLE` for a `float` and `BYTE_ARRAY` with the
  `STRING` annotation for a `string`: the glossary's type. DuckDB reads them as `BIGINT`,
  `DOUBLE` and `VARCHAR`, polars as `Int64`, `Float64` and `String`.
- Every column is optional. An empty cell is null, `?` is NaN, and a double keeps all 64
  bits.
- A column name Picard repeats gets `.1`, `.2` as in JSON; the Picard names travel in
  `picard_columns`.
- The key-value metadata `bammetrics` holds a JSON object: `schema`
  (`bammetrics.parquet/1`), `part` (`metrics`, `histogram`, `long` or `empty`), `tool` and
  `sample` when known, `headers`, `class` (the metrics class, or the key's Java class of a
  histogram), `picard_columns` when a name repeats, and in the main file `histogram`, true
  when the histogram companion belongs to it. `bammetrics.md5` is the MD5 of every byte
  before the footer.
- The long file has one row per cell of the class table, then of the histogram. `class` is
  the metrics class (the tool name in a file without one). `row_key` is `metrics/<i>` or
  `histogram/<i>`, `i` the row's index from 0 in its table. `column` is the Picard column
  name. `value` is text: an int in decimal, a double in the shortest form that reads back
  as the same double (`310.0`, `1e-7`, `NaN`, `Infinity`, `-Infinity`), a string as it is,
  null for an empty cell. `value::DOUBLE` in DuckDB gives the number back.
- A metrics file with headers only (`CollectDuplicateMetrics` on a BAM with no read) gets a
  main file of part `empty`: the long file's five columns and no row. A Parquet file needs
  a column.
- Snappy, one row group per file, data pages version 1, no dictionary, no statistics, no
  page index, `created_by` `bammetrics`. The same document gives the same bytes;
  `crates/formats/src/parquet/read.rs` pins three files by size and MD5.

Picard text to Parquet to Picard text is byte for byte the first file, with the same
exceptions as JSON (see the round trip). `crates/formats/tests/round_trip.rs` runs it on
every Picard fixture and every metrics file in the golden records, and runs DuckDB,
polars and pyarrow on every file it writes (910 files at wave W21): each reads the glossary
types, every row, null and NaN. A reader that is not installed is skipped; the Python
readers run under `BAMMETRICS_PARQUET_PYTHON` (default `python3`).

`convert` and `read_table` read a file BAMmetrics wrote: the `bammetrics` metadata, one
flat level of `INT64`, `DOUBLE` and `BYTE_ARRAY` columns in `PLAIN` data pages version 1.
The reader reads at most 256 MiB, 8,388,608 cells (about 1 GiB decoded), 64 cells per byte
of the file and 512 MiB of decompressed pages, all checked from the footer and the page
headers before a value is decoded. A file of 47 KB that says 30,000,000 null rows is
refused. Before the `parquet` crate decodes a page it checks the MD5 and every page header
against the bytes present: a page that claims more than 64 times its compressed size plus
1 KiB uncompressed, a page outside its column chunk, a dictionary page or encoding, or
more values than rows is an error. A panic in the crate is an error, and its message is
not printed. A long file is not read back (exit 1). A file another tool rewrote has no
`bammetrics` metadata and is refused. `read_metrics` refuses a Parquet file and names
`read_table`; `read_table` of a file with headers only (part `empty`) is an `InputError`.

`convert`, the tool verbs and `chain` write a Parquet file, its companions and the further
formats of a `--format` list as one set: each file under a temporary name, then all
renamed into place. A failed write or rename leaves none of them and puts back each file a
rename replaced. A new main
file with no histogram removes a `STEM.histogram.parquet` beside it that a BAMmetrics run
wrote as a companion (its metadata says so), so a glob such as `*.histogram.parquet`
finds no stale histogram. `qc` removes the companions an earlier run wrote through its
manifest.

The feature costs 1,095,672 bytes of stripped binary (1.04 MiB) with the `parquet` crate
at opt-level `"z"` (docs/benchmarks.md). A build with `--no-default-features` has no
Parquet: `--format parquet` and `--also parquet` are a usage error there (exit 2).

## Frozen schemas

From wave W14 (0.32.0) the JSON documents BAMmetrics writes are frozen. Each has a committed
JSON Schema under `docs/schema`:

| Schema | Written by | File |
|---|---|---|
| `bammetrics.metrics/1` | `--format json`, `--also json`, `convert` | [metrics-1.json](schema/metrics-1.json) |
| `bammetrics.verdict/1` | `qc`, `report`, a chain's qc step | [verdict-1.json](schema/verdict-1.json) |
| `bammetrics.manifest/1` | `qc` | [manifest-1.json](schema/manifest-1.json) |
| `bammetrics.manifest/2` | `chain` that resumes, keeps a stream or ends in `qc` | [manifest-2.json](schema/manifest-2.json) |
| events, version 1 | `qc --format jsonl`, `check --format jsonl` | [events-1.json](schema/events-1.json) |
| `bammetrics.tools/1` | `tools --format json` | [tools-1.json](schema/tools-1.json) |
| `bammetrics.embed/1` | every call of the C library | [embed-1.json](schema/embed-1.json) |

Frozen means four things until 1.0.0:

- A member keeps its name, its type and its meaning. A value it may hold stays allowed.
- A change only adds: a new optional member, a new event, a new value of an enum that a
  reader treats as unknown. Anything else is a new schema version with a new name
  (`bammetrics.manifest/3`), and the old version stays readable.
- Every object a schema lists members of closes the others (`additionalProperties`
  `false`, or a schema for a row's cells). A writer that emits a member the committed
  schema lacks fails `crates/cli/tests/schemas.rs`, so a member is added to the schema in
  the same change as the writer.
- The schema's `title` is the writer's version constant, and a test says so.

`crates/cli/tests/schemas.rs` validates the verdict, the manifest and the jsonl events of a
`qc` run and of its resume, the lines of `check --format jsonl` and of a run that stops on
an error, and the manifest of a chain that keeps a stream, resumes, ends in `qc` and reads
a pipe. `crates/formats/tests/schema.rs` validates `bammetrics.metrics/1` over every
Picard fixture. Both use the validator of `crates/formats/tests/validator`, which knows the
keywords the schemas use and fails on any other. A reader takes either manifest schema:
`bammetrics_cli::manifest::v2::read_any`.
