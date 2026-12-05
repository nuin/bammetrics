"""Write tests/data/bcf: the BCF fixtures of wave W20 (docs/07 D301 on).

Every BCF here comes from Picard 3.5.0 `VcfFormatConverter` (through the queue,
tests/concordance/run_picard.py), except the bcftools files and the files damaged by a
byte edit. For each `NAME.bcf`:

  NAME.vcf      the source VCF (a fixture of another wave, or a text written here)
  NAME.bcf      Picard's BCF of NAME.vcf (`CREATE_INDEX=true`), or a damaged copy
  NAME.bcf.idx  Picard's tribble index of NAME.bcf (it holds the absolute path of the
                file when it was made, as tests/data/vcf_tools/idx does)
  NAME.pk.vcf   Picard's VCF of NAME.bcf (`VcfFormatConverter I=NAME.bcf`), when it reads it
  NAME.pk.err   otherwise Picard's message: the exception's text without its class and
                without the `, for input source: file://...` tail
  NAME.pk.bcf   Picard's BCF of NAME.bcf (`VcfFormatConverter I=NAME.bcf O=...bcf`), kept
                only where it differs from NAME.bcf (a float vector with a missing value
                inside, a string cut inside a UTF-8 character)

Sources: the VCFs of tests/data/vcf_tools, vcf_tools/idx, vcf_writer, arrays and
liftover; edge texts written here (float, integer and string forms, GT forms, FORMAT
order, a 43-base insertion, `<DEL>` with END, `*`, ploidy 1 and 3, VCFv4.3, 300 samples,
130 alleles, 150 INFO lines, 200 contigs, a QD stored as float under 2).

bcftools 1.25 (BCF 2.2) of call.vcf: `bcftools.bcf` (BGZF, `-Ob`) and
`bcftools_raw22.bcf` (the same inflated). Damaged copies of `calls.bcf` and `gtmiss.bcf`: see DAMAGED. `named/` holds a
BCF named `.vcf`, `.BCF` and `.bcf.gz`, and VCF text named `.bcf` (format by content,
ruling R2: no Picard file). `refused/` holds Picard's message for VCFs Picard cannot
convert to BCF.

Run from the repository root: python3 tests/data/make_bcf_fixtures.py
"""
import gzip
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "bcf"
sys.path.insert(0, str(HERE.parent / "concordance"))

from run_picard import picard_env  # noqa: E402

EXCEPTION = re.compile(r"([\w.$]*(?:Exception|Error)[\w$]*): (.*)")

COPIES = {
    "types": "vcf_tools/types.vcf",
    "u": "vcf_tools/u.vcf",
    "calls": "vcf_tools/idx/calls.vcf",
    "dense": "vcf_tools/idx/dense.vcf",
    "empty": "vcf_tools/idx/empty.vcf",
    "ooo": "vcf_tools/idx/ooo.vcf",
    "call": "vcf_writer/call.vcf",
    "truth": "vcf_writer/truth.vcf",
    "dbsnp": "vcf_writer/dbsnp.vcf",
    "arrays": "arrays/arrays.vcf",
    "arrays_dbsnp": "arrays/dbsnp.vcf",
    "liftover_calls": "liftover/calls.vcf",
    "liftover_missing": "liftover/missing.vcf",
}

REFUSED = {
    "filter_nocontig": "vcf_tools/filter_nocontig.vcf",
    "intervals": "intervals.vcf",
    "fix_header": "vcf_tools/fix_header.vcf",
    "filter_edges": "vcf_tools/filter_edges.vcf",
    "bad_filter": "vcf_writer/bad_filter.vcf",
    "corners": "vcf_writer/corners.vcf",
    "intervals_bad": "intervals_bad.vcf",
}

HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=q10,Description="Quality below 10">
##FILTER=<ID=lowdp,Description="Low depth">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="AF">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=FV,Number=.,Type=Float,Description="float vector">
##INFO=<ID=IV,Number=.,Type=Integer,Description="int vector">
##INFO=<ID=FLG,Number=0,Type=Flag,Description="flag">
##INFO=<ID=STR,Number=1,Type=String,Description="string">
##INFO=<ID=CH,Number=1,Type=Character,Description="char">
##INFO=<ID=SV,Number=.,Type=String,Description="string vector">
##INFO=<ID=F1,Number=1,Type=Float,Description="one float">
##INFO=<ID=QD,Number=1,Type=Float,Description="quality by depth">
##INFO=<ID=FS,Number=1,Type=Float,Description="strand bias">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter">
##FORMAT=<ID=FF,Number=.,Type=Float,Description="float vec">
##FORMAT=<ID=FI,Number=.,Type=Integer,Description="int vec">
##FORMAT=<ID=FX,Number=1,Type=String,Description="string">
##FORMAT=<ID=HQ,Number=2,Type=Float,Description="two floats">
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
"""

T = "\t"
COLUMNS = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
H3 = T.join(COLUMNS + ["FORMAT", "S1", "S2", "S3"])
H0 = T.join(COLUMNS)


def rows(header_line, lines, head=HEADER):
    """A VCF text: `head`, the column line, each line with its spaces as tabs."""
    return head + header_line + "\n" + "".join(T.join(line.split(" ")) + "\n" for line in lines)


INSERTION = "A" + "CGTTAGCAAT" * 4 + "GG"

EDGES = {
    "qual": (H0, ["chr1 1 . A C 30.123 PASS DP=5", "chr1 2 . A C 0.005 . .",
                  "chr1 3 . A C 1e-10 . .", "chr1 4 . A C 0.125 . .", "chr1 5 . A C 2.675 . .",
                  "chr1 6 . A C 1234567.891 . .", "chr1 7 . A C 0 . .", "chr1 8 . A C 0.001 . .",
                  "chr1 9 . A C 1000000 . ."]),
    "ifloat": (H0, ["chr1 1 . A C . . F1=0.1", "chr1 2 . A C . . F1=1e-10",
                    "chr1 3 . A C . . F1=0.005", "chr1 4 . A C . . F1=123456789",
                    "chr1 5 . A C . . F1=1e-30", "chr1 6 . A C . . F1=3",
                    "chr1 7 . A C . . F1=0.015", "chr1 8 . A C . . F1=-0.5",
                    "chr1 9 . A C . . F1=nan", "chr1 10 . A C . . F1=.",
                    "chr1 11 . A C . . AF=0.1", "chr1 12 . A C,G . . AF=0.1,0.25",
                    "chr1 13 . A C . . F1=1e30", "chr1 14 . A C . . F1=-0.0"]),
    "ifvec": (H0, ["chr1 1 . A C . . FV=1e-10,0.5,3,123456.7", "chr1 2 . A C . . FV=.",
                   "chr1 3 . A C . . FV=0.1,.,0.2", "chr1 4 . A C . . FV=0.00001,123456.7,."]),
    "iint": (H0, ["chr1 1 . A C . . DP=5", "chr1 2 . A C . . DP=300",
                  "chr1 3 . A C . . DP=70000", "chr1 4 . A C . . IV=1,2,3",
                  "chr1 5 . A C . . IV=.", "chr1 6 . A C . . IV=-127", "chr1 7 . A C . . IV=-128",
                  "chr1 8 . A C . . DP=-5", "chr1 9 . A C . . IV=-127,5",
                  "chr1 10 . A C . . IV=-32767,1", "chr1 11 . A C . . IV=-2147483647,1",
                  "chr1 12 . A C . . DP=2147483647"]),
    "istr": (H0, ["chr1 1 . A C . . STR=abc;CH=x;FLG", "chr1 2 . A C . . SV=a,b",
                  "chr1 3 . A C . . SV=a", "chr1 4 . A C . . STR=.",
                  "chr1 6 . A C . . CH=é"]),
    "filt": (H0, ["chr1 1 rs1;rs2 A C . q10;lowdp .", "chr1 2 . A C . lowdp;q10 .",
                  "chr1 3 . A C . PASS .", "chr1 4 . A C . . .", "chr1 5 . A C,G,T . . .",
                  "chr1 6 . A . . . .", "chr1 7 . AC A . . .", "chr1 8 . A <DEL> . . END=8",
                  "chr1 9 . a c . . ."]),
    "gt": (H3, ["chr1 1 . A C . . . GT 0/1 1|1 ./.", "chr1 2 . A C . . . GT 0 1 .",
                "chr1 3 . A C,G . . . GT 0/1/2 1|2 ./.", "chr1 4 . A C . . . GT 0/1 0 ./1",
                "chr1 5 . A C . . . GT 0|1 1|. .|1", "chr1 6 . A C . . . GT 0/1 1/1 0/0",
                "chr1 7 . A C,G,T . . . GT 0|1|2 3 ./././."]),
    "gtmixtri": (H3, ["chr1 1 . A C,G . . . GT 0/1/2 1 0/0"]),
    "gtmiss": (H3, ["chr1 1 . A C . . . GT 0/1 . 1/1"]),
    "fmt": (H3, ["chr1 1 . A C . . . GT:GQ:DP:AD:PL 0/1:99:10:5,5:0,10,100 1|1:.:.:.:. "
                 "./.:5:3:3,1:.",
                 "chr1 2 . A C . . . GT:FF 0/1:0.1,2 1/1:. 0/0:1e-10",
                 "chr1 3 . A C . . . GT:FX 0/1:hello 1/1:. 0/0:x",
                 "chr1 4 . A C . . . GT:FI 0/1:1,2 1/1:3 0/0:.",
                 "chr1 5 . A C . . . GT:GQ 0/1:300 1/1:2.5 0/0:.",
                 "chr1 6 . A C . . . GT:FT 0/1:q10 1/1:. 0/0:PASS",
                 "chr1 7 . A C . . . GT:FT 0/1:. 1/1:PASS 0/0:.",
                 "chr1 8 . A C . . . GT:HQ 0/1:1.5,. 1/1:.,2.25 0/0:.",
                 "chr1 9 . A C . . . GT:GQ:DP 0/1:120:-1 1/1:-1:7 0/0:."]),
    "fmtadmiss": (H3, ["chr1 1 . A C . . . GT:AD 0/1:3,. 1/1:1,2 0/0:."]),
    "edge": (H3, [
        "chr1 10 . A C 30.123 PASS DP=5;AF=0.1;FV=1e-10,0.5,3,123456.7;IV=1,2,3;FLG;STR=abc;"
        "CH=x;F1=0.1 GT:GQ:DP:AD:PL:FF 0/1:99:10:5,5:0,10,100:0.1,2 1|1:.:.:.:.:. "
        "./.:5:3:3,.:.:1e-10",
        "chr1 20 rs1;rs2 A C,G,T . q10;lowdp IV=.;FV=.;F1=1e-30 GT:FI 0/1/2:1,2 1:3 .:.",
        "chr1 30 . A <DEL> 50 PASS END=40 GT 0/1 1/1 0/0",
        "chr1 50 . A *,C . . . GT 0/1 1/2 0/0",
        f"chr1 60 . A {INSERTION} 1000000 . DP=300 GT:FT 0/1:PASS 1/1:q10 0/0:.",
        "chr1 70 . G T 0.001 . FV=0.00001,123456.7,.;STR=é GT:FX 0:hello 1:. 0:x",
        "chr2 5 . AC A 0.005 . F1=0.005 GT:FX 0|1:hello 1|.:. 0:x",
        "chr2 100 . G . 1e-10 PASS SV=a,b;F1=123456789 GT 0/0 0 ./.",
    ]),
    "qd": (H3, ["chr1 10 . A C 50 . QD=1.9999999;FS=60.0000001 GT:GQ 0/1:150 1/1:99 0/0:20",
                "chr1 20 . A C 50 . QD=2.0000001;FS=59.9999999 GT:GQ 0/1:100 1/1:10 0/0:."]),
}


def v43():
    head = HEADER.replace("VCFv4.2", "VCFv4.3")
    return rows(H3, ["chr1 10 . A C 30 PASS STR=a%3Bb;DP=4 GT:DP 0/1:3 1|1:4 0/0:5"], head)


def many_samples():
    names = [f"S{i:03d}" for i in range(300)]
    line = T.join(COLUMNS + ["FORMAT"] + names)
    calls = " ".join(["0/1:30", "1|1:99", "./.:.", "0:5"] * 75)
    return rows(line, [f"chr1 10 . A C 50 PASS DP=600 GT:GQ {calls}",
                       f"chr1 20 . A C,G 50 PASS . GT {' '.join(['1/2'] * 300)}"])


def many_alleles():
    bases = ["".join("ACGT"[(i >> (2 * k)) & 3] for k in range(4)) for i in range(130)]
    alts = ",".join("A" + b for b in bases)
    afs = ",".join(f"{(i + 1) / 1000:g}" for i in range(130))
    ivs = ",".join(str(i * 300 - 20000) for i in range(140))
    return rows(H0, [f"chr1 10 . A {alts} 50 PASS AF={afs};IV={ivs}",
                     "chr1 20 . A C 50 PASS IV=" + ",".join(str(i) for i in range(200))])


def many_info():
    head = HEADER + "".join(
        f'##INFO=<ID=K{i:03d},Number=1,Type=Integer,Description="key {i}">\n' for i in range(150))
    return rows(H0, ["chr1 10 . A C 50 PASS K000=1;K149=149;DP=3",
                     "chr2 10 . A C 50 q10 K140=-5;FLG"], head)


def many_contigs():
    head = HEADER + "".join(f"##contig=<ID=x{i:03d},length=500>\n" for i in range(200))
    return rows(H0, ["chr1 10 . A C 50 PASS DP=1", "x125 10 . A C 50 PASS DP=2",
                     "x199 20 . A C 50 PASS DP=3"], head)


def texts():
    out = {name: rows(header, lines) for name, (header, lines) in EDGES.items()}
    out["v43"] = v43()
    out["many_samples"] = many_samples()
    out["many_alleles"] = many_alleles()
    out["many_info"] = many_info()
    out["many_contigs"] = many_contigs()
    return out


def picard(*args):
    """Run Picard through the queue; (exit code, its message when it failed)."""
    done = subprocess.run(["picard", *args, "QUIET=true", "VERBOSITY=ERROR"],
                          env=picard_env(), capture_output=True, text=True)
    return done.returncode, message(done.stderr) if done.returncode else None


def message(stderr):
    """The first exception of Picard's standard error: its text without the class
    name and without the `, for input source: ...` tail."""
    for line in stderr.splitlines():
        found = EXCEPTION.search(line)
        if found and not line.lstrip().startswith("at "):
            text = found.group(2).split(", for input source: ")[0]
            # The rlen message ends in `VariantContext.toString`, which names an object hash.
            return text.split(" this = [")[0].rstrip() + "\n"
    lines = stderr.strip().splitlines()
    return (lines[-1] if lines else "exit without message") + "\n"


def to_vcf(bcf):
    """Picard's VCF of `bcf`: NAME.pk.vcf, or NAME.pk.err when Picard fails."""
    stem = bcf.name[: -len(".bcf")]
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out.vcf"
        code, err = picard("VcfFormatConverter", f"I={bcf}", f"O={out}",
                           "REQUIRE_INDEX=false", "CREATE_INDEX=false")
        for old in (OUT / f"{stem}.pk.vcf", OUT / f"{stem}.pk.err"):
            old.unlink(missing_ok=True)
        if code == 0:
            shutil.copyfile(out, OUT / f"{stem}.pk.vcf")
        else:
            (OUT / f"{stem}.pk.err").write_text(err)
            print(f"{bcf.name}: Picard fails: {err.strip()}")


def copy_bcf(name):
    """Picard's BCF of NAME.bcf: NAME.pk.bcf when it differs from NAME.bcf."""
    target = OUT / f"{name}.pk.bcf"
    target.unlink(missing_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out.bcf"
        code, err = picard("VcfFormatConverter", f"I={OUT / (name + '.bcf')}", f"O={out}",
                           "REQUIRE_INDEX=false", "CREATE_INDEX=false")
        if code:
            return
        if out.read_bytes() != (OUT / f"{name}.bcf").read_bytes():
            shutil.copyfile(out, target)
            print(f"{name}.bcf: Picard's copy differs")


def copies_of_bcfs():
    """NAME.pk.bcf for every BCF Picard wrote and reads back."""
    for name in list(COPIES) + list(texts()):
        if (OUT / f"{name}.pk.vcf").exists():
            copy_bcf(name)


def to_bcf(name):
    code, err = picard("VcfFormatConverter", f"I={OUT / (name + '.vcf')}",
                       f"O={OUT / (name + '.bcf')}", "REQUIRE_INDEX=false", "CREATE_INDEX=true")
    if code:
        raise SystemExit(f"{name}.vcf: Picard cannot write its BCF: {err}")


def records(data):
    """(offset of each record, l_shared, l_indiv) of a BCF 2.1."""
    (l_text,) = struct.unpack_from("<i", data, 5)
    at = 9 + l_text
    out = []
    while at < len(data):
        shared, indiv = struct.unpack_from("<II", data, at)
        out.append((at, shared, indiv))
        at += 8 + shared + indiv
    return out


def with_header(data, edit):
    """`data` with its header text replaced by `edit(text)`, its length set anew."""
    (l_text,) = struct.unpack_from("<i", data, 5)
    text = edit(data[9:9 + l_text - 1].decode())
    body = text.encode() + b"\0"
    return data[:5] + struct.pack("<i", len(body)) + body + data[9 + l_text:]


def patched(data, at, value):
    data = bytearray(data)
    data[at:at + len(value)] = value
    return bytes(data)


def add_idx(text):
    lines = text.splitlines(keepends=True)
    out, n = [], 40
    for line in lines:
        if line.startswith(("##INFO=<", "##FORMAT=<", "##FILTER=<")):
            line = line.replace(">\n", f",IDX={n}>\n")
            n -= 1
        out.append(line)
    return "".join(out)


def damaged():
    """{name: bytes} of the copies of calls.bcf and gtmiss.bcf damaged by a byte edit."""
    calls = (OUT / "calls.bcf").read_bytes()
    first, shared, indiv = records(calls)[0]
    gtmiss = (OUT / "gtmiss.bcf").read_bytes()
    g_at, g_shared, _ = records(gtmiss)[0]
    # The GT column of gtmiss: key (2 bytes), type 0x21, then 2 bytes per sample; S2 is 00 80.
    gt = g_at + 8 + g_shared + 3 + 2
    assert gtmiss[gt:gt + 2] == b"\x00\x80", gtmiss[gt:gt + 2].hex()
    return {
        "magic_only": b"BCF",
        "major3": patched(calls, 3, b"\x03"),
        "minor0": patched(calls, 4, b"\x00"),
        "minor2": patched(calls, 4, b"\x02"),
        "not_bcf": b"BCG\x02\x01" + calls[5:],
        "hlen_zero": patched(calls, 5, struct.pack("<i", 0)),
        "hlen_huge": patched(calls, 5, struct.pack("<i", 0x08000001)),
        "cut_hlen": calls[:7],
        "cut_header": calls[:100],
        "cut_lshared": calls[:first + 2],
        "cut_lindiv": calls[:first + 6],
        "cut_site": calls[:first + 8 + 10],
        "cut_genotypes": calls[:first + 8 + shared + 3],
        "after_rec1": calls[:first + 8 + shared + indiv],
        "neg_block": patched(calls, first, struct.pack("<i", -5)),
        "chrom_range": patched(calls, first + 8, struct.pack("<i", 7)),
        "nsamples": patched(calls, first + 8 + 20, struct.pack("<I", (5 << 24) | 2)),
        "rlen": patched(calls, first + 8 + 8, struct.pack("<i", 2)),
        "nocontig": with_header(calls, lambda t: "".join(
            line for line in t.splitlines(keepends=True) if not line.startswith("##contig"))),
        "idx_header": with_header(calls, add_idx),
        "ploidy0": patched(gtmiss, gt, b"\x80\x80"),
    }


def bcftools():
    source = OUT / "call.vcf"
    subprocess.run(["bcftools", "view", "-Ob", "-o", str(OUT / "bcftools.bcf"), str(source)],
                   check=True)
    with gzip.open(OUT / "bcftools.bcf", "rb") as packed:
        (OUT / "bcftools_raw22.bcf").write_bytes(packed.read())


def named():
    out = OUT / "named"
    out.mkdir(exist_ok=True)
    calls = (OUT / "calls.bcf").read_bytes()
    for name in ("calls.vcf", "calls.BCF", "calls.bcf.gz"):
        (out / name).write_bytes(calls)
    shutil.copyfile(OUT / "calls.vcf", out / "text.bcf")


def refused():
    out = OUT / "refused"
    out.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        for name, source in REFUSED.items():
            for index in ("true", "false"):
                code, err = picard("VcfFormatConverter", f"I={HERE / source}",
                                   f"O={Path(tmp) / (name + '.bcf')}", "REQUIRE_INDEX=false",
                                   f"CREATE_INDEX={index}")
                target = out / f"{name}.index_{index}.pk.err"
                if code:
                    target.write_text(err)
                else:
                    target.unlink(missing_ok=True)
                    print(f"refused/{name}: Picard converts it with CREATE_INDEX={index}")


def main():
    OUT.mkdir(exist_ok=True)
    for name, source in COPIES.items():
        shutil.copyfile(HERE / source, OUT / f"{name}.vcf")
    for name, text in texts().items():
        (OUT / f"{name}.vcf").write_text(text)
    for name in list(COPIES) + list(texts()):
        to_bcf(name)
        to_vcf(OUT / f"{name}.bcf")
    copies_of_bcfs()
    for name, data in damaged().items():
        (OUT / f"{name}.bcf").write_bytes(data)
        to_vcf(OUT / f"{name}.bcf")
    bcftools()
    for name in ("bcftools", "bcftools_raw22"):
        to_vcf(OUT / f"{name}.bcf")
    named()
    refused()


if __name__ == "__main__":
    main()
