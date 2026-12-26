"""The release run shims (scripts/linux-bammetrics) and the BAMMETRICS_BIN
override of the concordance harness. A stand-in `docker` records its argv."""
import importlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import ROOT

SHIM = ROOT / "scripts" / "linux-bammetrics"
DOCKER = """#!/bin/sh
for a in "$@"; do echo "$a"; done > "$DOCKER_LOG"
exit "${DOCKER_EXIT:-0}"
"""


def release_env():
    values = {}
    for line in (ROOT / "scripts" / "release.env").read_text().splitlines():
        if "=" in line and not line.startswith("#"):
            key, _, value = line.partition("=")
            values[key] = value.strip('"')
    return values


@pytest.fixture
def shim_env(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    docker = bin_dir / "docker"
    docker.write_text(DOCKER)
    docker.chmod(0o755)
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("DOCKER_LOG", str(tmp_path / "argv"))
    monkeypatch.setenv("BM_LINUX_ARCH", "arm64")
    monkeypatch.setenv("BM_LINUX_BIN", "/Users/x/bammetrics")
    return work


def run_shim(cwd, *args):
    return subprocess.run([str(SHIM), *args], cwd=cwd, capture_output=True, text=True)


def test_linux_shim_mounts_cwd_and_temp(shim_env, tmp_path):
    result = run_shim(shim_env, "tools", "--format", "json")
    assert result.returncode == 0, result.stderr
    argv = (tmp_path / "argv").read_text().split("\n")[:-1]
    assert argv[:3] == ["run", "--rm", "-i"]
    assert argv[argv.index("--platform") + 1] == "linux/arm64"
    assert argv[argv.index("--user") + 1] == f"{os.getuid()}:{os.getgid()}"
    assert argv[argv.index("-w") + 1] == str(shim_env.resolve())
    mounts = [argv[i + 1] for i, a in enumerate(argv) if a == "-v"]
    for mount in ("/Users:/Users", "/private:/private", "/private/var/folders:/var/folders"):
        assert mount in mounts
    envs = [argv[i + 1] for i, a in enumerate(argv) if a == "-e"]
    for name in ("TZ", "XDG_CONFIG_HOME", "BAMMETRICS_REFERENCE"):
        assert name in envs
    assert release_env()["RUNNER_IMAGE"] in argv
    assert argv[-4:] == ["/Users/x/bammetrics", "tools", "--format", "json"]


def test_linux_shim_passes_exit_code(shim_env, monkeypatch):
    monkeypatch.setenv("DOCKER_EXIT", "11")
    assert run_shim(shim_env, "x").returncode == 11


@pytest.mark.parametrize("name", ["BM_LINUX_ARCH", "BM_LINUX_BIN"])
def test_linux_shim_refuses_unset(shim_env, monkeypatch, name):
    monkeypatch.delenv(name)
    result = run_shim(shim_env, "x")
    assert result.returncode == 2
    assert name in result.stderr


def test_cases_reads_bammetrics_bin(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "tests" / "concordance"))
    monkeypatch.setenv("BAMMETRICS_BIN", "/x/y")
    cases = importlib.reload(importlib.import_module("cases"))
    assert cases.BAMMETRICS == Path("/x/y")
    monkeypatch.delenv("BAMMETRICS_BIN")
    cases = importlib.reload(cases)
    assert cases.BAMMETRICS.parts[-3:] == ("target", "release", "bammetrics")


# scripts/release.sh, planned with --dry-run in a throwaway repository.

RELEASE = ROOT / "scripts" / "release.sh"
STUB = """#!/bin/sh
case "$(basename "$0") $*" in
  "rustup target list"*) printf 'aarch64-apple-darwin\\nx86_64-apple-darwin\\nx86_64-unknown-linux-gnu\\naarch64-unknown-linux-gnu\\n' ;;
esac
exit 0
"""
TOKEN = "pypi-secret-123"
LINUX = ("x86_64-unknown-linux-musl", "aarch64-unknown-linux-musl")
GNU = ("x86_64-unknown-linux-gnu", "aarch64-unknown-linux-gnu")
GNU_LIBS = "-lgcc_s -lutil -lrt -lpthread -lm -ldl -lc"


def git(repo, *args):
    subprocess.run(
        ["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t", *args],
        check=True, capture_output=True,
    )


# Stands in for scripts/embed-gnu.sh: writes the two files the real one writes.
EMBED_GNU_STUB = """#!/bin/sh
for t in "$@"; do
  mkdir -p "$(dirname "$0")/../target/embed/$t"
  echo so > "$(dirname "$0")/../target/embed/$t/libbammetrics.so"
  echo a > "$(dirname "$0")/../target/embed/$t/libbammetrics.a"
done
"""


@pytest.fixture
def release_repo(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    (repo / "scripts").mkdir(parents=True)
    for name in ("release.sh", "release.env", "sbom_pin.py", "bioconda_recipe.py", "maturin-requirements.txt"):
        (repo / "scripts" / name).write_text((ROOT / "scripts" / name).read_text())
    shutil.copytree(ROOT / "packaging", repo / "packaging")
    (repo / "scripts" / "embed-gnu.sh").write_text(EMBED_GNU_STUB)
    (repo / "scripts" / "embed-gnu.sh").chmod(0o755)
    (repo / "scripts" / "release.sh").chmod(0o755)
    (repo / "Cargo.toml").write_text('[workspace.package]\nversion = "1.2.3"\n')
    (repo / "vendor" / "noodles-cram").mkdir(parents=True)
    (repo / "vendor" / "noodles-cram" / "Cargo.toml").write_text("patched\n")
    (repo / "README.md").write_text("readme\n")
    (repo / "LICENSE-MIT").write_text("mit\n")
    (repo / "LICENSE-APACHE").write_text("apache\n")
    (repo / "CHANGELOG.md").write_text("# Changelog\n\n## Unreleased\n\n## 1.2.3\n\nNotes.\n")
    git(repo, "init", "-q", "-b", "main")
    git(repo, "add", ".")
    git(repo, "commit", "-q", "-m", "one")
    (repo / "README.md").write_text("readme two\n")
    git(repo, "commit", "-q", "-am", "two")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for name in ("docker", "lipo", "install_name_tool", "codesign", "rustup", "gh", "file", "arch", "zig"):
        (bin_dir / name).write_text(STUB)
        (bin_dir / name).chmod(0o755)
    (bin_dir / "zig").write_text(f"#!/bin/sh\necho {release_env()['ZIG_VERSION']}\n")
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("MATURIN_PYPI_TOKEN", TOKEN)
    return repo


NO_PYTHON_ARTIFACTS = "wheel-macos wheel-linux-x86_64 wheel-linux-aarch64 sdist"


def release(repo, *args, env=None):
    # A real run skips the wheels and the sdist unless a test brings its stand-in maturin.
    base = {} if "--dry-run" in args else {"BLOCKED_ARTIFACTS": NO_PYTHON_ARTIFACTS + " recipe"}
    return subprocess.run(
        [str(repo / "scripts" / "release.sh"), *args],
        cwd=repo, capture_output=True, text=True, env={**os.environ, **base, **(env or {})},
    )


def test_dirty_tree_refused(release_repo):
    (release_repo / "README.md").write_text("changed\n")
    result = release(release_repo, "--snapshot", "--dry-run")
    assert result.returncode == 2
    assert "README.md" in result.stderr
    assert not (release_repo / "dist").exists()


def test_tag_must_point_at_head(release_repo):
    result = release(release_repo, "--tag", "--dry-run")
    assert result.returncode == 2
    assert "v1.2.3" in result.stderr
    git(release_repo, "tag", "v1.2.3", "HEAD~1")
    result = release(release_repo, "--tag", "--dry-run")
    assert result.returncode == 2
    assert "v1.2.3" in result.stderr


def test_publish_needs_tag_mode(release_repo):
    result = release(release_repo, "--publish", "--snapshot", "--dry-run")
    assert result.returncode == 2
    assert "--publish" in result.stderr


def test_unknown_option_refused(release_repo):
    result = release(release_repo, "--nope", "--dry-run")
    assert result.returncode == 2
    assert "--nope" in result.stderr


def test_missing_tool_named(release_repo, monkeypatch):
    bin_dir = release_repo.parent / "bin"
    (bin_dir / "lipo").unlink()
    for tool in ("bash", "env", "git", "grep", "sort", "tr", "cut", "dirname", "cat", "id",
                 "shasum", "python3", "awk", "head", "ls", "sh", "uname", "mkdir", "rm", "mv"):
        found = shutil.which(tool)
        if found:
            (bin_dir / tool).symlink_to(found)
    monkeypatch.setenv("PATH", str(bin_dir))
    result = release(release_repo, "--snapshot", "--dry-run")
    assert result.returncode == 2
    assert "lipo" in result.stderr


def index_of(lines, *needles):
    for i, line in enumerate(lines):
        if all(n in line for n in needles):
            return i
    raise AssertionError(f"no line with {needles}:\n" + "\n".join(lines))


def test_dry_run_plan(release_repo):
    result = release(release_repo, "--snapshot", "--dry-run")
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    steps = []
    for target, platform in zip(LINUX, ("linux/amd64", "linux/arm64")):
        steps.append(index_of(
            lines, "--platform " + platform,
            "cargo auditable build --release --locked -p bammetrics-cli --features pdf --target " + target,
        ))
    for target in ("aarch64-apple-darwin", "x86_64-apple-darwin"):
        steps.append(index_of(
            lines, "rustup run 1.100.0 cargo build", "--features pdf", "--target " + target))
    steps.append(index_of(lines, "lipo -create"))
    for target in (*LINUX, "universal-apple-darwin"):
        steps.append(index_of(lines, "tar ", f"bammetrics-1.2.3-{target}.tar.gz"))
    steps.append(index_of(lines, "cargo cyclonedx"))
    steps.append(index_of(lines, "shasum -a 256"))
    steps.append(index_of(lines, "brew_formula.py"))
    assert steps == sorted(steps) and len(set(steps)) == len(steps)
    assert not any("gh release" in line for line in lines)
    assert (release_repo / "dist").exists() is False


def test_dry_run_lists_the_embed_build_and_tarballs(release_repo):
    """bammetrics-embed is built in the container of each musl target and on the host
    for each macOS architecture, lipo'd, packed and listed in SHA256SUMS."""
    lines = planned(release_repo, "--snapshot")
    for target, platform in zip(LINUX, ("linux/amd64", "linux/arm64")):
        build = lines[index_of(lines, "--platform " + platform, "cargo auditable build")]
        assert f"cargo rustc --release --locked -p bammetrics-embed --lib --crate-type staticlib --target {target}" in build
        assert "--print native-static-libs" in build
        index_of(lines, f"self-check libbammetrics {target}")
    mac = [i for i, l in enumerate(lines) if "cargo rustc --release --locked -p bammetrics-embed --lib" in l and "apple-darwin" in l]
    assert len(mac) == 2
    for target in ("aarch64-apple-darwin", "x86_64-apple-darwin"):
        assert any(f"--target {target}" in lines[i] and "--print native-static-libs" in lines[i] for i in mac)
    lipo = [i for i, l in enumerate(lines) if "lipo -create" in l and "libbammetrics" in l]
    assert len(lipo) == 2
    name = index_of(lines, "install_name_tool -id @rpath/libbammetrics.dylib")
    sign = index_of(lines, "codesign --force --sign -")
    assert max(mac) < min(lipo) < name < sign
    tars = []
    for target in (*LINUX, "universal-apple-darwin"):
        tars.append(index_of(lines, "tar ", f"libbammetrics-1.2.3-{target}.tar.gz"))
    assert tars == sorted(tars) and tars[0] > index_of(lines, "tar ", f"bammetrics-1.2.3-{LINUX[0]}.tar.gz")
    sums = lines[index_of(lines, "shasum -a 256")]
    for target in (*LINUX, "universal-apple-darwin"):
        assert f"libbammetrics-1.2.3-{target}.tar.gz" in sums
        assert f"libbammetrics-1.2.3-{target}.tar.gz" in "\n".join(lines[index_of(lines, "leak check"):])
    assert index_of(lines, "leak check") < index_of(lines, "shasum -a 256")


def test_publish_uploads_the_embed_tarballs(release_repo):
    git(release_repo, "tag", "v1.2.3")
    lines = planned(release_repo, "--tag", "--publish")
    create = lines[index_of(lines, "gh release create v1.2.3")]
    for target in (*LINUX, "universal-apple-darwin"):
        assert f"libbammetrics-1.2.3-{target}.tar.gz" in create


def test_blocked_target_skips_its_embed_tarball(release_repo):
    result = release(release_repo, "--snapshot", "--dry-run",
                     env={"BLOCKED_TARGETS": "aarch64-unknown-linux-musl"})
    assert result.returncode == 0, result.stderr
    plan = [l for l in result.stdout.splitlines() if "brew_formula.py" not in l]
    assert not any("libbammetrics-1.2.3-aarch64-unknown-linux-musl" in l for l in plan)
    assert any("libbammetrics-1.2.3-x86_64-unknown-linux-musl" in l for l in plan)


def test_dry_run_publish_line(release_repo):
    git(release_repo, "tag", "v1.2.3")
    result = release(release_repo, "--tag", "--publish", "--dry-run")
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    assert "dist/v1.2.3" in result.stdout
    assert index_of(lines, "gh release create v1.2.3") > index_of(lines, "shasum -a 256")


def test_blocked_target_skipped(release_repo):
    result = release(
        release_repo, "--snapshot", "--dry-run",
        env={"BLOCKED_TARGETS": "aarch64-unknown-linux-musl"},
    )
    assert result.returncode == 0, result.stderr
    plan = [l for l in result.stdout.splitlines() if "brew_formula.py" not in l]
    assert not any("aarch64-unknown-linux-musl" in l for l in plan)
    assert result.stderr.count("aarch64-unknown-linux-musl") == 1
    assert "x86_64-unknown-linux-musl" in result.stdout


def test_sbom_line_in_dry_run(release_repo):
    result = release(release_repo, "--snapshot", "--dry-run")
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    sbom = index_of(lines, "cargo cyclonedx")
    assert "--spec-version 1.5" in lines[sbom]
    assert "crates/cli/Cargo.toml" in lines[sbom]
    assert "bammetrics-1.2.3.cdx.json" in "\n".join(lines)
    assert sbom < index_of(lines, "shasum -a 256") < index_of(lines, "brew_formula.py")


def test_sums_list_only_planned_files(release_repo, tmp_path):
    (tmp_path / "bin" / "docker").write_text(
        '#!/bin/sh\ncase "$*" in *cyclonedx*) echo \'{"metadata": {}}\' > "$SBOM_STUB" ;; esac\nexit 0\n')
    sha = subprocess.run(["git", "-C", str(release_repo), "rev-parse", "--short", "HEAD"],
                         capture_output=True, text=True).stdout.strip()
    out = release_repo / "dist" / f"1.2.3-{sha}"
    out.mkdir(parents=True)
    touch = out / "bammetrics-1.2.3.cdx.json"
    (out / "bammetrics-1.2.3-aarch64-unknown-linux-musl.tar.gz").write_text("stale")
    (out / "bammetrics-0.0.1.cdx.json").write_text("stale")
    result = release(
        release_repo, "--snapshot",
        env={"BLOCKED_TARGETS": " ".join((*LINUX, *GNU, "universal-apple-darwin")), "SBOM_STUB": str(touch)},
    )
    assert result.returncode == 0, result.stderr
    assert not list(out.glob("*.tar.gz"))
    assert not (out / "bammetrics-0.0.1.cdx.json").exists()
    sums = (out / "SHA256SUMS").read_text()
    assert "aarch64" not in sums and "0.0.1" not in sums
    assert sums.split()[1:] == ["bammetrics-1.2.3.cdx.json"]


# scripts/brew_formula.py

BREW = ROOT / "scripts" / "brew_formula.py"
TARGETS = ("universal-apple-darwin", "x86_64-unknown-linux-musl", "aarch64-unknown-linux-musl")


def sums_file(tmp_path, targets=TARGETS, version="0.34.2"):
    lines = [f"{str(i) * 64}  bammetrics-{version}-{t}.tar.gz" for i, t in enumerate(targets, 1)]
    path = tmp_path / "SHA256SUMS"
    path.write_text("\n".join(lines) + "\n")
    return path


def brew(tmp_path, sums, *extra):
    out = tmp_path / "bammetrics.rb"
    result = subprocess.run(
        [sys.executable, str(BREW), "0.34.2", str(sums), str(out), *extra],
        capture_output=True, text=True)
    return result, out


def test_formula_from_sums(tmp_path):
    result, out = brew(tmp_path, sums_file(tmp_path))
    assert result.returncode == 0, result.stderr
    text = out.read_text()
    base = "https://github.com/nuin/bammetrics/releases/download/v0.34.2/bammetrics-0.34.2-"
    for want in (
        "class Bammetrics < Formula", 'version "0.34.2"',
        'homepage "https://github.com/nuin/bammetrics"',
        "on_macos do", "on_linux do", "on_intel do", "on_arm do",
        f'url "{base}universal-apple-darwin.tar.gz"', "1" * 64,
        f'url "{base}x86_64-unknown-linux-musl.tar.gz"', "2" * 64,
        f'url "{base}aarch64-unknown-linux-musl.tar.gz"', "3" * 64,
        'bin.install "bammetrics"',
        "test do", 'shell_output("#{bin}/bammetrics --version")', "0.34.2",
    ):
        assert want in text, want
    assert 'license any_of: ["MIT", "Apache-2.0"]' in text


def test_formula_missing_target(tmp_path):
    result, out = brew(tmp_path, sums_file(tmp_path, TARGETS[:2]))
    assert result.returncode == 2
    assert "aarch64-unknown-linux-musl" in result.stderr
    assert not out.exists()


def test_formula_skips_blocked_target(tmp_path):
    result, out = brew(tmp_path, sums_file(tmp_path, TARGETS[:2]),
                       "--skip", "aarch64-unknown-linux-musl")
    assert result.returncode == 0, result.stderr
    text = out.read_text()
    assert "aarch64" not in text and "on_intel do" in text and "x86_64-unknown-linux-musl" in text


EXPECTED_SERIAL = "d4ca3c70-334d-5979-a8e3-59e98d8aaf5c"


def test_sbom_pin_sets_timestamp_and_serial(tmp_path):
    sys.path.insert(0, str(ROOT / "scripts"))
    sbom_pin = importlib.import_module("sbom_pin")
    sha = "e8e34200000000000000000000000000000000aa"
    source = (
        '{\n  "bomFormat": "CycloneDX",\n  "serialNumber": "urn:uuid:random",\n'
        '  "metadata": {\n    "timestamp": "2026-11-27T01:57:27.097447295Z"\n  },\n'
        '  "components": []\n}'
    )
    text = sbom_pin.pin(source, sha, "1795000000")
    assert text == source.replace("urn:uuid:random", "urn:uuid:" + EXPECTED_SERIAL).replace(
        "2026-11-27T01:57:27.097447295Z", "2026-11-18T11:06:40Z"
    )
    assert sbom_pin.pin(source, sha, "1795000000") == text
    path = tmp_path / "x.cdx.json"
    path.write_text(source)
    assert sbom_pin.main(["sbom_pin.py", str(path), sha, "1795000000"]) == 0
    assert path.read_text() == text


# Review fixes: no host path in artifacts, licences, publish checks, pins.

def planned(repo, *args, env=None):
    result = release(repo, *args, "--dry-run", env=env)
    assert result.returncode == 0, result.stderr
    return result.stdout.splitlines()


def test_sbom_container_mounts_repo_at_build(release_repo):
    lines = planned(release_repo, "--snapshot")
    sbom = lines[index_of(lines, "cargo cyclonedx") - 0]
    assert "/build" in sbom
    assert f"{release_repo}:{release_repo}" not in sbom
    assert "-w /build" in sbom


def test_leak_check_in_plan_before_sums(release_repo):
    lines = planned(release_repo, "--snapshot")
    assert index_of(lines, "leak check") < index_of(lines, "shasum -a 256")


def stub_sbom(release_repo, tmp_path, text):
    sha = subprocess.run(["git", "-C", str(release_repo), "rev-parse", "--short", "HEAD"],
                         capture_output=True, text=True).stdout.strip()
    out = release_repo / "dist" / f"1.2.3-{sha}"
    out.mkdir(parents=True)
    (tmp_path / "bin" / "docker").write_text(
        f'#!/bin/sh\ncase "$*" in *cyclonedx*) echo \'{text}\' > "$SBOM_STUB" ;; esac\nexit 0\n')
    env = {"BLOCKED_TARGETS": " ".join((*LINUX, *GNU, "universal-apple-darwin")),
           "SBOM_STUB": str(out / "bammetrics-1.2.3.cdx.json")}
    return out, env


def test_leak_check_fires_on_repo_path(release_repo, tmp_path):
    out, env = stub_sbom(release_repo, tmp_path,
                         '{"metadata": {}, "ref": "path+file://%s/crates/x"}' % release_repo)
    result = release(release_repo, "--snapshot", env=env)
    assert result.returncode == 1
    assert "cdx.json" in result.stderr and str(release_repo) in result.stderr
    assert not (out / "SHA256SUMS").exists()


def test_leak_check_fires_on_home(release_repo, tmp_path):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}, "p": "/home/zed/x"}')
    result = release(release_repo, "--snapshot", env={**env, "HOME": "/home/zed"})
    assert result.returncode == 1
    assert "/home/zed" in result.stderr


def test_leak_check_passes_clean(release_repo, tmp_path):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}}')
    result = release(release_repo, "--snapshot", env=env)
    assert result.returncode == 0, result.stderr
    assert (out / "SHA256SUMS").exists()
    info = (out / "BUILDINFO").read_text()
    assert "cargo_auditable " + release_env()["CARGO_AUDITABLE_VERSION"] in info
    assert "cargo_cyclonedx " + release_env()["CARGO_CYCLONEDX_VERSION"] in info


def test_tarballs_get_both_licences(release_repo):
    lines = planned(release_repo, "--snapshot")
    assert any("rm -f" in l and "SHA256SUMS" in l and "BUILDINFO" in l for l in lines)
    text = (ROOT / "scripts" / "release.sh").read_text()
    assert "LICENSE-MIT LICENSE-APACHE" in text


def test_tool_versions_pinned(release_repo):
    lines = planned(release_repo, "--snapshot")
    env = release_env()
    auditable = lines[index_of(lines, "cargo auditable build")]
    cyclonedx = lines[index_of(lines, "cargo cyclonedx")]
    assert "cargo install --locked cargo-auditable@" + env["CARGO_AUDITABLE_VERSION"] in auditable
    assert "cargo install --locked cargo-cyclonedx@" + env["CARGO_CYCLONEDX_VERSION"] in cyclonedx
    assert "exit 1" in auditable and "exit 1" in cyclonedx


def test_dry_run_publish_plan_verifies_tag_and_drafts(release_repo):
    git(release_repo, "tag", "v1.2.3")
    lines = planned(release_repo, "--tag", "--publish")
    ls = index_of(lines, "git ls-remote --tags origin")
    assert ls < index_of(lines, "--platform")
    create = lines[index_of(lines, "gh release create v1.2.3")]
    assert "--draft" in create and "--verify-tag" in create
    assert index_of(lines, "gh release edit v1.2.3", "--draft=false") > index_of(lines, "gh release create")


@pytest.mark.parametrize("env", [
    {"BLOCKED_TARGETS": "aarch64-unknown-linux-musl"},
    {"BLOCKED_ARTIFACTS": "image"},
])
def test_publish_refuses_blocked_without_allow(release_repo, env):
    git(release_repo, "tag", "v1.2.3")
    result = release(release_repo, "--tag", "--publish", "--dry-run", env=env)
    assert result.returncode == 2, result.stdout
    assert "--allow-blocked" in result.stderr
    assert "gh release" not in result.stdout


def test_publish_with_allow_blocked_plans_the_release(release_repo):
    git(release_repo, "tag", "v1.2.3")
    lines = planned(release_repo, "--tag", "--publish", "--allow-blocked",
                    env={"BLOCKED_TARGETS": "aarch64-unknown-linux-musl"})
    create = lines[index_of(lines, "gh release create v1.2.3")]
    assert "aarch64-unknown-linux-musl" not in create


def test_allow_blocked_needs_publish(release_repo):
    result = release(release_repo, "--snapshot", "--dry-run", "--allow-blocked")
    assert result.returncode == 2
    assert "--allow-blocked needs --publish" in result.stderr


def test_publish_refuses_when_origin_lacks_tag(release_repo, tmp_path):
    git(release_repo, "tag", "v1.2.3")
    bare = tmp_path / "origin.git"
    subprocess.run(["git", "init", "-q", "--bare", str(bare)], check=True)
    git(release_repo, "remote", "add", "origin", str(bare))
    result = release(release_repo, "--tag", "--publish")
    assert result.returncode == 2
    assert "v1.2.3" in result.stderr and "origin" in result.stderr


def test_publish_refuses_when_origin_tag_is_another_commit(release_repo, tmp_path):
    git(release_repo, "tag", "v1.2.3")
    bare = tmp_path / "origin.git"
    subprocess.run(["git", "init", "-q", "--bare", str(bare)], check=True)
    git(release_repo, "remote", "add", "origin", str(bare))
    git(release_repo, "push", "-q", "origin", "HEAD~1:refs/tags/v1.2.3")
    result = release(release_repo, "--tag", "--publish")
    assert result.returncode == 2
    assert "not" in result.stderr


def test_empty_release_notes_refused(release_repo):
    (release_repo / "CHANGELOG.md").write_text("# Changelog\n\n## 1.2.3\n\n## 1.2.2\n\nOld.\n")
    git(release_repo, "commit", "-q", "-am", "empty notes")
    git(release_repo, "tag", "v1.2.3")
    result = release(release_repo, "--tag", "--publish", "--dry-run")
    assert result.returncode == 2
    assert "notes" in result.stderr


def test_untracked_file_under_crates_refused(release_repo):
    (release_repo / "crates" / "core").mkdir(parents=True)
    (release_repo / "crates" / "core" / "stray.rs").write_text("x\n")
    result = release(release_repo, "--snapshot", "--dry-run")
    assert result.returncode == 2
    assert "stray.rs" in result.stderr


def test_stale_sums_removed_at_start(release_repo, tmp_path):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}, "p": "%s"}' % release_repo)
    (out / "SHA256SUMS").write_text("old\n")
    (out / "BUILDINFO").write_text("old\n")
    result = release(release_repo, "--snapshot", env=env)
    assert result.returncode == 1
    assert not (out / "SHA256SUMS").exists()
    assert (out / "BUILDINFO").read_text() != "old\n"


def _pyproject():
    import tomllib

    return tomllib.loads((ROOT / "pyproject.toml").read_text())


def test_pyproject_abi3():
    project = _pyproject()
    assert project["project"]["requires-python"] == ">=3.11"
    features = project["tool"]["maturin"]["features"]
    assert "pyo3/abi3-py311" in features
    assert "pdf" in features and "parquet" in features


def test_pyproject_classifiers():
    classifiers = _pyproject()["project"]["classifiers"]
    for minor in range(11, 15):
        assert f"Programming Language :: Python :: 3.{minor}" in classifiers
    assert "Programming Language :: Python :: 3 :: Only" in classifiers


# Wheels and the sdist: a stand-in maturin that logs its argv and writes what maturin writes.

MATURIN = """#!/usr/bin/env python3
import io, os, sys, tarfile, zipfile
args = sys.argv[1:]
with open(os.environ["MATURIN_LOG"], "a") as log:
    log.write(" ".join(args) + "\\n")
if args == ["--version"]:
    print("maturin " + os.environ["MATURIN_PIN"])
    sys.exit(0)
out = args[args.index("--out") + 1]
os.makedirs(out, exist_ok=True)
version = "1.2.3"
if args[0] == "sdist":
    with tarfile.open(os.path.join(out, f"bammetrics-{version}.tar.gz"), "w:gz") as tar:
        for name in ("PKG-INFO", "pyproject.toml", "Cargo.lock", "Cargo.toml", "LICENSE-MIT", "LICENSE-APACHE",
                     "README.md", "crates/core/Cargo.toml", "crates/verdict/Cargo.toml", "crates/report/Cargo.toml",
                     "crates/formats/Cargo.toml", "crates/pdf/Cargo.toml", "crates/cli/Cargo.toml",
                     "crates/py/Cargo.toml", "vendor/noodles-cram/Cargo.toml"):
            data = b"x"
            info = tarfile.TarInfo(f"bammetrics-{version}/{name}")
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    sys.exit(0)
target = args[args.index("--target") + 1]
tag = {
    "universal2-apple-darwin": "macosx_11_0_universal2",
    "x86_64-unknown-linux-gnu": "manylinux2014_x86_64.manylinux_2_17_x86_64",
    "aarch64-unknown-linux-gnu": "manylinux2014_aarch64.manylinux_2_17_aarch64",
}[target]
with zipfile.ZipFile(os.path.join(out, f"bammetrics-{version}-cp311-abi3-{tag}.whl"), "w") as z:
    z.writestr("bammetrics/__init__.pyi", "")
    z.writestr(f"bammetrics/bammetrics.abi3.so", target)
"""
FILE = """#!/bin/sh
for last; do :; done
case "$(cat "$last" 2>/dev/null)" in
  x86_64-*) echo "$last: ELF 64-bit LSB shared object, x86-64" ;;
  aarch64-*) echo "$last: ELF 64-bit LSB shared object, ARM aarch64" ;;
esac
exit 0
"""
LIPO = """#!/bin/sh
case "$1" in -archs) echo "x86_64 arm64" ;; esac
exit 0
"""
WHEELS = (
    "bammetrics-1.2.3-cp311-abi3-macosx_11_0_universal2.whl",
    "bammetrics-1.2.3-cp311-abi3-manylinux2014_x86_64.manylinux_2_17_x86_64.whl",
    "bammetrics-1.2.3-cp311-abi3-manylinux2014_aarch64.manylinux_2_17_aarch64.whl",
    "bammetrics-1.2.3.tar.gz",
)
ALL_BLOCKED = " ".join((*LINUX, *GNU, "universal-apple-darwin"))


@pytest.fixture
def maturin_env(release_repo, tmp_path):
    venv = tmp_path / "venv"
    (venv / "bin").mkdir(parents=True)
    (venv / "bin" / "maturin").write_text(MATURIN)
    (venv / "bin" / "maturin").chmod(0o755)
    for name, text in (("file", FILE), ("lipo", LIPO)):
        (tmp_path / "bin" / name).write_text(text)
    return {"RELEASE_VENV": str(venv), "MATURIN_LOG": str(tmp_path / "maturin.log"),
            "MATURIN_PIN": release_env()["MATURIN_VERSION"], "BLOCKED_TARGETS": ALL_BLOCKED,
            "BLOCKED_ARTIFACTS": ""}


def test_dry_run_plans_wheels(release_repo):
    lines = planned(release_repo, "--snapshot")
    sbom = index_of(lines, "cargo cyclonedx")
    steps = [
        index_of(lines, "maturin build --release --target universal2-apple-darwin"),
        index_of(lines, "maturin build --release --zig --target x86_64-unknown-linux-gnu --compatibility manylinux2014"),
        index_of(lines, "maturin build --release --zig --target aarch64-unknown-linux-gnu --compatibility manylinux2014"),
        index_of(lines, "maturin sdist"),
        index_of(lines, "shasum -a 256"),
    ]
    assert sbom < steps[0]
    assert steps == sorted(steps) and len(set(steps)) == len(steps)
    sums = lines[steps[-1]]
    for name in ("macosx_*universal2*.whl", "manylinux*_x86_64*.whl", "manylinux*_aarch64*.whl", "bammetrics-1.2.3.tar.gz"):
        assert name in sums
    pin = release_env()["MATURIN_VERSION"]
    assert any("pip install --require-hashes -r scripts/maturin-requirements.txt" in l for l in lines)
    assert pin in (ROOT / "scripts" / "maturin-requirements.txt").read_text()


def test_blocked_artifact_skips_wheel(release_repo):
    full = planned(release_repo, "--snapshot")
    result = release(release_repo, "--snapshot", "--dry-run",
                     env={"BLOCKED_ARTIFACTS": "wheel-linux-aarch64"})
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    dropped = [l for l in full if l not in lines]
    assert dropped and all("aarch64-unknown-linux-gnu" in l or "manylinux*_aarch64" in l or "wheel-linux-aarch64" in l
                           for l in dropped if "shasum" not in l)
    assert not any("--target aarch64-unknown-linux-gnu" in l for l in lines)
    assert any("--target x86_64-unknown-linux-gnu" in l for l in lines)
    assert any("maturin sdist" in l for l in lines)
    assert "wheel-linux-aarch64" in result.stderr


def test_unknown_blocked_artifact_refused(release_repo):
    result = release(release_repo, "--snapshot", "--dry-run", env={"BLOCKED_ARTIFACTS": "wheel-windows"})
    assert result.returncode == 2
    assert "wheel-windows" in result.stderr
    assert not (release_repo / "dist").exists()


def test_missing_linux_gnu_target_refused(release_repo, tmp_path):
    (tmp_path / "bin" / "rustup").write_text(
        "#!/bin/sh\ncase \"$*\" in \"target list\"*) printf 'aarch64-apple-darwin\\nx86_64-apple-darwin\\n' ;; esac\n")
    result = release(release_repo, "--snapshot", "--dry-run")
    assert result.returncode == 2
    assert "x86_64-unknown-linux-gnu" in result.stderr
    ok = release(release_repo, "--snapshot", "--dry-run",
                 env={"BLOCKED_ARTIFACTS": "wheel-linux-x86_64 wheel-linux-aarch64", "BLOCKED_TARGETS": " ".join(GNU)})
    assert ok.returncode == 0, ok.stderr


def test_sha256sums_lists_wheels(release_repo, tmp_path, maturin_env):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}}')
    result = release(release_repo, "--snapshot", env={**maturin_env, "SBOM_STUB": env["SBOM_STUB"]})
    assert result.returncode == 0, result.stderr
    names = sorted(line.split()[1] for line in (out / "SHA256SUMS").read_text().splitlines())
    assert names == sorted((*WHEELS, "bammetrics-1.2.3.cdx.json", "bammetrics-1.2.3-src.tar.gz",
                            "bioconda-meta.yaml", "bioconda-build.sh"))
    for name in WHEELS:
        assert (out / name).is_file()
    assert not (out / ".work").exists()
    log = (tmp_path / "maturin.log").read_text()
    assert "build --release --zig --target x86_64-unknown-linux-gnu --compatibility manylinux2014" in log
    assert "--locked --out" in log
    assert "maturin " + maturin_env["MATURIN_PIN"] in (out / "BUILDINFO").read_text()


def test_wheel_without_stub_fails_self_check(release_repo, tmp_path, maturin_env):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}}')
    maturin = Path(maturin_env["RELEASE_VENV"]) / "bin" / "maturin"
    maturin.write_text(maturin.read_text().replace('z.writestr("bammetrics/__init__.pyi", "")', "pass"))
    result = release(release_repo, "--snapshot", env={**maturin_env, "SBOM_STUB": env["SBOM_STUB"]})
    assert result.returncode == 1
    assert "__init__.pyi" in result.stderr
    assert not list(out.glob("*.whl")) and not (out / "SHA256SUMS").exists()


def test_leak_check_reads_wheels(release_repo, tmp_path, maturin_env):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}}')
    maturin = Path(maturin_env["RELEASE_VENV"]) / "bin" / "maturin"
    maturin.write_text(maturin.read_text().replace(
        'z.writestr(f"bammetrics/bammetrics.abi3.so", target)',
        f'z.writestr("bammetrics/bammetrics.abi3.so", target)\n    z.writestr("bammetrics/leak.txt", "{release_repo}")'))
    result = release(release_repo, "--snapshot", env={**maturin_env, "SBOM_STUB": env["SBOM_STUB"]})
    assert result.returncode == 1
    assert ".whl" in result.stderr and str(release_repo) in result.stderr


def test_ignored_file_under_vendor_refused(release_repo):
    (release_repo / "vendor" / "noodles-cram" / "target").mkdir(parents=True)
    (release_repo / "vendor" / "noodles-cram" / "target" / "junk.o").write_text("x")
    (release_repo / ".gitignore").write_text("target/\n")
    git(release_repo, "add", ".gitignore")
    git(release_repo, "commit", "-q", "-m", "ignore")
    result = release(release_repo, "--snapshot", "--dry-run")
    assert result.returncode == 2
    assert "junk.o" in result.stderr


def test_sdist_with_extra_vendor_file_fails(release_repo, tmp_path, maturin_env):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}}')
    maturin = Path(maturin_env["RELEASE_VENV"]) / "bin" / "maturin"
    maturin.write_text(maturin.read_text().replace(
        '"vendor/noodles-cram/Cargo.toml"):', '"vendor/noodles-cram/Cargo.toml", "vendor/stray.o"):'))
    result = release(release_repo, "--snapshot", env={**maturin_env, "SBOM_STUB": env["SBOM_STUB"]})
    assert result.returncode == 1
    assert "stray.o" in result.stderr


def test_maturin_mismatch_refused_before_any_docker_call(release_repo, tmp_path, maturin_env):
    docker_log = tmp_path / "docker.log"
    (tmp_path / "bin" / "docker").write_text(f'#!/bin/sh\necho "$@" >> {docker_log}\nexit 0\n')
    real = shutil.which("python3")
    shim = tmp_path / "bin" / "python3"
    shim.write_text(f'#!/bin/sh\n[ "$1 $2" = "-m venv" ] && exit 0\nexec {real} "$@"\n')
    shim.chmod(0o755)
    pip = Path(maturin_env["RELEASE_VENV"]) / "bin" / "pip"
    pip.write_text("#!/bin/sh\nexit 1\n")
    pip.chmod(0o755)
    result = release(release_repo, "--snapshot",
                     env={**maturin_env, "MATURIN_PIN": "0.0.1", "BLOCKED_TARGETS": ""})
    assert result.returncode == 2
    assert "maturin" in result.stderr
    assert not docker_log.exists()


def test_blocked_wheel_absent_from_sums(release_repo, tmp_path, maturin_env):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}}')
    result = release(release_repo, "--snapshot",
                     env={**maturin_env, "SBOM_STUB": env["SBOM_STUB"], "BLOCKED_ARTIFACTS": "wheel-linux-aarch64"})
    assert result.returncode == 0, result.stderr
    sums = (out / "SHA256SUMS").read_text()
    assert "aarch64" not in sums and "x86_64" in sums and "universal2" in sums
    assert not list(out.glob("*aarch64*.whl"))


# PyPI upload under --publish, dry run only.

def upload_line(lines):
    return lines[index_of(lines, "maturin upload --non-interactive")]


def test_publish_dry_run_plans_upload(release_repo):
    git(release_repo, "tag", "v1.2.3")
    result = release(release_repo, "--tag", "--publish", "--dry-run")
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    assert sum("maturin upload" in l for l in lines) == 1
    line = upload_line(lines)
    for name in ("macosx_*universal2*.whl", "manylinux*_x86_64*.whl", "manylinux*_aarch64*.whl", "bammetrics-1.2.3.tar.gz"):
        assert "dist/v1.2.3/" in line and name in line
    assert "--repository" not in line
    assert index_of(lines, "maturin upload") > index_of(lines, "gh release edit v1.2.3", "--draft=false")
    assert TOKEN not in result.stdout + result.stderr


def test_publish_testpypi(release_repo):
    git(release_repo, "tag", "v1.2.3")
    result = release(release_repo, "--tag", "--publish", "--testpypi", "--dry-run")
    assert result.returncode == 0, result.stderr
    assert "--repository testpypi" in upload_line(result.stdout.splitlines())
    assert TOKEN not in result.stdout + result.stderr


def test_publish_needs_token(release_repo, tmp_path, monkeypatch):
    git(release_repo, "tag", "v1.2.3")
    monkeypatch.delenv("MATURIN_PYPI_TOKEN")
    log = tmp_path / "calls.log"
    for name in ("docker", "maturin"):
        (tmp_path / "bin" / name).write_text(f'#!/bin/sh\necho "$0 $*" >> {log}\n')
        (tmp_path / "bin" / name).chmod(0o755)
    result = release(release_repo, "--tag", "--publish", "--dry-run")
    assert result.returncode == 2
    assert "MATURIN_PYPI_TOKEN" in result.stderr
    assert not log.exists()


def test_testpypi_needs_publish(release_repo):
    result = release(release_repo, "--snapshot", "--testpypi", "--dry-run")
    assert result.returncode == 2
    assert "--testpypi" in result.stderr


def test_blocked_wheel_not_uploaded(release_repo):
    git(release_repo, "tag", "v1.2.3")
    result = release(release_repo, "--tag", "--publish", "--allow-blocked", "--dry-run",
                     env={"BLOCKED_ARTIFACTS": "wheel-macos"})
    assert result.returncode == 0, result.stderr
    line = upload_line(result.stdout.splitlines())
    assert "universal2" not in line and "manylinux*_x86_64*" in line and "tar.gz" in line


BUILD_IMAGE = ROOT / "scripts" / "build-image.sh"
IMAGE_ARCHES = ("x86_64", "aarch64")


def image_dist(tmp_path, arches=IMAGE_ARCHES):
    dist = tmp_path / "dist"
    dist.mkdir()
    (dist / "BUILDINFO").write_text("commit 0123456789abcdef0123456789abcdef01234567\n")
    for arch in arches:
        name = f"bammetrics-1.2.3-{arch}-unknown-linux-musl"
        pkg = tmp_path / "pkg" / name
        pkg.mkdir(parents=True)
        (pkg / "bammetrics").write_text("binary\n")
        subprocess.run(["tar", "-czf", str(dist / f"{name}.tar.gz"), "-C", str(pkg.parent), name], check=True)
    return dist


def run_build_image(tmp_path, dist):
    log = tmp_path / "docker.log"
    docker = tmp_path / "bin" / "docker"
    docker.parent.mkdir(exist_ok=True)
    docker.write_text(f'#!/bin/sh\necho "$*" >> {log}\n')
    docker.chmod(0o755)
    env = dict(os.environ, PATH=f"{docker.parent}{os.pathsep}{os.environ['PATH']}")
    result = subprocess.run([str(BUILD_IMAGE), str(dist)], cwd=tmp_path, env=env, capture_output=True, text=True)
    return result, log


def test_build_image_never_pushes(tmp_path):
    result, log = run_build_image(tmp_path, image_dist(tmp_path))
    assert result.returncode == 0, result.stderr
    calls = [line for line in log.read_text().splitlines() if line.startswith("buildx build")]
    assert len(calls) == 2
    assert "--platform linux/arm64" in calls[0] and "-t bammetrics:1.2.3-arm64" in calls[0]
    assert "--platform linux/amd64" in calls[1] and "-t bammetrics:1.2.3-amd64" in calls[1]
    for call in calls:
        assert "--load" in call.split()
        assert "--build-arg IMAGE_BASE=" + release_env()["IMAGE_BASE"] in call
        assert "--build-arg IMAGE_PACKAGES=" + release_env()["IMAGE_PACKAGES"] in call
    words = log.read_text().split()
    assert not {"push", "--push", "login"} & set(words)
    assert not any("--output" in w or "type=registry" in w for w in words)


def test_build_image_needs_tarballs(tmp_path):
    result, log = run_build_image(tmp_path, image_dist(tmp_path, arches=("x86_64",)))
    assert result.returncode == 2
    assert "bammetrics-*-aarch64-unknown-linux-musl.tar.gz" in result.stderr
    assert not log.exists()


def test_dockerfile_pins_base():
    lines = (ROOT / "Dockerfile").read_text().splitlines()
    froms = [line for line in lines if line.startswith("FROM ")]
    assert froms == ["FROM ${IMAGE_BASE}"]
    assert "@sha256:" in release_env()["IMAGE_BASE"]
    assert release_env()["IMAGE_BASE"] == release_env()["RUNNER_IMAGE"]
    assert not [line for line in lines if line.startswith("ENTRYPOINT")]


def test_image_packages_pinned():
    lines = (ROOT / "Dockerfile").read_text().splitlines()
    adds = [line for line in lines if "apk add" in line]
    assert adds == ["RUN apk add --no-cache ${IMAGE_PACKAGES}"]
    packages = release_env()["IMAGE_PACKAGES"].split()
    assert {p.split("=")[0] for p in packages} == {"bash", "procps-ng", "tzdata"}
    assert all(re.fullmatch(r"[a-z-]+=[0-9a-z.]+-r[0-9]+", p) for p in packages), packages


# The bioconda recipe.

RECIPE = ROOT / "scripts" / "bioconda_recipe.py"
SHA = "ab" * 32
GITHUB_URL = "https://github.com/nuin/bammetrics/archive/refs/tags/v0.34.3.tar.gz"


def run_recipe(out, sha=SHA, url=GITHUB_URL, version="0.34.3"):
    return subprocess.run([sys.executable, str(RECIPE), version, sha, url, str(out)],
                          capture_output=True, text=True)


def test_recipe_fields(tmp_path):
    result = run_recipe(tmp_path / "recipe")
    assert result.returncode == 0, result.stderr
    text = (tmp_path / "recipe" / "meta.yaml").read_text()
    for needle in (
        "name: bammetrics", 'version: "0.34.3"', f"url: {GITHUB_URL}", f"sha256: {SHA}",
        "{{ compiler('rust') }}", "{{ compiler('c') }}", "{{ stdlib('c') }}", "cargo-bundle-licenses",
        "license: MIT OR Apache-2.0", "- LICENSE-MIT", "- LICENSE-APACHE",
        "run_exports:", "pin_subpackage('bammetrics'",
        "bammetrics --version --json", "bammetrics tools --format json",
        "additional-platforms:", "- linux-aarch64", "- osx-arm64",
    ):
        assert needle in text, needle
    assert not any(key in text for key in ("@VERSION@", "@URL@", "@SHA256@"))
    assert (tmp_path / "recipe" / "build.sh").is_file()


@pytest.mark.parametrize("sha", ["a" * 63, "A" * 64, "g" * 64])
def test_recipe_refuses_bad_sha(tmp_path, sha):
    result = run_recipe(tmp_path / "recipe", sha=sha)
    assert result.returncode == 2
    assert "sha256" in result.stderr
    assert not (tmp_path / "recipe").exists()


def test_build_sh_features():
    lines = (ROOT / "packaging" / "bioconda" / "build.sh").read_text().splitlines()
    assert any(l.startswith("cargo-bundle-licenses") and "THIRDPARTY.yml" in l for l in lines)
    assert 'cargo install --locked --no-track --root "$PREFIX" --path crates/cli --features pdf' in lines


def test_dry_run_plans_recipe(release_repo):
    lines = planned(release_repo, "--snapshot")
    archive = index_of(lines, "git archive", "--prefix=bammetrics-1.2.3/")
    recipe = index_of(lines, "bioconda_recipe.py 1.2.3")
    sums = index_of(lines, "shasum -a 256")
    assert archive < recipe < sums
    assert "bammetrics-1.2.3-src.tar.gz" in lines[archive]
    assert "https://github.com/nuin/bammetrics/releases/download/v1.2.3/bammetrics-1.2.3-src.tar.gz" in lines[recipe]
    assert "bammetrics-1.2.3-src.tar.gz" in lines[sums] and "bioconda-meta.yaml" in lines[sums]


def test_blocked_recipe_skips_archive(release_repo):
    result = release(release_repo, "--snapshot", "--dry-run", env={"BLOCKED_ARTIFACTS": "recipe"})
    assert result.returncode == 0, result.stderr
    assert "git archive" not in result.stdout and "bioconda_recipe" not in result.stdout


def test_release_writes_recipe(release_repo, tmp_path):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}}')
    env["BLOCKED_ARTIFACTS"] = NO_PYTHON_ARTIFACTS
    result = release(release_repo, "--snapshot", env=env)
    assert result.returncode == 0, result.stderr
    src = out / "bammetrics-1.2.3-src.tar.gz"
    assert src.is_file()
    names = subprocess.run(["tar", "-tzf", str(src)], capture_output=True, text=True, check=True).stdout
    assert "bammetrics-1.2.3/vendor/noodles-cram/Cargo.toml" in names
    meta = (out / "bioconda" / "meta.yaml").read_text()
    sums = (out / "SHA256SUMS").read_text()
    sha = [l.split()[0] for l in sums.splitlines() if l.endswith("-src.tar.gz")]
    assert len(sha) == 1 and f"sha256: {sha[0]}" in meta
    assert "bioconda-meta.yaml" in sums and "bioconda-build.sh" in sums
    assert "releases/download/v1.2.3/bammetrics-1.2.3-src.tar.gz" in meta
    assert (out / "bioconda-meta.yaml").read_text() == meta


def test_src_tarball_is_reproducible(release_repo, tmp_path):
    out, env = stub_sbom(release_repo, tmp_path, '{"metadata": {}}')
    env["BLOCKED_ARTIFACTS"] = NO_PYTHON_ARTIFACTS
    release(release_repo, "--snapshot", env=env)
    first = (out / "SHA256SUMS").read_text()
    release(release_repo, "--snapshot", env=env)
    assert (out / "SHA256SUMS").read_text() == first


# scripts/conda-build.sh, with a stand-in docker.

CONDA_BUILD = ROOT / "scripts" / "conda-build.sh"


def test_conda_build_runs_pinned_image_on_both_platforms(tmp_path):
    dist = tmp_path / "dist"
    dist.mkdir()
    (dist / "bammetrics-1.2.3-src.tar.gz").write_bytes(b"src")
    log = tmp_path / "docker.log"
    docker = tmp_path / "bin" / "docker"
    docker.parent.mkdir()
    docker.write_text(f'#!/bin/sh\necho "$*" >> {log}\nexit 0\n')
    docker.chmod(0o755)
    env = dict(os.environ, PATH=f"{docker.parent}{os.pathsep}{os.environ['PATH']}", CONDA_BUILD_OUT=str(tmp_path / "out"))
    result = subprocess.run([str(CONDA_BUILD), "--wait", str(dist)], cwd=tmp_path, env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    runs = [l for l in log.read_text().splitlines() if l.startswith("run ")]
    assert len(runs) == 2
    assert "--platform linux/arm64" in runs[0] and "--platform linux/amd64" in runs[1]
    for run in runs:
        assert release_env()["MINIFORGE_IMAGE"] in run
    text = log.read_text()
    assert text.count("-c conda-forge -c bioconda") == 2
    env_values = release_env()
    pins = f"conda-build=={env_values['CONDA_BUILD_VERSION']} conda-forge-pinning=={env_values['CONDA_FORGE_PINNING_VERSION']}"
    assert text.count(pins) == 2
    assert text.count("-m /opt/conda/conda_build_config.yaml") == 2
    # chown runs on any exit, so a failed build leaves nothing root-owned
    for script in text.split("bash -euc")[1:]:
        assert script.index("trap 'chown -R") < script.index("conda install")
        assert "EXIT" in script.split("conda install")[0]
    meta = (tmp_path / "out" / "arm64" / "recipe" / "meta.yaml").read_text()
    assert f"url: file://{dist}/bammetrics-1.2.3-src.tar.gz" in meta
    words = log.read_text().split()
    assert not {"push", "--push", "login"} & set(words)


def test_conda_build_needs_src_tarball(tmp_path):
    (tmp_path / "dist").mkdir()
    result = subprocess.run([str(CONDA_BUILD), str(tmp_path / "dist")], capture_output=True, text=True)
    assert result.returncode == 2
    assert "-src.tar.gz" in result.stderr


def test_recipe_template_pins_rust_and_explains_sha():
    text = (ROOT / "packaging" / "bioconda" / "meta.yaml.in").read_text()
    assert "- rust >=1.92" in text and "{{ compiler('rust') }}" in text
    assert "release asset" in text and "tag tarball" not in text
    assert "recompute" not in (ROOT / "docs" / "release.md").read_text().lower()


# Final review fixes: token isolation, release assets, pins, preflights.

TOKEN_MATURIN = MATURIN.replace(
    "args = sys.argv[1:]\n",
    "args = sys.argv[1:]\n"
    "if args[:1] == ['upload']:\n"
    "    open(os.environ['MATURIN_LOG'], 'a').write('UPLOAD token=' + os.environ.get('MATURIN_PYPI_TOKEN', '') + '\\n')\n"
    "    sys.exit(0)\n"
    "if 'MATURIN_PYPI_TOKEN' in os.environ:\n"
    "    sys.exit(1)\n", 1)


def publish_ready(release_repo, tmp_path, maturin_env):
    git(release_repo, "tag", "v1.2.3")
    bare = tmp_path / "origin.git"
    subprocess.run(["git", "init", "-q", "--bare", str(bare)], check=True)
    git(release_repo, "remote", "add", "origin", str(bare))
    git(release_repo, "push", "-q", "origin", "HEAD:refs/heads/main", "refs/tags/v1.2.3")
    out = release_repo / "dist" / "v1.2.3"
    out.mkdir(parents=True)
    (tmp_path / "bin" / "docker").write_text(
        '#!/bin/sh\ncase "$*" in *cyclonedx*) echo \'{"metadata": {}}\' > "$SBOM_STUB" ;; esac\nexit 0\n')
    gh_log = tmp_path / "gh.log"
    (tmp_path / "bin" / "gh").write_text(f'#!/bin/sh\necho "$@" >> {gh_log}\nexit 0\n')
    maturin = Path(maturin_env["RELEASE_VENV"]) / "bin" / "maturin"
    maturin.write_text(TOKEN_MATURIN)
    return out, {**maturin_env, "SBOM_STUB": str(out / "bammetrics-1.2.3.cdx.json")}, gh_log


def test_token_reaches_only_the_upload(release_repo, tmp_path, maturin_env):
    out, env, gh_log = publish_ready(release_repo, tmp_path, maturin_env)
    # The stand-in builds block every binary target, so the publish needs --allow-blocked.
    result = release(release_repo, "--tag", "--publish", "--allow-blocked", env=env)
    assert result.returncode == 0, result.stderr
    log = (tmp_path / "maturin.log").read_text()
    assert f"UPLOAD token={TOKEN}" in log
    assert log.count("UPLOAD") == 1
    assert TOKEN not in result.stdout + result.stderr
    assert (out / "SHA256SUMS").exists()


def test_every_sums_name_is_uploaded_and_recipe_url_is_the_asset(release_repo, tmp_path, maturin_env):
    out, env, gh_log = publish_ready(release_repo, tmp_path, maturin_env)
    # The stand-in builds block every binary target, so the publish needs --allow-blocked.
    result = release(release_repo, "--tag", "--publish", "--allow-blocked", env=env)
    assert result.returncode == 0, result.stderr
    create = next(l for l in gh_log.read_text().splitlines() if l.startswith("release create"))
    uploaded = {Path(w).name for w in create.split() if w.startswith("dist/v1.2.3/")}
    listed = {l.split()[1] for l in (out / "SHA256SUMS").read_text().splitlines()}
    assert listed <= uploaded
    assert all("/" not in n for n in listed)
    meta = (out / "bioconda" / "meta.yaml").read_text()
    assert "https://github.com/nuin/bammetrics/releases/download/v1.2.3/bammetrics-1.2.3-src.tar.gz" in meta
    src_sha = subprocess.run(["shasum", "-a", "256", str(out / "bammetrics-1.2.3-src.tar.gz")],
                             capture_output=True, text=True).stdout.split()[0]
    assert src_sha in meta


def test_publish_dry_run_uploads_every_listed_name(release_repo):
    git(release_repo, "tag", "v1.2.3")
    lines = planned(release_repo, "--tag", "--publish")
    create = lines[index_of(lines, "gh release create v1.2.3")]
    sums = lines[index_of(lines, "shasum -a 256")]
    for name in ("bammetrics-1.2.3-src.tar.gz", "bioconda-meta.yaml", "bioconda-build.sh"):
        assert name in create and name in sums
    assert "MATURIN_PYPI_TOKEN=<token>" in upload_line(lines)


def test_install_uses_hashes():
    text = (ROOT / "scripts" / "release.sh").read_text()
    assert '--require-hashes -r "$repo/scripts/maturin-requirements.txt"' in text
    reqs = (ROOT / "scripts" / "maturin-requirements.txt").read_text()
    assert f"maturin=={release_env()['MATURIN_VERSION']}" in reqs
    assert reqs.count("--hash=sha256:") >= 5


def test_zig_version_mismatch_refused_before_docker(release_repo, tmp_path):
    docker_log = tmp_path / "docker.log"
    (tmp_path / "bin" / "docker").write_text(f'#!/bin/sh\necho "$@" >> {docker_log}\n')
    (tmp_path / "bin" / "zig").write_text("#!/bin/sh\necho 0.0.1\n")
    result = release(release_repo, "--snapshot", "--dry-run")
    assert result.returncode == 2
    assert "ZIG_VERSION" in result.stderr and "0.0.1" in result.stderr
    assert not docker_log.exists()


def test_publish_refuses_without_gh_login(release_repo, tmp_path):
    git(release_repo, "tag", "v1.2.3")
    docker_log = tmp_path / "docker.log"
    (tmp_path / "bin" / "docker").write_text(f'#!/bin/sh\necho "$@" >> {docker_log}\n')
    (tmp_path / "bin" / "gh").write_text("#!/bin/sh\necho secret-detail >&2\nexit 1\n")
    result = release(release_repo, "--tag", "--publish", "--dry-run")
    assert result.returncode == 2
    assert "gh auth" in result.stderr and "secret-detail" not in result.stderr
    assert not docker_log.exists()


def copied_script(tmp_path, name):
    repo = tmp_path / "scriptrepo"
    (repo / "scripts").mkdir(parents=True, exist_ok=True)
    for f in (name, "release.env"):
        (repo / "scripts" / f).write_text((ROOT / "scripts" / f).read_text())
        (repo / "scripts" / f).chmod(0o755)
    return repo


def test_build_image_refuses_blocked_image(tmp_path):
    repo = copied_script(tmp_path, "build-image.sh")
    result = subprocess.run([str(repo / "scripts" / "build-image.sh"), str(tmp_path)],
                            capture_output=True, text=True, env={**os.environ, "BLOCKED_ARTIFACTS": "image"})
    assert result.returncode == 2
    assert "BLOCKED_ARTIFACTS" in result.stderr


def test_wheel_check_preflight_names_corpus_and_binary(tmp_path):
    repo = copied_script(tmp_path, "wheel-check.sh")
    wheel = tmp_path / "x.whl"
    wheel.write_text("")
    result = subprocess.run([str(repo / "scripts" / "wheel-check.sh"), str(wheel), "python3"],
                            capture_output=True, text=True)
    assert result.returncode == 2
    assert "tests/corpus/out" in result.stderr and "target/release/bammetrics" in result.stderr
    assert not (repo / "target").exists()


# glibc libraries for Linux (scripts/embed-gnu.sh, E7).


def test_dry_run_lists_the_gnu_builds_checks_and_tarballs(release_repo):
    """Both gnu triples are built by scripts/embed-gnu.sh after the macOS libraries,
    checked in the glibc image of their architecture, packed with the glibc Libs.private
    and listed in SHA256SUMS, the leak check and the draft release."""
    lines = planned(release_repo, "--snapshot")
    mac = index_of(lines, "codesign --force --sign -")
    glibc = release_env()["RUST_GLIBC_IMAGE"]
    for target, platform in zip(GNU, ("linux/amd64", "linux/arm64")):
        built = index_of(lines, "scripts/embed-gnu.sh", target)
        assert built > mac
        check = lines[index_of(lines, f"self-check libbammetrics {target}")]
        assert "libbammetrics.so" in check and "libbammetrics.a" in check
        docker = lines[index_of(lines, "--platform " + platform, glibc)]
        assert "embed-gnu.sh --check" in docker
        pc = lines[index_of(lines, "libbammetrics.pc", target)]
        assert f"Libs.private: {GNU_LIBS}" in pc
        tar = index_of(lines, "tar ", f"libbammetrics-1.2.3-{target}.tar.gz")
        assert tar > built
    sums = lines[index_of(lines, "shasum -a 256")]
    scan = "\n".join(lines[index_of(lines, "leak check"):])
    for target in GNU:
        assert f"libbammetrics-1.2.3-{target}.tar.gz" in sums
        assert f"libbammetrics-1.2.3-{target}.tar.gz" in scan


def test_the_glibc_tarballs_are_published_and_need_zig(release_repo, tmp_path):
    git(release_repo, "tag", "v1.2.3")
    lines = planned(release_repo, "--tag", "--publish")
    create = lines[index_of(lines, "gh release create v1.2.3")]
    for target in GNU:
        assert f"libbammetrics-1.2.3-{target}.tar.gz" in create
    (tmp_path / "bin" / "zig").write_text("#!/bin/sh\necho 0.0.1\n")
    wheels = "wheel-linux-x86_64 wheel-linux-aarch64"
    blocked = release(release_repo, "--snapshot", "--dry-run", env={"BLOCKED_ARTIFACTS": wheels})
    assert blocked.returncode == 2 and "ZIG_VERSION" in blocked.stderr
    off = release(release_repo, "--snapshot", "--dry-run",
                  env={"BLOCKED_ARTIFACTS": wheels, "BLOCKED_TARGETS": " ".join(GNU)})
    assert off.returncode == 0, off.stderr


def test_a_blocked_gnu_target_skips_its_build_and_tarball(release_repo):
    result = release(release_repo, "--snapshot", "--dry-run",
                     env={"BLOCKED_TARGETS": "aarch64-unknown-linux-gnu"})
    assert result.returncode == 0, result.stderr
    plan = [l for l in result.stdout.splitlines() if "brew_formula.py" not in l]
    assert not any("aarch64-unknown-linux-gnu.tar.gz" in l and "libbammetrics" in l for l in plan)
    assert not any("embed-gnu.sh" in l and "aarch64" in l for l in plan)
    assert any("embed-gnu.sh" in l and "x86_64-unknown-linux-gnu" in l for l in plan)


def test_the_gnu_libs_are_the_ones_the_spike_measured():
    assert GNU_LIBS in (ROOT / "scripts" / "release.sh").read_text()


FAKE_ZIG = """#!/bin/sh
[ "$1" = version ] && { echo 0.17.1; exit 0; }
echo "zig $*" >> "$STUB_LOG"
"""
FAKE_CARGO = r"""#!/bin/sh
echo "cargo $*" >> "$STUB_LOG"
case "$*" in *cdylib*) kind=cdylib ;; *) kind=staticlib ;; esac
[ "$kind" = cdylib ] && for v in $(env | grep '^CARGO_TARGET_.*_LINKER=' | cut -d= -f2); do
  "$v" --target=x -Wl,--fix-cortex-a53-843419 -Wl,-soname,libbammetrics.so a.o
done
triple=$(echo "$*" | /usr/bin/sed 's/.*--target \([^ ]*\).*/\1/')
dir="$CARGO_TARGET_DIR/$triple/release"
mkdir -p "$dir"
if [ "$kind" = cdylib ]; then echo so > "$dir/libbammetrics_embed.so"; else echo a > "$dir/libbammetrics_embed.a"; fi
"""
FAKE_RUSTUP = """#!/bin/sh
case "$*" in
  "target list"*) printf 'x86_64-unknown-linux-gnu\naarch64-unknown-linux-gnu\n' ;;
  *"rustc --print sysroot") echo "$STUB_SYSROOT" ;;
  run*cargo*) shift 3; exec "$STUB_SYSROOT/bin/cargo" "$@" ;;
esac
"""


@pytest.fixture
def gnu_script(tmp_path):
    repo = tmp_path / "gnu"
    (repo / "scripts").mkdir(parents=True)
    for name in ("embed-gnu.sh", "release.env"):
        (repo / "scripts" / name).write_text((ROOT / "scripts" / name).read_text())
    (repo / "scripts" / "embed-gnu.sh").chmod(0o755)
    sysroot = tmp_path / "sysroot"
    (sysroot / "bin").mkdir(parents=True)
    bins = tmp_path / "bins"
    bins.mkdir()
    for name, text in (("zig", FAKE_ZIG), ("rustup", FAKE_RUSTUP)):
        (bins / name).write_text(text)
        (bins / name).chmod(0o755)
    for name, text in (("cargo", FAKE_CARGO), ("rustc", "#!/bin/sh\n")):
        (sysroot / "bin" / name).write_text(text)
        (sysroot / "bin" / name).chmod(0o755)
    log = tmp_path / "log"
    env = {**os.environ, "PATH": f"{bins}{os.pathsep}{os.environ['PATH']}", "STUB_LOG": str(log),
           "STUB_SYSROOT": str(sysroot)}
    return repo, env, log


def run_embed_gnu(repo, env, *args):
    return subprocess.run([str(repo / "scripts" / "embed-gnu.sh"), *args], cwd=repo, env=env,
                          capture_output=True, text=True)


def test_embed_gnu_builds_both_libraries_per_architecture(gnu_script):
    repo, env, log = gnu_script
    result = run_embed_gnu(repo, env, *GNU)
    assert result.returncode == 0, result.stderr
    for target in GNU:
        assert (repo / "target" / "embed" / target / "libbammetrics.so").read_text() == "so\n"
        assert (repo / "target" / "embed" / target / "libbammetrics.a").read_text() == "a\n"
    text = log.read_text()
    for target in GNU:
        assert f"cargo rustc --release --locked -p bammetrics-embed --lib --crate-type cdylib --target {target}" in text
        assert f"cargo rustc --release --locked -p bammetrics-embed --lib --crate-type staticlib --target {target}" in text
    assert "-C link-arg=-Wl,-soname,libbammetrics.so" in text


def test_embed_gnu_linker_wrapper_filters_and_targets_glibc_2_17(gnu_script):
    repo, env, log = gnu_script
    assert run_embed_gnu(repo, env, GNU[1]).returncode == 0
    zigs = [l for l in log.read_text().splitlines() if l.startswith("zig ")]
    assert zigs == ["zig cc -target aarch64-linux-gnu.2.17 -Wl,-soname,libbammetrics.so a.o"]


def test_embed_gnu_refuses_the_wrong_zig_and_an_unknown_target(gnu_script, tmp_path):
    repo, env, _ = gnu_script
    bad = run_embed_gnu(repo, env, "x86_64-unknown-linux-musl")
    assert bad.returncode == 2 and "x86_64-unknown-linux-musl" in bad.stderr
    (tmp_path / "bins" / "zig").write_text("#!/bin/sh\necho 0.0.1\n")
    old = run_embed_gnu(repo, env, GNU[0])
    assert old.returncode == 2 and "ZIG_VERSION" in old.stderr
