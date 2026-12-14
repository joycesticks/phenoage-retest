"""Statistical analysis of de-identified public data. Keep all outputs outside the repository."""
import argparse, sys, platform, json, subprocess
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path
from cohort import sha, require, URLS, verify_layout, LAB, LABSE, read, assemble

ROOT = Path(__file__).resolve().parent


def now():
    return (
        datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
    )


def environment():
    env = {
        "Python": platform.python_version(),
        "system": platform.system(),
        "OS": platform.mac_ver()[0] or platform.release(),
        "arch": platform.machine(),
    }
    for package in ("numpy", "pandas", "scipy"):
        try:
            env[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            env[package] = "absent"
    return env


def write(path, obj):
    with path.open("x", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, allow_nan=False, ensure_ascii=False)


def verify_code():
    for line in (ROOT / "SHA256SUMS.txt").read_text().splitlines():
        digest, name = line.split(None, 1)
        require(sha(ROOT / name) == digest, "Frozen file mismatch for " + name)
    require(
        platform.python_version() == "3.12.16" and metadata.version("numpy") == "2.3.5",
        "Check Python and NumPy versions before estimation",
    )
    for file in ["reference_checks.py", "test_pipeline.py"]:
        subprocess.run([sys.executable, str(ROOT / file)], check=True, cwd=ROOT)


def paths(base):
    return {
        k: base / ("layouts" if k.endswith(".sas") else "records") / k for k in URLS
    }


def manifest(base, times):
    require(set(times) == set(URLS), "Supply UTC retrieval times for all four inputs")
    for t in times.values():
        datetime.strptime(t, "%Y-%m-%dT%H:%M:%SZ")
    files = paths(base)
    report = {
        k: dict(
            url=URLS[k], retrieved_utc=times[k], bytes=f.stat().st_size, sha256=sha(f)
        )
        for k, f in files.items()
    }
    write(base / "inputs.json", dict(recorded_utc=now(), files=report))


def load(base):
    files = paths(base)
    info = json.loads((base / "inputs.json").read_text())
    for k, f in files.items():
        require(
            sha(f) == info["files"][k]["sha256"] and info["files"][k]["url"] == URLS[k],
            "Source mismatch for " + k,
        )
    verify_layout(files["lab.sas"], LAB)
    verify_layout(files["labse.sas"], LABSE)
    first, second = read(files["lab.dat"], LAB), read(files["labse.dat"], LABSE)
    days = [r["MXPRDAYS"] for r in second]
    require(
        len(first) > 0
        and (len(second), days.count(None), days.count(0)) == (2596, 869, 1),
        "Check releases and interval frequencies",
    )
    return assemble(first, second)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("manifest", "study1", "study2"))
    parser.add_argument("private", type=Path)
    parser.add_argument("--times", type=Path)
    parser.add_argument("--report")
    parser.add_argument("--disclosure")
    args = parser.parse_args()
    base = args.private.resolve()
    require(
        not base.is_relative_to(ROOT), "Private folder must be outside the source tree"
    )
    if args.action == "manifest":
        manifest(base, json.loads(args.times.read_text()))
        return
    out = base / "run"
    out.mkdir(exist_ok=True)
    if args.action == "study2":
        require(
            all(v and v.startswith("https://") for v in (args.report, args.disclosure)),
            "Study 1 release and disclosure URLs required",
        )
    verify_code()
    log = dict(
        started_utc=now(),
        environment=environment(),
        input_manifest_sha256=sha(base / "inputs.json"),
        code_manifest_sha256=sha(ROOT / "SHA256SUMS.txt"),
    )
    adults, full, main_rows, flow = load(base)
    if args.action == "study1":
        from study1 import analyze, draw_histogram

        results = analyze(adults, full, main_rows, flow)
        with (out / "study1.svg").open("x") as f:
            f.write(draw_histogram(results["histogram"]))
    else:
        from study2 import analyze

        prior = json.loads((out / "study1.json").read_text())
        require(
            prior["log"]["input_manifest_sha256"] == log["input_manifest_sha256"],
            "Inputs differ from Study 1",
        )
        log.update(
            study1_url=args.report,
            disclosure_url=args.disclosure,
            study1_sha256=sha(out / "study1.json"),
        )
        results = analyze(full, main_rows, flow, prior)
    log["completed_utc"] = now()
    write(out / (args.action + ".json"), dict(log=log, **results))
    print("Saved aggregate output for", args.action, log["completed_utc"])


if __name__ == "__main__":
    main()
