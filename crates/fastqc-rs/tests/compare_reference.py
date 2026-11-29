#!/usr/bin/env python3
"""Compare the implemented section with a locally built FastQC 0.12.1.

Usage: python3 compare_reference.py RUST_BINARY UPSTREAM_DIR CLASSES_DIR
"""
import pathlib
import subprocess
import sys
import tempfile
import zipfile


def record(name, bases, quality):
    return f"@{name}\n{bases}\n+\n{quality}\n"


def main():
    binary, upstream, classes = (pathlib.Path(p).resolve() for p in sys.argv[1:])
    classpath = ":".join(str(p) for p in (
        classes, upstream, upstream / "htsjdk.jar", upstream / "jbzip2-0.9.jar",
        upstream / "cisd-jhdf5.jar",
    ))
    cases = {
        "mixed": record("a", "acgtN", "!IIII") + record("b", "GGGC", "IIII"),
        "ambiguous": record("a", "NRYSWKMBDHV", "!" * 11),
        "illumina13": record("a", "ACGT", "AAAA"),
        "illumina15": record("a", "ACGT", "BBBB"),
        "boundary64": record("a", "ACGT", "@@@@"),
        "colorspace": record("a", "A01230123", "!" * 9),
        "colorspace_unknown": record("a", "T12.456", "!" * 7),
        "length1000": record("a", "ACGT" * 250, "!" * 1000),
        "length1199": record("a", "ACGT" * 299 + "ACG", "!" * 1199),
        "blanks": "\n" + record("a", "TTTT", "!!!!") + "\n" + record("b", "GG", "!!"),
    }
    with tempfile.TemporaryDirectory() as tmp:
        root = pathlib.Path(tmp)
        paths = []
        for name, content in cases.items():
            path = root / f"{name}.fastq"
            path.write_text(content, encoding="ascii")
            paths.append(path)
        command = [
            "java", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={root}",
            "-Dfastqc.unzip=false", "-cp", classpath,
            "uk.ac.babraham.FastQC.FastQCApplication", *(str(p) for p in paths),
        ]
        subprocess.run(command, cwd=upstream, check=True, stdout=subprocess.DEVNULL)
        for path in paths:
            with zipfile.ZipFile(root / f"{path.stem}_fastqc.zip") as archive:
                data = archive.read(f"{path.stem}_fastqc/fastqc_data.txt").decode()
            expected = data[data.index(">>Basic Statistics\t"):data.index(">>END_MODULE\n") + len(">>END_MODULE\n")]
            actual = subprocess.check_output([binary, path], text=True)
            if actual != expected:
                raise AssertionError(f"{path.name}\nExpected:\n{expected}\nActual:\n{actual}")

        casava = root / "casava.fastq"
        casava.write_text(
            record("a 1:N:0:1", "ACGT", "!!!!")
            + record("b 1:Y:0:1", "GGGG", "IIII")
            + record("c 1:N:0:1", "AAAA", "AAAA"),
            encoding="ascii",
        )
        command = [
            "java", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={root}",
            "-Dfastqc.unzip=false", "-Dfastqc.casava=true", "-cp", classpath,
            "uk.ac.babraham.FastQC.FastQCApplication", str(casava),
        ]
        subprocess.run(command, cwd=upstream, check=True, stdout=subprocess.DEVNULL)
        with zipfile.ZipFile(root / "casava_fastqc.zip") as archive:
            data = archive.read("casava_fastqc/fastqc_data.txt").decode()
        expected = data[data.index(">>Basic Statistics\t"):data.index(">>END_MODULE\n") + len(">>END_MODULE\n")]
        actual = subprocess.check_output([binary, "--casava", casava], text=True)
        if actual != expected:
            raise AssertionError(f"casava.fastq\nExpected:\n{expected}\nActual:\n{actual}")
        print(f"{len(paths) + 1} Basic Statistics reports match FastQC 0.12.1")


if __name__ == "__main__":
    main()
