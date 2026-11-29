#!/usr/bin/env python3
"""Compare text reports with a locally built FastQC 0.12.1.

Usage: python3 compare_reference.py RUST_BINARY UPSTREAM_DIR CLASSES_DIR
"""
import pathlib
import random
import bz2
import gzip
import struct
import subprocess
import sys
import tempfile
import zipfile
import zlib


def record(name, bases, quality):
    return f"@{name}\n{bases}\n+\n{quality}\n"


def encoded_sequence(value):
    return "".join("ACGT"[(value >> (2 * i)) & 3] for i in range(12))


def bam_fixture(records):
    header = b"@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:chr1\tLN:1000\n"
    data = b"BAM\1" + struct.pack("<i", len(header)) + header
    data += struct.pack("<i", 1) + struct.pack("<i", 5) + b"chr1\0" + struct.pack("<i", 1000)
    for name, flag, cigar, seq, qual in records:
        if seq == "*":
            seq = ""
        cigar_ops = [(int(length), "MIDNSHP=X".index(op)) for length, op in cigar]
        read_name = name.encode() + b"\0"
        core = struct.pack("<iiIIiiii", 0 if not flag & 4 else -1, 0 if not flag & 4 else -1,
                           (4681 << 16) | (60 << 8) | len(read_name),
                           (flag << 16) | len(cigar_ops), len(seq), -1, -1, 0)
        encoded = [("=ACMGRSVTWYHKDBN".index(c) for c in seq)]
        codes = list(encoded[0])
        packed = bytes((codes[i] << 4) | (codes[i + 1] if i + 1 < len(codes) else 0)
                       for i in range(0, len(codes), 2))
        body = core + read_name + b"".join(struct.pack("<I", (length << 4) | op) for length, op in cigar_ops)
        body += packed + (b"\xff" * len(seq) if qual == "*" else bytes(ord(c) - 33 for c in qual))
        data += struct.pack("<i", len(body)) + body
    compressor = zlib.compressobj(level=6, wbits=-15)
    compressed = compressor.compress(data) + compressor.flush()
    size = 18 + len(compressed) + 8
    bgzf = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", size - 1)
    return bgzf + compressed + struct.pack("<II", zlib.crc32(data), len(data))


def main():
    binary, upstream, classes = (pathlib.Path(p).resolve() for p in sys.argv[1:])
    classpath = ":".join(str(p) for p in (
        classes, upstream, upstream / "htsjdk.jar", upstream / "jbzip2-0.9.jar",
        upstream / "cisd-jhdf5.jar",
    ))
    random.seed(1201)
    cases = {
        "empty": "",
        "zero_length": record("empty", "", ""),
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
        "carriage_returns": (record("a", "ACGT", "!!!!") + record("b", "GC", "II")).replace("\n", "\r"),
        "percentiles": "".join(
            record(f"r{i}", ("ACGTN" * 25)[:100 + i % 25],
                   "".join(chr(33 + (i + j) % 42) for j in range(100 + i % 25)))
            for i in range(250)
        ),
        "tiles": "".join(
            record(f"instrument:1:flow:1:{1101 + i % 2}:120:350", "ACGT" * 10,
                   chr(33 + 10 * (i % 2)) * (30 + i % 11))
            for i in range(30)
        ),
        "adapters": record("a", "AAAAGATCGGAAGAGTTTTTTTTTT", "!" * 25)
                    + record("b", "G" * 12 + "A" * 28, "!" * 40)
                    + record("c", "TTTT" * 15, "!" * 60),
        "contaminant": record("a", "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG", "!" * 33)
                       + record("b", "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT", "!" * 34),
        "random": "".join(
            record(f"instrument:1:flow:1:{1101 + i % 3}:10:20",
                   "".join(random.choices("ACGTN", k=120)),
                   "".join(random.choices("!#5?I", k=120)))
            for i in range(250)
        ),
        "rare_n": record("rare", "NACG", "!!!!") + record("common", "AACG", "!!!!") * 100_000,
        "unique_cutoff": "".join(record(f"r{i}", encoded_sequence(i), "!" * 12)
                                  for i in range(100_005))
                         + record("repeat", encoded_sequence(0), "!" * 12) * 200,
    }
    for seed in range(12):
        rng = random.Random(seed)
        sequences = ["".join(rng.choices("ACGTNR", k=rng.randrange(8, 151))) for _ in range(7)]
        cases[f"generated_{seed}"] = "".join(
            record(f"instrument:1:flow:1:{1101 + i % 3}:10:20",
                   (sequence := rng.choice(sequences)),
                   "".join(rng.choices("!#5?I", k=len(sequence))))
            for i in range(60 + seed * 10)
        )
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
            actual = subprocess.check_output([binary, "--experimental-modules", path], text=True).split(">>END_MODULE\n", 1)[0] + ">>END_MODULE\n"
            if actual != expected:
                raise AssertionError(f"{path.name}\nExpected:\n{expected}\nActual:\n{actual}")
            actual = subprocess.check_output([binary, "--experimental-modules", path], text=True)
            for output in actual.split(">>END_MODULE\n"):
                if not output:
                    continue
                name = output.split("\t", 1)[0]
                start = data.index(name + "\t")
                end = data.index(">>END_MODULE\n", start)
                expected = data[start:end]
                if output != expected:
                    raise AssertionError(f"{path.name}: {name}\nExpected:\n{expected}\nActual:\n{output}")
            if actual != data.split("\n", 1)[1]:
                raise AssertionError(f"{path.name}: sections differ in order or are missing")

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
        actual = subprocess.check_output([binary, "--casava", "--experimental-modules", casava], text=True).split(">>END_MODULE\n", 1)[0] + ">>END_MODULE\n"
        if actual != expected:
            raise AssertionError(f"casava.fastq\nExpected:\n{expected}\nActual:\n{actual}")
        casava.write_text(record("b 1:Y:0:1", "GGGG", "IIII"))
        subprocess.run(command, cwd=upstream, check=True, stdout=subprocess.DEVNULL)
        with zipfile.ZipFile(root / "casava_fastqc.zip") as archive:
            data = archive.read("casava_fastqc/fastqc_data.txt").decode()
        actual = subprocess.check_output([binary, "--stdout", "--casava", casava], text=True)
        if actual != data:
            import difflib
            raise AssertionError("all-filtered differs:\n" + "".join(difflib.unified_diff(data.splitlines(True), actual.splitlines(True)))[:4000])

        alignments = [
            ("instrument:1:flow:1:1101:10:20", 0, [("4", "S"), ("16", "M")], "ACGT" * 5, "!" * 20),
            ("instrument:1:flow:1:1102:10:20", 16, [("16", "M"), ("4", "S")], "AAAC" * 5, "I" * 20),
            ("instrument:1:flow:1:1101:10:21", 4, [], "GGGG" * 5, "#" * 20),
        ]
        sam = root / "aligned.sam"
        lines = ["@HD\tVN:1.6\tSO:unknown", "@SQ\tSN:chr1\tLN:1000"]
        for name, flag, cigar, seq, qual in alignments:
            lines.append("\t".join([name, str(flag), "*" if flag & 4 else "chr1",
                                    "0" if flag & 4 else "1", "60",
                                    "".join(length + op for length, op in cigar) or "*",
                                    "*", "0", "0", seq, qual]))
        sam.write_text("\n".join(lines) + "\n")
        bam = root / "aligned.bam"
        bam.write_bytes(bam_fixture(alignments))
        compressed = cases["mixed"].encode("ascii")
        (root / "compressed.fastq.gz").write_bytes(gzip.compress(compressed))
        (root / "compressed.fastq.bz2").write_bytes(bz2.compress(compressed))
        first = record("part1", "ACGT" * 5, "!" * 20).encode()
        second = record("part2", "GATT" * 5, "I" * 20).encode()
        (root / "multi.fastq.gz").write_bytes(gzip.compress(first) + gzip.compress(second))
        (root / "multi.fastq.bz2").write_bytes(bz2.compress(first) + bz2.compress(second))
        for path, fmt in [(sam, "sam"), (sam, "sam_mapped"), (bam, "bam"), (bam, "bam_mapped"),
                          (root / "compressed.fastq.gz", "fastq"), (root / "compressed.fastq.bz2", "fastq"),
                          (root / "multi.fastq.gz", "fastq"), (root / "multi.fastq.bz2", "fastq")]:
            command = ["java", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={root}",
                       "-Dfastqc.unzip=false", f"-Dfastqc.sequence_format={fmt}", "-cp", classpath,
                       "uk.ac.babraham.FastQC.FastQCApplication", str(path)]
            subprocess.run(command, cwd=upstream, check=True, stdout=subprocess.DEVNULL)
            stem = path.name
            for suffix in [".gz", ".bz2", ".fastq", ".sam", ".bam"]:
                if stem.endswith(suffix):
                    stem = stem[:-len(suffix)]
            with zipfile.ZipFile(root / f"{stem}_fastqc.zip") as archive:
                data = archive.read(f"{stem}_fastqc/fastqc_data.txt").decode()
            actual = subprocess.check_output([binary, "--stdout", "--format", fmt, path], text=True)
            if actual != data:
                import difflib
                diff = "".join(difflib.unified_diff(data.splitlines(True), actual.splitlines(True)))
                raise AssertionError(f"{path.name} ({fmt}) differs:\n{diff[:4000]}")
        command = ["java", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={root}",
                   "-Dfastqc.unzip=false", "-cp", classpath,
                   "uk.ac.babraham.FastQC.FastQCApplication", "stdin:stream.fastq"]
        subprocess.run(command, cwd=upstream, check=True, input=compressed, stdout=subprocess.DEVNULL)
        with zipfile.ZipFile(root / "stream_fastqc.zip") as archive:
            data = archive.read("stream_fastqc/fastqc_data.txt").decode()
        actual = subprocess.check_output([binary, "--stdout", "stdin:stream.fastq"], input=compressed).decode()
        if actual != data:
            import difflib
            raise AssertionError("stdin differs:\n" + "".join(difflib.unified_diff(data.splitlines(True), actual.splitlines(True)))[:4000])
        missing_records = [
            ("missingquality", 4, [], "ACGTACGTACGT", "*"),
            ("missingsequence", 4, [], "*", "*"),
        ]
        missing_sam = root / "missing.sam"
        missing_sam.write_text("@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:chr1\tLN:1000\n" +
                               "".join(f"{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{qual}\n"
                                       for name, flag, _, seq, qual in missing_records))
        missing_bam = root / "missing.bam"
        missing_bam.write_bytes(bam_fixture(missing_records))
        for path, fmt in [(missing_sam, "sam"), (missing_bam, "bam")]:
            command = ["java", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={root}",
                       "-Dfastqc.unzip=false", f"-Dfastqc.sequence_format={fmt}", "-cp", classpath,
                       "uk.ac.babraham.FastQC.FastQCApplication", str(path)]
            subprocess.run(command, cwd=upstream, check=True, stdout=subprocess.DEVNULL)
            with zipfile.ZipFile(root / "missing_fastqc.zip") as archive:
                data = archive.read("missing_fastqc/fastqc_data.txt").decode()
            actual = subprocess.check_output([binary, "--stdout", "--format", fmt, path], text=True)
            if actual != data:
                import difflib
                raise AssertionError(f"{path.name} missing fields differ:\n" + "".join(difflib.unified_diff(data.splitlines(True), actual.splitlines(True)))[:4000])
        grouped = [root / "group_001.fastq", root / "group_002.fastq"]
        grouped[0].write_text(record("a 1:N:0:1", "ACGT" * 5, "!" * 20)
                              + record("b 1:Y:0:1", "AAAA" * 5, "!" * 20))
        grouped[1].write_text(record("c 1:N:0:1", "GGGG" * 6, "I" * 24))
        command = ["java", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={root}",
                   "-Dfastqc.unzip=false", "-Dfastqc.casava=true", "-cp", classpath,
                   "uk.ac.babraham.FastQC.FastQCApplication", *(str(path) for path in grouped)]
        subprocess.run(command, cwd=upstream, check=True, stdout=subprocess.DEVNULL)
        with zipfile.ZipFile(root / "group_fastqc.zip") as archive:
            data = archive.read("group_fastqc/fastqc_data.txt").decode()
            summary = archive.read("group_fastqc/summary.txt").decode()
        actual = subprocess.check_output([binary, "--stdout", "--casava", *grouped], text=True)
        if actual != data:
            import difflib
            raise AssertionError("CASAVA group differs:\n" + "".join(difflib.unified_diff(data.splitlines(True), actual.splitlines(True)))[:4000])
        output = root / "rust"
        output.mkdir()
        subprocess.run([binary, "--casava", "-o", output, *grouped], check=True)
        assert (output / "group_fastqc" / "summary.txt").read_text() == summary
        subprocess.run([*command[:4], "-Dfastqc.nofilter=true", *command[4:]],
                       cwd=upstream, check=True, stdout=subprocess.DEVNULL)
        with zipfile.ZipFile(root / "group_fastqc.zip") as archive:
            data = archive.read("group_fastqc/fastqc_data.txt").decode()
        actual = subprocess.check_output([binary, "--stdout", "--casava", "--nofilter", *grouped], text=True)
        if actual != data:
            import difflib
            raise AssertionError("CASAVA nofilter differs:\n" + "".join(difflib.unified_diff(data.splitlines(True), actual.splitlines(True)))[:4000])
        for flag, prop, value in [("--nogroup", "nogroup", "true"),
                                  ("--expgroup", "expgroup", "true"),
                                  ("--dup_length", "dup_length", "10"),
                                  ("--min_length", "min_length", "124")]:
            path = root / "percentiles.fastq"
            command = ["java", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={root}",
                       "-Dfastqc.unzip=false", f"-Dfastqc.{prop}={value}", "-cp", classpath,
                       "uk.ac.babraham.FastQC.FastQCApplication", str(path)]
            subprocess.run(command, cwd=upstream, check=True, stdout=subprocess.DEVNULL)
            with zipfile.ZipFile(root / "percentiles_fastqc.zip") as archive:
                data = archive.read("percentiles_fastqc/fastqc_data.txt").decode()
            cli = [binary, "--stdout", flag]
            if flag in ["--dup_length", "--min_length"]:
                cli.append(value)
            actual = subprocess.check_output([*cli, path], text=True)
            if actual != data:
                import difflib
                raise AssertionError(f"{flag} differs:\n" + "".join(difflib.unified_diff(data.splitlines(True), actual.splitlines(True)))[:4000])
        limits = root / "limits.txt"
        limits.write_text("kmer ignore 1\ngc_sequence ignore 0\nn_content ignore 1\nsequence warn 80\n"
                          "sequence error 90\nquality_sequence warn 30\nquality_sequence error 10\n"
                          "overrepresented warn 10\noverrepresented error 60\ntile ignore 1\n")
        adapters = root / "adapters.txt"
        adapters.write_text("Custom A\tACGTACGT\nCustom B\tTTTTTTTTTTTTTTTT\n")
        contaminants = root / "contaminants.txt"
        contaminants.write_text("Custom match\tGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG\n")
        path = root / "contaminant.fastq"
        command = ["java", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={root}",
                   "-Dfastqc.unzip=false", f"-Dfastqc.limits_file={limits}",
                   f"-Dfastqc.adapter_file={adapters}", f"-Dfastqc.contaminant_file={contaminants}",
                   "-cp", classpath, "uk.ac.babraham.FastQC.FastQCApplication", str(path)]
        subprocess.run(command, cwd=upstream, check=True, stdout=subprocess.DEVNULL)
        with zipfile.ZipFile(root / "contaminant_fastqc.zip") as archive:
            data = archive.read("contaminant_fastqc/fastqc_data.txt").decode()
        actual = subprocess.check_output([binary, "--stdout", "--limits", limits,
                                          "--adapters", adapters, "--contaminants", contaminants, path], text=True)
        if actual != data:
            import difflib
            raise AssertionError("custom configuration differs:\n" + "".join(difflib.unified_diff(data.splitlines(True), actual.splitlines(True)))[:4000])
        print(f"{len(paths)} FASTQ reports, compressed/alignment, CASAVA and configured reports match FastQC 0.12.1")


if __name__ == "__main__":
    main()
