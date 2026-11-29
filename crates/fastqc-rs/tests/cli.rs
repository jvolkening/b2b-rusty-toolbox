use bzip2::Compression as BzipCompression;
use bzip2::write::BzEncoder;
use flate2::Compression as GzipCompression;
use flate2::write::GzEncoder;
use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

const FASTQ: &[u8] = include_bytes!("fixtures/reference.fastq");
const DATA: &str = include_str!("fixtures/reference_data.txt");
const SUMMARY: &str = include_str!("fixtures/reference_summary.txt");
static NEXT_ID: AtomicU64 = AtomicU64::new(0);

struct TestDir(PathBuf);

impl TestDir {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "fastqc-rs-test-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for TestDir {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn reports_match_reference_for_plain_and_compressed_fastq() {
    let dir = TestDir::new();
    let plain = dir.0.join("reference.fastq");
    fs::write(&plain, FASTQ).unwrap();
    let mut gzip = GzEncoder::new(Vec::new(), GzipCompression::default());
    gzip.write_all(FASTQ).unwrap();
    let mut bzip = BzEncoder::new(Vec::new(), BzipCompression::default());
    bzip.write_all(FASTQ).unwrap();
    for (name, data) in [
        ("reference.fastq", FASTQ.to_vec()),
        ("reference.fastq.gz", gzip.finish().unwrap()),
        ("reference.fastq.bz2", bzip.finish().unwrap()),
    ] {
        let path = dir.0.join(name);
        fs::write(&path, data).unwrap();
        let output = Command::new(env!("CARGO_BIN_EXE_fastqc-rs"))
            .arg("--stdout")
            .arg(&path)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(
            String::from_utf8(output.stdout).unwrap(),
            DATA.replacen(
                "Filename\treference.fastq\n",
                &format!("Filename\t{name}\n"),
                1
            )
        );
    }
    let result = Command::new(env!("CARGO_BIN_EXE_fastqc-rs"))
        .args(["-o", dir.0.to_str().unwrap(), plain.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.0.join("reference_fastqc/fastqc_data.txt")).unwrap(),
        DATA
    );
    assert_eq!(
        fs::read_to_string(dir.0.join("reference_fastqc/summary.txt")).unwrap(),
        SUMMARY
    );
}

#[test]
fn invalid_input_fails_without_emitting_a_report() {
    let dir = TestDir::new();
    let path = dir.0.join("bad.fastq");
    fs::write(&path, b"@broken\nACGT\n+\n").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_fastqc-rs"))
        .args(["-o", dir.0.to_str().unwrap(), path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("truncated"));
    assert!(!dir.0.join("bad_fastqc").exists());
}

#[test]
fn parallel_inputs_write_separate_reports() {
    let dir = TestDir::new();
    let first = dir.0.join("reference.fastq");
    let second = dir.0.join("second.fastq");
    fs::write(&first, FASTQ).unwrap();
    fs::write(&second, FASTQ).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_fastqc-rs"))
        .arg("--threads")
        .arg("2")
        .arg(&first)
        .arg(&second)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.0.join("reference_fastqc/fastqc_data.txt")).unwrap(),
        DATA
    );
    assert_eq!(
        fs::read_to_string(dir.0.join("second_fastqc/fastqc_data.txt")).unwrap(),
        DATA.replacen("Filename\treference.fastq\n", "Filename\tsecond.fastq\n", 1)
    );
}

#[test]
fn sam_and_bam_match_reference_including_mapped_clipping() {
    let fixtures = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    for (name, format, expected) in [
        (
            "alignment.sam",
            "sam",
            include_str!("fixtures/alignment_sam_data.txt"),
        ),
        (
            "alignment.bam",
            "bam",
            include_str!("fixtures/alignment_sam_data.txt"),
        ),
        (
            "alignment.sam",
            "sam_mapped",
            include_str!("fixtures/alignment_sam_mapped_data.txt"),
        ),
        (
            "alignment.bam",
            "bam_mapped",
            include_str!("fixtures/alignment_sam_mapped_data.txt"),
        ),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_fastqc-rs"))
            .args(["--stdout", "--format", format])
            .arg(fixtures.join(name))
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(
            String::from_utf8(output.stdout).unwrap(),
            expected.replacen(
                "Filename\talignment.sam\n",
                &format!("Filename\t{name}\n"),
                1
            )
        );
    }
}
