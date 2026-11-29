use bzip2::read::BzDecoder;
use flate2::read::MultiGzDecoder;
use std::env;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

mod alignment;

const HELP: &str = "\
fastqc-rs: text-only FastQC 0.12.1 port

Usage: fastqc-rs [OPTIONS] FILE...

Writes fastqc_data.txt and summary.txt for FASTQ, SAM and BAM input.
K-mer analysis, FAST5, HTML, images and ZIP archives are not supported.

  -o, --outdir DIR       Write reports under an existing directory
  -f, --format FORMAT    fastq, sam, bam, sam_mapped, or bam_mapped
  -t, --threads N        Process up to N input groups concurrently
      --casava           Group CASAVA files and filter flagged reads
      --nofilter         Include CASAVA reads flagged as poor quality
      --nogroup          Disable base grouping
      --expgroup         Use exponential base grouping
      --min_length N     Minimum report length
      --dup_length N     Maximum sequence length for duplication analysis
  -l, --limits FILE      Set module thresholds and exclusions
  -a, --adapters FILE    Set adapter sequences
  -c, --contaminants FILE Set contaminant sequences
      --stdout           Write the data report for one input group to stdout
  -q, --quiet            Accepted for compatibility
      --extract, --noextract, --delete  Accepted but do not produce archives
  -h, --help             Show this help
  -v, --version          Show version
";

fn open_input(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let file = File::open(path)?;
    let mut reader = BufReader::new(file);
    let gzip = reader.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    let name = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
    if gzip || name.to_ascii_lowercase().ends_with(".gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(reader))))
    } else if name.to_ascii_lowercase().ends_with(".bz2") {
        Ok(Box::new(BufReader::new(BzDecoder::new(reader))))
    } else {
        Ok(Box::new(reader))
    }
}

fn output_stem(filename: &str) -> String {
    let mut stem = filename.replace("stdin:", "");
    for extension in [
        ".gz", ".bz2", ".txt", ".fastq", ".fq", ".csfastq", ".sam", ".bam", ".ubam",
    ] {
        if let Some(value) = stem.strip_suffix(extension) {
            stem = value.to_owned();
        }
    }
    format!("{stem}_fastqc")
}

fn casava_basename(filename: &str) -> Option<String> {
    let (prefix, suffix) = if let Some(prefix) = filename.strip_suffix(".fastq.gz") {
        (prefix, ".fastq.gz")
    } else {
        (filename.strip_suffix(".fastq")?, ".fastq")
    };
    let (base, number) = prefix.rsplit_once('_')?;
    if number.len() == 3 && number.bytes().all(|b| b.is_ascii_digit()) {
        Some(format!("{base}{suffix}"))
    } else {
        None
    }
}

fn open_format(path: &Path, format: Option<&str>) -> io::Result<(String, Box<dyn BufRead>)> {
    let filename = path
        .file_name()
        .and_then(|v| v.to_str())
        .ok_or_else(|| io::Error::other("invalid filename"))?;
    let lower = filename.to_ascii_lowercase();
    if filename.starts_with("stdin") && format.is_none_or(|format| format == "fastq") {
        return Ok((filename.to_owned(), Box::new(BufReader::new(io::stdin()))));
    }
    if lower.ends_with(".fast5") && format.is_none() {
        return Err(io::Error::other("FAST5 input is not supported"));
    }
    let input_format = format.unwrap_or_else(|| {
        if [".sam", ".bam", ".ubam"]
            .iter()
            .any(|suffix| lower.ends_with(suffix))
        {
            "sam"
        } else {
            "fastq"
        }
    });
    let mapped = matches!(input_format, "sam_mapped" | "bam_mapped");
    let mut reader = open_input(path)?;
    if input_format != "fastq" {
        if !matches!(input_format, "sam" | "bam" | "sam_mapped" | "bam_mapped") {
            return Err(io::Error::other(format!(
                "unsupported input format: {input_format}"
            )));
        }
        reader = if reader.fill_buf()?.starts_with(b"BAM\x01") {
            Box::new(BufReader::new(alignment::AlignmentReader::bam(
                reader, mapped,
            )?))
        } else {
            Box::new(BufReader::new(alignment::AlignmentReader::sam(
                reader, mapped,
            )))
        };
    }
    Ok((filename.to_owned(), reader))
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mut casava = false;
    let mut nofilter = false;
    let mut stdout = false;
    let mut experimental_modules = false;
    let mut outdir = None;
    let mut threads = 1;
    let mut format = None;
    let mut options = fastqc_rs::AnalysisOptions::default();
    let mut grouping_selected = false;
    let mut inputs = Vec::new();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "-h" | "--help" => {
                print!("{HELP}");
                return Ok(());
            }
            "-v" | "--version" => {
                println!("fastqc-rs (FastQC v0.12.1 text report)");
                return Ok(());
            }
            "--casava" => casava = true,
            "--nofilter" => nofilter = true,
            "-q" | "--quiet" | "--extract" | "--noextract" | "--delete" => {}
            "-t" | "--threads" => {
                threads = args.next().ok_or("missing thread count")?.parse()?;
                if threads == 0 {
                    return Err("thread count must be positive".into());
                }
            }
            "--nogroup" | "--expgroup" => {
                if grouping_selected {
                    return Err("only one grouping mode may be selected".into());
                }
                grouping_selected = true;
                options.grouping = if arg == "--nogroup" {
                    fastqc_rs::Grouping::Ungrouped
                } else {
                    fastqc_rs::Grouping::Exponential
                };
            }
            "--dup_length" => {
                options.duplication_length =
                    args.next().ok_or("missing duplication length")?.parse()?;
            }
            "--min_length" => {
                options.min_length = args.next().ok_or("missing minimum length")?.parse()?;
            }
            "-l" | "--limits" => {
                options.set_limits(&fs::read_to_string(
                    args.next().ok_or("missing limits file")?,
                )?)?;
            }
            "-a" | "--adapters" => {
                options.set_adapters(&fs::read_to_string(
                    args.next().ok_or("missing adapters file")?,
                )?)?;
            }
            "-c" | "--contaminants" => {
                options.set_contaminants(&fs::read_to_string(
                    args.next().ok_or("missing contaminants file")?,
                )?)?;
            }
            "--stdout" => stdout = true,
            "--experimental-modules" => experimental_modules = true,
            "-f" | "--format" => format = Some(args.next().ok_or("missing input format")?),
            "-o" | "--outdir" => {
                outdir = Some(PathBuf::from(
                    args.next().ok_or("missing output directory")?,
                ))
            }
            _ if arg.starts_with('-') => return Err(format!("unsupported option: {arg}").into()),
            _ => inputs.push(PathBuf::from(arg)),
        }
    }
    if inputs.is_empty() {
        return Err("missing FASTQ file; use --help for usage".into());
    }
    if let Some(dir) = &outdir
        && !dir.is_dir()
    {
        return Err("output directory does not exist".into());
    }
    let mut groups: Vec<(String, Vec<PathBuf>)> = Vec::new();
    for path in inputs {
        let filename = path
            .file_name()
            .and_then(|v| v.to_str())
            .ok_or("invalid filename")?;
        let group = casava
            .then(|| casava_basename(filename))
            .flatten()
            .unwrap_or_else(|| filename.to_owned());
        if let Some((_, paths)) = groups.iter_mut().find(|(name, _)| *name == group)
            && casava
        {
            paths.push(path);
            continue;
        }
        groups.push((group, vec![path]));
    }
    if (stdout || experimental_modules) && groups.len() != 1 {
        return Err("stdout mode requires exactly one input group".into());
    }
    for chunk in groups.chunks(threads) {
        std::thread::scope(|scope| {
            let handles: Vec<_> = chunk
                .iter()
                .map(|(filename, paths)| {
                    let options = &options;
                    let outdir = &outdir;
                    let format = &format;
                    scope.spawn(move || {
                        process_group(
                            filename,
                            paths,
                            format.as_deref(),
                            outdir.as_deref(),
                            options,
                            casava,
                            nofilter,
                            stdout,
                            experimental_modules,
                        )
                    })
                })
                .collect();
            for handle in handles {
                handle
                    .join()
                    .map_err(|_| io::Error::other("analysis thread panicked"))??;
            }
            Ok::<_, io::Error>(())
        })?;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn process_group(
    filename: &str,
    paths: &[PathBuf],
    format: Option<&str>,
    outdir: Option<&Path>,
    options: &fastqc_rs::AnalysisOptions,
    casava: bool,
    nofilter: bool,
    stdout: bool,
    experimental_modules: bool,
) -> io::Result<()> {
    let readers = paths.iter().map(|path| open_format(path, format));
    let is_fastq = match format {
        Some(format) => format == "fastq",
        None => ![".sam", ".bam", ".ubam", ".fast5"]
            .iter()
            .any(|suffix| filename.to_ascii_lowercase().ends_with(suffix)),
    };
    let stats = fastqc_rs::FastqcStatistics::from_fastqs_with_options(
        readers,
        filename,
        is_fastq && casava && !nofilter,
        options.clone(),
    )?;
    let sections = stats.sections()?;
    let report = format!("##FastQC\t0.12.1\n{}", sections.concat());
    if experimental_modules {
        print!("{}", sections.concat());
    } else if stdout {
        print!("{report}");
    } else {
        let parent = outdir.unwrap_or_else(|| paths[0].parent().unwrap_or(Path::new(".")));
        let dir = parent.join(output_stem(filename));
        fs::create_dir_all(&dir)?;
        let mut summary = String::new();
        for section in &sections {
            let header = section
                .lines()
                .next()
                .ok_or_else(|| io::Error::other("missing module header"))?;
            let (name, state) = header
                .strip_prefix(">>")
                .ok_or_else(|| io::Error::other("invalid module header"))?
                .split_once('\t')
                .ok_or_else(|| io::Error::other("invalid module status"))?;
            summary.push_str(&format!(
                "{}\t{name}\t{filename}\n",
                state.to_ascii_uppercase()
            ));
        }
        fs::write(dir.join("fastqc_data.txt"), report)?;
        fs::write(dir.join("summary.txt"), summary)?;
    }
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("fastqc-rs: {error}");
            ExitCode::FAILURE
        }
    }
}
