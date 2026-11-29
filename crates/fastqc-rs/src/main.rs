use std::env;
use std::fs::File;
use std::io::BufReader;
use std::path::Path;
use std::process::ExitCode;

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mut casava = false;
    let mut input = None;
    for arg in args.by_ref() {
        match arg.as_str() {
            "-h" | "--help" => {
                println!(
                    "fastqc-rs: INCOMPLETE FastQC port\n\nUsage: fastqc-rs [--casava] FILE.fastq\n\nOutputs only the Basic Statistics section; not a complete FastQC report.\nOnly uncompressed FASTQ is supported."
                );
                return Ok(());
            }
            "--casava" => casava = true,
            _ if arg.starts_with('-') => return Err(format!("unsupported option: {arg}").into()),
            _ if input.is_some() => return Err("only one input file is supported".into()),
            _ => input = Some(arg),
        }
    }
    let input = input.ok_or("missing FASTQ file; use --help for usage")?;
    let path = Path::new(&input);
    let filename = path
        .file_name()
        .and_then(|v| v.to_str())
        .ok_or("invalid filename")?;
    let reader = BufReader::new(File::open(path)?);
    let stats = fastqc_rs::BasicStatistics::from_fastq(reader, filename, casava)?;
    print!("{}", stats.report()?);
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
