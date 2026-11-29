//! Text-only FastQC 0.12.1 analysis, excluding k-mer and FAST5 support.

use std::io::{self, BufRead};

mod config;
mod extended;
mod overrepresented;
mod positional;
pub use config::AnalysisOptions;
pub use positional::FastqcStatistics;

#[derive(Clone, Copy, Default)]
pub enum Grouping {
    #[default]
    Linear,
    Ungrouped,
    Exponential,
}

#[derive(Debug)]
pub struct BasicStatistics {
    filename: String,
    count: u64,
    filtered: u64,
    total_bases: u64,
    min_length: usize,
    max_length: usize,
    bases: [u64; 4],
    lowest_quality: u8,
    colorspace: Option<bool>,
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

fn read_line(reader: &mut impl BufRead, line: &mut String) -> io::Result<bool> {
    line.clear();
    let mut bytes = Vec::new();
    let mut read_any = false;
    loop {
        let buffer = reader.fill_buf()?;
        if buffer.is_empty() {
            break;
        }
        read_any = true;
        let delimiter = buffer.iter().position(|byte| matches!(byte, b'\r' | b'\n'));
        let length = delimiter.unwrap_or(buffer.len());
        bytes.extend_from_slice(&buffer[..length]);
        let terminator = delimiter.map(|position| buffer[position]);
        reader.consume(length + usize::from(delimiter.is_some()));
        if let Some(terminator) = terminator {
            if terminator == b'\r' && reader.fill_buf()?.first() == Some(&b'\n') {
                reader.consume(1);
            }
            break;
        }
    }
    *line = String::from_utf8(bytes)
        .map_err(|error| invalid(format!("invalid UTF-8 input: {error}")))?;
    Ok(read_any)
}

fn is_colorspace(sequence: &[u8]) -> bool {
    sequence.len() > 1
        && matches!(sequence[0], b'A' | b'C' | b'G' | b'T' | b'N')
        && sequence[1..]
            .iter()
            .all(|b| matches!(b, b'.' | b'0'..=b'6'))
}

fn decode_colorspace(sequence: &[u8]) -> io::Result<Vec<u8>> {
    if sequence.is_empty() {
        return Ok(Vec::new());
    }
    let mut previous = sequence[0];
    let mut output = Vec::with_capacity(sequence.len() - 1);
    for (index, &color) in sequence[1..].iter().enumerate() {
        let value = match previous {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                return Err(invalid(format!(
                    "invalid colorspace base at position {}",
                    index + 1
                )));
            }
        };
        if matches!(color, b'.' | b'4'..=b'6') {
            output.resize(sequence.len() - 1, b'N');
            break;
        }
        if !(b'0'..=b'3').contains(&color) {
            return Err(invalid("invalid colorspace character"));
        }
        previous = b"ACGT"[value ^ usize::from(color - b'0')];
        output.push(previous);
    }
    Ok(output)
}

impl BasicStatistics {
    /// Analyse four-line FASTQ records. With `casava`, reads marked `:Y:` are filtered.
    pub fn from_fastq(reader: impl BufRead, filename: &str, casava: bool) -> io::Result<Self> {
        Self::from_fastq_with(reader, filename, casava, |_, _, _| Ok(()))
    }

    fn from_fastq_with(
        reader: impl BufRead,
        filename: &str,
        casava: bool,
        accept: impl FnMut(&[u8], &[u8], &str) -> io::Result<()>,
    ) -> io::Result<Self> {
        Self::from_fastqs_with(
            [Ok((filename.to_owned(), reader))],
            filename,
            casava,
            accept,
        )
    }

    fn from_fastqs_with<R: BufRead>(
        readers: impl IntoIterator<Item = io::Result<(String, R)>>,
        filename: &str,
        casava: bool,
        mut accept: impl FnMut(&[u8], &[u8], &str) -> io::Result<()>,
    ) -> io::Result<Self> {
        let mut stats = Self {
            filename: filename
                .strip_prefix("stdin:")
                .unwrap_or(filename)
                .to_owned(),
            count: 0,
            filtered: 0,
            total_bases: 0,
            min_length: 0,
            max_length: 0,
            bases: [0; 4],
            lowest_quality: 126,
            colorspace: None,
        };
        let mut id = String::new();
        let mut sequence = String::new();
        let mut plus = String::new();
        let mut quality = String::new();
        let mut saw_record = false;
        for reader in readers {
            let (source_name, mut reader) = reader?;
            let mut source_colorspace = None;
            loop {
                loop {
                    if !read_line(&mut reader, &mut id)? {
                        break;
                    }
                    if !id.is_empty() {
                        break;
                    }
                }
                if id.is_empty() {
                    break;
                }
                if !saw_record {
                    stats.filename = source_name
                        .strip_prefix("stdin:")
                        .unwrap_or(&source_name)
                        .to_owned();
                    saw_record = true;
                }
                if !id.starts_with('@') {
                    return Err(invalid("FASTQ ID line does not start with '@'"));
                }
                if !read_line(&mut reader, &mut sequence)?
                    || !read_line(&mut reader, &mut plus)?
                    || !read_line(&mut reader, &mut quality)?
                {
                    return Err(invalid("truncated FASTQ record"));
                }
                if !plus.starts_with('+') {
                    return Err(invalid("FASTQ separator does not start with '+'"));
                }
                if !sequence.is_ascii() || !quality.is_ascii() {
                    return Err(invalid(
                        "non-ASCII FASTQ sequence or quality is unsupported",
                    ));
                }
                let sequence = sequence.to_ascii_uppercase().into_bytes();
                let colorspace = *source_colorspace.get_or_insert_with(|| is_colorspace(&sequence));
                let sequence = if colorspace {
                    decode_colorspace(&sequence)?
                } else {
                    sequence
                };
                if casava && id.find(":Y:").is_some_and(|position| position > 0) {
                    stats.filtered += 1;
                    continue;
                }
                stats.colorspace.get_or_insert(colorspace);
                accept(&sequence, quality.as_bytes(), &id)?;
                stats.count += 1;
                stats.total_bases += sequence.len() as u64;
                if stats.count == 1 {
                    stats.min_length = sequence.len();
                    stats.max_length = sequence.len();
                } else {
                    stats.min_length = stats.min_length.min(sequence.len());
                    stats.max_length = stats.max_length.max(sequence.len());
                }
                for base in sequence {
                    match base {
                        b'A' => stats.bases[0] += 1,
                        b'C' => stats.bases[1] += 1,
                        b'G' => stats.bases[2] += 1,
                        b'T' => stats.bases[3] += 1,
                        _ => {}
                    }
                }
                for byte in quality.bytes() {
                    stats.lowest_quality = stats.lowest_quality.min(byte);
                }
            }
        }
        Ok(stats)
    }

    /// Render the Basic Statistics section, not a complete FastQC report.
    pub fn report(&self) -> io::Result<String> {
        let encoding = match self.lowest_quality {
            0..=32 => return Err(invalid("quality character below ASCII 33")),
            33..=63 => "Sanger / Illumina 1.9",
            65 => "Illumina 1.3",
            _ => "Illumina 1.5",
        };
        let total: u64 = self.bases.iter().sum();
        let gc = ((self.bases[1] + self.bases[2]) * 100)
            .checked_div(total)
            .unwrap_or(0);
        let length = if self.min_length == self.max_length {
            self.min_length.to_string()
        } else {
            format!("{}-{}", self.min_length, self.max_length)
        };
        let file_type = if self.count == 0 {
            "null"
        } else if self.colorspace == Some(true) {
            "Colorspace converted to bases"
        } else {
            "Conventional base calls"
        };
        Ok(format!(
            ">>Basic Statistics\tpass\n#Measure\tValue\nFilename\t{}\nFile type\t{}\nEncoding\t{}\nTotal Sequences\t{}\nTotal Bases\t{}\nSequences flagged as poor quality\t{}\nSequence length\t{}\n%GC\t{}\n>>END_MODULE\n",
            self.filename,
            file_type,
            encoding,
            self.count,
            format_length(self.total_bases),
            self.filtered,
            length,
            gc
        ))
    }
}

fn format_length(length: u64) -> String {
    let (divisor, unit) = if length >= 1_000_000_000 {
        (1_000_000_000, "Gbp")
    } else if length >= 1_000_000 {
        (1_000_000, "Mbp")
    } else if length >= 1_000 {
        (1_000, "kbp")
    } else {
        (1, "bp")
    };
    let fraction = (length % divisor) / (divisor / 10).max(1);
    if fraction == 0 {
        format!("{} {unit}", length / divisor)
    } else {
        format!("{}.{fraction} {unit}", length / divisor)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn basic_statistics_and_filtering() {
        let input = b"@a:N:0:1\nacgtn\n+\n!IIII\n\n@b:Y:0:1\nGGGC\n+\nIIII\n";
        let result = BasicStatistics::from_fastq(Cursor::new(input), "test.fastq", true)
            .unwrap()
            .report()
            .unwrap();
        assert_eq!(
            result,
            ">>Basic Statistics\tpass\n#Measure\tValue\nFilename\ttest.fastq\nFile type\tConventional base calls\nEncoding\tSanger / Illumina 1.9\nTotal Sequences\t1\nTotal Bases\t5 bp\nSequences flagged as poor quality\t1\nSequence length\t5\n%GC\t50\n>>END_MODULE\n"
        );
    }

    #[test]
    fn bad_records_and_quality_are_rejected() {
        for input in ["x\nA\n+\n!\n", "@x\nA\n-\n!\n", "@x\nA\n+\n"] {
            assert!(BasicStatistics::from_fastq(Cursor::new(input), "x", false).is_err());
        }
        let stats = BasicStatistics::from_fastq(Cursor::new("@x\nA\n+\n \n"), "x", false).unwrap();
        assert!(stats.report().is_err());
    }

    #[test]
    fn quality_percentiles_require_more_than_one_hundred_observations() {
        for (reads, expected_status, expected_values) in [
            (100, "pass", "1\t0.0\tNaN\tNaN\tNaN\tNaN\tNaN\n"),
            (101, "fail", "1\t0.0\t0.0\t0.0\t0.0\t0.0\t0.0\n"),
        ] {
            let input = "@read\nA\n+\n!\n".repeat(reads);
            let report = FastqcStatistics::from_fastq(Cursor::new(input), "x.fastq", false)
                .unwrap()
                .sections()
                .unwrap()
                .join("");
            assert!(report.contains(&format!(">>Per base sequence quality\t{expected_status}\n")));
            assert!(report.contains(expected_values));
        }
    }

    #[test]
    fn tile_rejects_invalid_quality_even_when_base_quality_is_disabled() {
        let mut options = AnalysisOptions::default();
        options
            .set_limits("gc_sequence ignore 0\nquality_base ignore 1\nquality_sequence ignore 1\n")
            .unwrap();
        let input = Cursor::new(b"@instrument:run:1:2:3\nA\n+\n\x7f\n");
        let report = FastqcStatistics::from_fastqs_with_options(
            [Ok(("x.fastq".to_owned(), input))],
            "x.fastq",
            false,
            options,
        )
        .unwrap();
        assert!(report.sections().is_err());
    }

    #[test]
    fn length_units_truncate_like_fastqc() {
        for (length, expected) in [
            (0, "0 bp"),
            (999, "999 bp"),
            (1000, "1 kbp"),
            (1099, "1 kbp"),
            (1199, "1.1 kbp"),
            (1_000_000, "1 Mbp"),
            (1_999_999_999, "1.9 Gbp"),
        ] {
            assert_eq!(format_length(length), expected);
        }
    }
}
