use crate::extended::Extended;
use crate::overrepresented::Overrepresented;
use crate::{AnalysisOptions, BasicStatistics, Grouping};
use std::fmt::Write as _;
use std::io::{self, BufRead};

/// Text analysis for the supported FastQC modules.
pub struct FastqcStatistics {
    basic: BasicStatistics,
    counts: Counts,
}

#[derive(Default)]
struct Counts {
    bases: Vec<[u64; 6]>,
    qualities: Vec<[u64; 128]>,
    sequence_quality: Vec<u64>,
    lengths: Vec<u64>,
    lowest_quality: u8,
    extended: Extended,
    overrepresented: Overrepresented,
    options: AnalysisOptions,
}

impl Counts {
    fn add(&mut self, sequence: &[u8], quality: &[u8], id: &str) -> io::Result<()> {
        self.extended.add(sequence, quality, id, &self.options);
        self.overrepresented
            .add(sequence, self.options.duplication_length)?;
        self.bases
            .resize(self.bases.len().max(sequence.len()), [0; 6]);
        self.qualities
            .resize(self.qualities.len().max(quality.len()), [0; 128]);
        self.lengths
            .resize(self.lengths.len().max(sequence.len() + 1), 0);
        self.lengths[sequence.len()] += 1;
        for (index, &base) in sequence.iter().enumerate() {
            let slot = match base {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                b'N' => 4,
                _ => 5,
            };
            self.bases[index][slot] += 1;
        }
        if !quality.is_empty() {
            let mut sum = 0usize;
            for (index, &q) in quality.iter().enumerate() {
                self.qualities[index][usize::from(q)] += 1;
                self.lowest_quality = self.lowest_quality.min(q);
                sum += usize::from(q);
            }
            self.sequence_quality[sum / quality.len()] += 1;
        }
        Ok(())
    }
}

pub(crate) fn groups(length: usize, grouping: Grouping) -> Vec<(usize, usize)> {
    if matches!(grouping, Grouping::Ungrouped)
        || (length <= 75 && matches!(grouping, Grouping::Linear))
    {
        return (0..length).map(|i| (i, i + 1)).collect();
    }
    if matches!(grouping, Grouping::Exponential) {
        let mut result = Vec::new();
        let (mut start, mut interval) = (1, 1);
        while start <= length {
            let end = (start + interval - 1).min(length);
            result.push((start - 1, end));
            start += interval;
            if start == 10 && length > 75 {
                interval = 5;
            }
            if start == 50 && length > 200 {
                interval = 10;
            }
            if start == 100 && length > 300 {
                interval = 50;
            }
            if start == 500 && length > 1000 {
                interval = 100;
            }
            if start == 1000 && length > 2000 {
                interval = 500;
            }
        }
        return result;
    }
    let mut multiplier = 1;
    let interval = loop {
        if let Some(interval) = [2, 5, 10]
            .into_iter()
            .map(|n| n * multiplier)
            .find(|&n| 9 + (length - 9).div_ceil(n) < 75)
        {
            break interval;
        }
        multiplier *= 10;
    };
    let mut result = Vec::new();
    let mut start = 1;
    while start <= length {
        let end = if start < 10 {
            start
        } else if start == 10 && interval > 10 {
            interval - 1
        } else {
            start + interval - 1
        }
        .min(length);
        result.push((start - 1, end));
        start = end + 1;
    }
    result
}

pub(crate) fn label(start: usize, end: usize) -> String {
    if start + 1 == end {
        end.to_string()
    } else {
        format!("{}-{end}", start + 1)
    }
}

pub(crate) fn float(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_owned();
    }
    if value.is_infinite() {
        return if value.is_sign_negative() {
            "-Infinity"
        } else {
            "Infinity"
        }
        .to_owned();
    }
    if value != 0.0 && !(0.001..10_000_000.0).contains(&value.abs()) {
        let text = format!("{value:e}");
        let (mantissa, exponent) = text.split_once('e').expect("scientific notation");
        let exponent: i32 = exponent.parse().expect("numeric exponent");
        let mantissa = if mantissa.contains('.') {
            mantissa.to_owned()
        } else {
            format!("{mantissa}.0")
        };
        return format!("{mantissa}E{exponent}");
    }
    format!("{value:?}")
}

pub(crate) fn status(error: bool, warning: bool) -> &'static str {
    if error {
        "fail"
    } else if warning {
        "warn"
    } else {
        "pass"
    }
}

pub(crate) fn section(name: &str, state: &str, body: &str) -> String {
    format!(">>{name}\t{state}\n{body}>>END_MODULE\n")
}

impl FastqcStatistics {
    pub fn from_fastq(reader: impl BufRead, filename: &str, casava: bool) -> io::Result<Self> {
        Self::from_fastqs([Ok((filename.to_owned(), reader))], filename, casava)
    }

    pub fn from_fastqs<R: BufRead>(
        readers: impl IntoIterator<Item = io::Result<(String, R)>>,
        filename: &str,
        casava: bool,
    ) -> io::Result<Self> {
        Self::from_fastqs_with_options(readers, filename, casava, AnalysisOptions::default())
    }

    pub fn from_fastqs_with_options<R: BufRead>(
        readers: impl IntoIterator<Item = io::Result<(String, R)>>,
        filename: &str,
        casava: bool,
        options: AnalysisOptions,
    ) -> io::Result<Self> {
        let mut counts = Counts {
            lowest_quality: u8::MAX,
            sequence_quality: vec![0; 128],
            options,
            ..Counts::default()
        };
        let basic = BasicStatistics::from_fastqs_with(readers, filename, casava, |s, q, id| {
            counts.add(s, q, id)
        })?;
        Ok(Self { basic, counts })
    }

    /// Return the implemented report sections in their FastQC ordering.
    pub fn sections(&self) -> io::Result<Vec<String>> {
        let mut sections = vec![self.basic.report()?];
        let options = &self.counts.options;
        if !options.ignored("quality_base")
            && !self.counts.qualities.is_empty()
            && self.counts.lowest_quality > 126
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "quality character above ASCII 126",
            ));
        }
        if !options.ignored("tile")
            && self
                .counts
                .extended
                .tile_min_quality()
                .is_some_and(|q| q > 126)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "tile quality character above ASCII 126",
            ));
        }
        if options.min_length > self.counts.bases.len()
            && (!options.ignored("sequence") || !options.ignored("n_content"))
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "minimum length exceeds observed sequence length",
            ));
        }
        if options.min_length > self.counts.qualities.len()
            && !options.ignored("quality_base")
            && !self.counts.qualities.is_empty()
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "minimum length exceeds observed quality length",
            ));
        }
        if !options.ignored("tile")
            && self
                .counts
                .extended
                .tile_length()
                .is_some_and(|length| options.min_length > length)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "minimum length exceeds observed tile quality length",
            ));
        }
        if !options.ignored("quality_base") && !self.counts.qualities.is_empty() {
            sections.push(self.base_quality());
        }
        if !options.ignored("tile")
            && let Some(tile) = self.counts.extended.tile(options)
        {
            sections.push(tile);
        }
        if !options.ignored("quality_sequence")
            && self.counts.sequence_quality.iter().any(|&count| count > 0)
        {
            sections.push(self.sequence_quality());
        }
        if !options.ignored("sequence") {
            sections.push(self.base_content());
        }
        if !options.ignored("gc_sequence") {
            sections.push(self.counts.extended.gc(options));
        }
        if !options.ignored("n_content") {
            sections.push(self.n_content());
        }
        if !options.ignored("sequence_length") {
            sections.push(self.length_distribution());
        }
        if !options.ignored("duplication") {
            sections.push(self.counts.overrepresented.duplication(options));
        }
        if !options.ignored("overrepresented") {
            sections.push(self.counts.overrepresented.report(options));
        }
        if !options.ignored("adapter") {
            sections.push(self.counts.extended.adapters(options));
        }
        Ok(sections)
    }

    fn offset(&self) -> usize {
        if self.counts.lowest_quality < 64 {
            33
        } else {
            64
        }
    }

    fn base_quality(&self) -> String {
        let offset = self.offset();
        let mut body = String::from(
            "#Base\tMean\tMedian\tLower Quartile\tUpper Quartile\t10th Percentile\t90th Percentile\n",
        );
        let mut error = false;
        let mut warning = false;
        for (start, end) in groups(self.counts.qualities.len(), self.counts.options.grouping) {
            let mut mean = 0.0;
            let mut quantiles = [0.0; 5];
            let mut quantile_positions = 0;
            for counts in &self.counts.qualities[start..end] {
                let count: u64 = counts.iter().sum();
                let weighted: u64 = counts
                    .iter()
                    .enumerate()
                    .skip(offset)
                    .map(|(i, n)| (i - offset) as u64 * n)
                    .sum();
                mean += weighted as f64 / count as f64;
                if count > 100 {
                    quantile_positions += 1;
                    for (result, percentile) in quantiles.iter_mut().zip([50, 25, 75, 10, 90]) {
                        let target = count * percentile / 100;
                        let mut seen = 0;
                        for (i, &n) in counts.iter().enumerate().skip(offset) {
                            seen += n;
                            if seen >= target {
                                *result += (i - offset) as f64;
                                break;
                            }
                        }
                    }
                }
            }
            mean /= (end - start) as f64;
            for q in &mut quantiles {
                *q /= quantile_positions as f64;
            }
            error |= quantiles[1] < self.counts.options.limit("quality_base_lower", "error")
                || quantiles[0] < self.counts.options.limit("quality_base_median", "error");
            warning |= quantiles[1] < self.counts.options.limit("quality_base_lower", "warn")
                || quantiles[0] < self.counts.options.limit("quality_base_median", "warn");
            write!(body, "{}\t{}", label(start, end), float(mean)).unwrap();
            for q in quantiles {
                write!(body, "\t{}", float(q)).unwrap();
            }
            body.push('\n');
        }
        section("Per base sequence quality", status(error, warning), &body)
    }

    fn sequence_quality(&self) -> String {
        let counts = &self.counts.sequence_quality;
        let min = counts.iter().position(|&n| n > 0).unwrap();
        let max = counts.iter().rposition(|&n| n > 0).unwrap();
        let offset = self.offset() as i32;
        let mut body = String::from("#Quality\tCount\n");
        let mut max_count = 0;
        let mut most_frequent = 0;
        for (q, &count) in counts.iter().enumerate().take(max + 1).skip(min) {
            if count > max_count {
                max_count = count;
                most_frequent = q as i32 - offset;
            }
            writeln!(body, "{}\t{}", q as i32 - offset, float(count as f64)).unwrap();
        }
        section(
            "Per sequence quality scores",
            status(
                most_frequent as f64 <= self.counts.options.limit("quality_sequence", "error"),
                most_frequent as f64 <= self.counts.options.limit("quality_sequence", "warn"),
            ),
            &body,
        )
    }

    fn base_content(&self) -> String {
        let mut body = String::from("#Base\tG\tA\tT\tC\n");
        let mut error = false;
        let mut warning = false;
        for (start, end) in groups(self.counts.bases.len(), self.counts.options.grouping) {
            let mut bases = [0u64; 4];
            for position in &self.counts.bases[start..end] {
                for (i, count) in bases.iter_mut().enumerate() {
                    *count += position[i];
                }
            }
            let total: u64 = bases.iter().sum();
            let percentages = bases.map(|count| (count as f64 / total as f64) * 100.0);
            let diff = (percentages[1] - percentages[2])
                .abs()
                .max((percentages[0] - percentages[3]).abs());
            error |= diff > self.counts.options.limit("sequence", "error");
            warning |= diff > self.counts.options.limit("sequence", "warn");
            writeln!(
                body,
                "{}\t{}\t{}\t{}\t{}",
                label(start, end),
                float(percentages[2]),
                float(percentages[0]),
                float(percentages[3]),
                float(percentages[1])
            )
            .unwrap();
        }
        section("Per base sequence content", status(error, warning), &body)
    }

    fn n_content(&self) -> String {
        let mut body = String::from("#Base\tN-Count\n");
        let mut error = false;
        let mut warning = false;
        for (start, end) in groups(self.counts.bases.len(), self.counts.options.grouping) {
            let mut n = 0;
            let mut total = 0;
            for position in &self.counts.bases[start..end] {
                n += position[4];
                total += position.iter().sum::<u64>();
            }
            let percentage = 100.0 * (n as f64 / total as f64);
            error |= percentage > self.counts.options.limit("n_content", "error");
            warning |= percentage > self.counts.options.limit("n_content", "warn");
            writeln!(body, "{}\t{}", label(start, end), float(percentage)).unwrap();
        }
        section("Per base N content", status(error, warning), &body)
    }

    fn length_distribution(&self) -> String {
        let counts = &self.counts.lengths;
        let mut min = counts
            .iter()
            .position(|&n| n > 0)
            .unwrap_or(0)
            .saturating_sub(1);
        let max = counts.iter().rposition(|&n| n > 0).unwrap_or(0) + 1;
        let mut base = 1;
        let interval = if matches!(self.counts.options.grouping, Grouping::Ungrouped) {
            1
        } else {
            loop {
                if let Some(n) = [1, 2, 5]
                    .into_iter()
                    .map(|v| v * base)
                    .find(|n| (max - min) / n <= 50)
                {
                    break n;
                }
                base *= 10;
            }
        };
        min = min / interval * interval;
        let mut body = String::from("#Length\tCount\n");
        let mut start = min;
        while start <= max {
            let end = (start + interval - 1).min(max);
            let count: u64 = (start..=end).filter_map(|i| counts.get(i)).sum();
            if !(count == 0 && (start == min || start + interval > max)) {
                let name = if interval == 1 {
                    start.to_string()
                } else {
                    format!("{start}-{end}")
                };
                writeln!(body, "{name}\t{}", float(count as f64)).unwrap();
            }
            start += interval;
        }
        let error = self.counts.options.limit("sequence_length", "error") != 0.0
            && counts.first().is_some_and(|&n| n > 0);
        let warning = self.counts.options.limit("sequence_length", "warn") != 0.0
            && counts.iter().filter(|&&n| n > 0).count() > 1;
        section(
            "Sequence Length Distribution",
            status(error, warning),
            &body,
        )
    }
}
