use crate::AnalysisOptions;
use crate::positional::{float, groups, label, section, status};
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;

#[derive(Default)]
pub(crate) struct Extended {
    gc: Vec<f64>,
    models: HashMap<usize, Vec<u32>>,
    total: u64,
    longest: usize,
    adapters: Vec<Vec<u64>>,
    tile_invalid: bool,
    tile_split: Option<usize>,
    tile_count: u64,
    tile_quality_min: Option<u8>,
    tiles: BTreeMap<i32, Vec<(u64, u64)>>,
    tile_length: usize,
}

fn gc_range(length: usize, count: usize) -> (usize, usize) {
    let low = ((count as f64 - 0.5).max(0.0) * 100.0 / length as f64).round() as usize;
    let high = ((count as f64 + 0.5).min(length as f64) * 100.0 / length as f64).round() as usize;
    (low, high)
}

impl Extended {
    pub(crate) fn add(
        &mut self,
        sequence: &[u8],
        quality: &[u8],
        id: &str,
        options: &AnalysisOptions,
    ) {
        self.add_gc(sequence);
        self.add_adapters(sequence, options);
        self.add_tile(quality, id);
    }

    fn add_gc(&mut self, sequence: &[u8]) {
        let length = if sequence.len() > 1000 {
            sequence.len() / 1000 * 1000
        } else if sequence.len() > 100 {
            sequence.len() / 100 * 100
        } else {
            sequence.len()
        };
        if length == 0 {
            return;
        }
        if self.gc.is_empty() {
            self.gc.resize(101, 0.0);
        }
        let claims = self.models.entry(length).or_insert_with(|| {
            let mut claims = vec![0; 101];
            for count in 0..=length {
                let (low, high) = gc_range(length, count);
                for claim in &mut claims[low..=high] {
                    *claim += 1;
                }
            }
            claims
        });
        let count = sequence[..length]
            .iter()
            .filter(|&&b| b == b'G' || b == b'C')
            .count();
        let (low, high) = gc_range(length, count);
        for (i, &claim) in claims.iter().enumerate().take(high + 1).skip(low) {
            self.gc[i] += 1.0 / claim as f64;
        }
    }

    pub(crate) fn gc(&self, options: &AnalysisOptions) -> String {
        let distribution = if self.gc.is_empty() {
            vec![0.0; 101]
        } else {
            self.gc.clone()
        };
        let total: f64 = distribution.iter().sum();
        let mut mode = 0;
        let mut mode_count = 0.0;
        for (i, &count) in distribution.iter().enumerate() {
            if count > mode_count {
                mode = i;
                mode_count = count;
            }
        }
        let mut modes = Vec::new();
        let mut upper = mode;
        while upper < 101 && distribution[upper] > mode_count - mode_count / 10.0 {
            modes.push(upper);
            upper += 1;
        }
        let mut lower = mode as i32 - 1;
        while lower >= 0 && distribution[lower as usize] > mode_count - mode_count / 10.0 {
            modes.push(lower as usize);
            lower -= 1;
        }
        let centre = if lower < 0 || upper == 101 {
            mode as f64
        } else {
            modes.iter().sum::<usize>() as f64 / modes.len() as f64
        };
        let variance = distribution
            .iter()
            .enumerate()
            .map(|(i, count)| (i as f64 - centre).powi(2) * count)
            .sum::<f64>()
            / (total - 1.0);
        let stdev = variance.sqrt();
        let mut deviation = 0.0;
        let mut body = String::from("#GC Content\tCount\n");
        for (i, &observed) in distribution.iter().enumerate() {
            let probability = 1.0 / (2.0 * std::f64::consts::PI * stdev * stdev).sqrt()
                * std::f64::consts::E.powf(-((i as f64 - centre).powi(2) / (2.0 * stdev * stdev)));
            deviation += (probability * total - observed).abs();
            writeln!(body, "{i}\t{}", float(observed)).unwrap();
        }
        deviation = deviation / total * 100.0;
        section(
            "Per sequence GC content",
            status(
                deviation > options.limit("gc_sequence", "error"),
                deviation > options.limit("gc_sequence", "warn"),
            ),
            &body,
        )
    }

    fn add_adapters(&mut self, sequence: &[u8], options: &AnalysisOptions) {
        self.total += 1;
        let longest_adapter = options
            .adapters
            .iter()
            .map(|(_, seq)| seq.len())
            .max()
            .unwrap_or(0);
        if self.adapters.is_empty() {
            self.adapters.resize(options.adapters.len(), Vec::new());
        }
        if sequence.len() > self.longest && sequence.len() > longest_adapter {
            self.longest = sequence.len();
            let length = self.longest - longest_adapter + 1;
            for positions in &mut self.adapters {
                positions.resize(length, positions.last().copied().unwrap_or(0));
            }
        }
        for ((_, adapter), positions) in options.adapters.iter().zip(&mut self.adapters) {
            if let Some(index) = sequence.windows(adapter.len()).position(|w| w == adapter) {
                for position in positions.iter_mut().skip(index) {
                    *position += 1;
                }
            }
        }
    }

    pub(crate) fn adapters(&self, options: &AnalysisOptions) -> String {
        let longest_adapter = options
            .adapters
            .iter()
            .map(|(_, seq)| seq.len())
            .max()
            .unwrap_or(0);
        if self.longest < longest_adapter {
            return section("Adapter Content", "warn", "");
        }
        let mut body = String::from("#Position");
        for (name, _) in &options.adapters {
            write!(body, "\t{name}").unwrap();
        }
        body.push('\n');
        let mut error = false;
        let mut warning = false;
        for (start, end) in groups(
            (self.longest - longest_adapter + 1).max(options.min_length),
            options.grouping,
        ) {
            write!(body, "{}", label(start, end)).unwrap();
            for positions in &self.adapters {
                let percentage = positions
                    .get(start..end.min(positions.len()))
                    .unwrap_or(&[])
                    .iter()
                    .map(|&n| n as f64 * 100.0 / self.total as f64)
                    .fold(0.0, |sum, value| sum + value)
                    / (end - start) as f64;
                error |= percentage > options.limit("adapter", "error");
                warning |= percentage > options.limit("adapter", "warn");
                write!(body, "\t{}", float(percentage)).unwrap();
            }
            body.push('\n');
        }
        section("Adapter Content", status(error, warning), &body)
    }

    fn add_tile(&mut self, quality: &[u8], id: &str) {
        if self.tile_invalid || quality.is_empty() {
            return;
        }
        self.tile_count += 1;
        if self.tile_count > 10000 && !self.tile_count.is_multiple_of(10) {
            return;
        }
        let parts: Vec<_> = id.split(':').collect();
        let split = match self.tile_split {
            Some(position) => position,
            None if parts.len() >= 7 => 4,
            None if parts.len() >= 5 => 2,
            None => {
                self.tile_invalid = true;
                return;
            }
        };
        self.tile_split = Some(split);
        let tile = match parts.get(split).and_then(|s| s.parse::<i32>().ok()) {
            Some(tile) => tile,
            None => {
                self.tile_invalid = true;
                return;
            }
        };
        if !self.tiles.contains_key(&tile) && self.tiles.len() > 2500 {
            self.tile_invalid = true;
            self.tiles.clear();
            return;
        }
        self.tile_length = self.tile_length.max(quality.len());
        let counts = self.tiles.entry(tile).or_default();
        counts.resize(self.tile_length, (0, 0));
        for (i, &q) in quality.iter().enumerate() {
            counts[i].0 += q as u64;
            counts[i].1 += 1;
            self.tile_quality_min = Some(self.tile_quality_min.map_or(q, |min| min.min(q)));
        }
    }

    pub(crate) fn tile(&self, options: &AnalysisOptions) -> Option<String> {
        if self.tile_invalid || self.tile_length == 0 {
            return None;
        }
        let offset = if self.tile_quality_min.unwrap_or(126) < 64 {
            33
        } else {
            64
        };
        let groups = groups(self.tile_length, options.grouping);
        let mut means = Vec::new();
        for counts in self.tiles.values() {
            let mut values = Vec::new();
            for &(start, end) in &groups {
                let mut sum = 0.0;
                let mut count = 0;
                for (raw_sum, n) in counts.iter().skip(start).take(end - start) {
                    if *n > 0 {
                        sum += (raw_sum - offset * n) as f64 / *n as f64;
                        count += 1;
                    }
                }
                values.push(if count == 0 { 0.0 } else { sum / count as f64 });
            }
            means.push(values);
        }
        let mut max: f64 = 0.0;
        for i in 0..groups.len() {
            let average = means.iter().map(|row| row[i]).sum::<f64>() / means.len() as f64;
            for row in &mut means {
                row[i] -= average;
                max = max.max(row[i].abs());
            }
        }
        let mut body = String::from("#Tile\tBase\tMean\n");
        for ((tile, _), row) in self.tiles.iter().zip(means) {
            for ((start, end), value) in groups.iter().zip(row) {
                writeln!(body, "{tile}\t{}\t{}", label(*start, *end), float(value)).unwrap();
            }
        }
        Some(section(
            "Per tile sequence quality",
            status(
                max > options.limit("tile", "error"),
                max > options.limit("tile", "warn"),
            ),
            &body,
        ))
    }

    pub(crate) fn tile_length(&self) -> Option<usize> {
        if self.tile_invalid || self.tile_length == 0 {
            None
        } else {
            Some(self.tile_length)
        }
    }

    pub(crate) fn tile_min_quality(&self) -> Option<u8> {
        if self.tile_invalid {
            None
        } else {
            self.tile_quality_min
        }
    }
}
