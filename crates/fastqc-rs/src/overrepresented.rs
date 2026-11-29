use crate::AnalysisOptions;
use crate::positional::{float, section, status};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io;

#[derive(Default)]
pub(crate) struct Overrepresented {
    sequences: HashMap<Vec<u8>, (u32, usize)>,
    total: u64,
    count_at_limit: u64,
}

fn java_hash(sequence: &[u8]) -> u32 {
    let hash = sequence
        .iter()
        .fold(0u32, |h, &c| h.wrapping_mul(31).wrapping_add(c as u32));
    hash ^ (hash >> 16)
}

fn capacity(size: usize) -> usize {
    let mut capacity = 16;
    while size > capacity * 3 / 4 {
        capacity *= 2;
    }
    capacity
}

impl Overrepresented {
    pub(crate) fn add(&mut self, sequence: &[u8], duplication_length: usize) -> io::Result<()> {
        self.total += 1;
        let length = if duplication_length == 0 {
            sequence.len().min(50)
        } else {
            duplication_length
        };
        let sequence = sequence.get(..length).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "duplication length exceeds sequence length",
            )
        })?;
        let frozen = self.sequences.len() >= 100_000;
        let size = self.sequences.len();
        if let Some((count, _)) = self.sequences.get_mut(sequence) {
            *count += 1;
            if !frozen {
                self.count_at_limit = self.total;
            }
        } else if !frozen {
            self.sequences.insert(sequence.to_vec(), (1, size));
            self.count_at_limit = self.total;
        }
        Ok(())
    }

    pub(crate) fn duplication(&self, options: &AnalysisOptions) -> String {
        let mut collated: HashMap<u32, u32> = HashMap::new();
        for &(count, _) in self.sequences.values() {
            *collated.entry(count).or_default() += 1;
        }
        let capacity = capacity(collated.len());
        let mut entries: Vec<_> = collated.into_iter().collect();
        entries
            .sort_by_key(|&(count, _)| ((count ^ (count >> 16)) as usize & (capacity - 1), count));
        let mut bins = [0.0; 16];
        let mut dedup = 0.0;
        let mut raw = 0.0;
        for (level, observations) in entries {
            let corrected = if self.count_at_limit == self.total
                || self.total - (observations as u64) < self.count_at_limit
            {
                observations as f64
            } else {
                let limit = 1.0 - (observations as f64 / (observations as f64 + 0.01));
                let mut probability = 1.0;
                for i in 0..self.count_at_limit {
                    probability *=
                        ((self.total - i) as f64 - level as f64) / (self.total - i) as f64;
                    if probability < limit {
                        probability = 0.0;
                        break;
                    }
                }
                observations as f64 / (1.0 - probability)
            };
            dedup += corrected;
            raw += corrected * level as f64;
            let slot = match level {
                1..=9 => level as usize - 1,
                10..=50 => 9,
                51..=100 => 10,
                101..=500 => 11,
                501..=1000 => 12,
                1001..=5000 => 13,
                5001..=10000 => 14,
                _ => 15,
            };
            bins[slot] += corrected * level as f64;
        }
        let percent = if raw == 0.0 {
            100.0
        } else {
            dedup / raw * 100.0
        };
        let mut body = format!(
            "#Total Deduplicated Percentage\t{}\n#Duplication Level\tPercentage of total\n",
            float(percent)
        );
        let labels = [
            "1", "2", "3", "4", "5", "6", "7", "8", "9", ">10", ">50", ">100", ">500", ">1k",
            ">5k", ">10k+",
        ];
        for (label, count) in labels.into_iter().zip(bins) {
            writeln!(body, "{label}\t{}", float(count / raw * 100.0)).unwrap();
        }
        section(
            "Sequence Duplication Levels",
            status(
                percent < options.limit("duplication", "error"),
                percent < options.limit("duplication", "warn"),
            ),
            &body,
        )
    }

    pub(crate) fn report(&self, options: &AnalysisOptions) -> String {
        let cap = capacity(self.sequences.len());
        let mut entries: Vec<_> = self
            .sequences
            .iter()
            .filter(|(_, (count, _))| {
                *count as f64 / self.total as f64 * 100.0 > options.limit("overrepresented", "warn")
            })
            .collect();
        entries.sort_by(|(seq_a, (count_a, order_a)), (seq_b, (count_b, order_b))| {
            count_b
                .cmp(count_a)
                .then(
                    (java_hash(seq_a) as usize & (cap - 1))
                        .cmp(&(java_hash(seq_b) as usize & (cap - 1))),
                )
                .then(order_a.cmp(order_b))
        });
        let mut body = String::new();
        if !entries.is_empty() {
            body.push_str("#Sequence\tCount\tPercentage\tPossible Source\n");
            for (sequence, (count, _)) in &entries {
                writeln!(
                    body,
                    "{}\t{}\t{}\t{}",
                    String::from_utf8_lossy(sequence),
                    count,
                    float(*count as f64 / self.total as f64 * 100.0),
                    contaminant(sequence, &options.contaminants)
                )
                .unwrap();
            }
        }
        let max = entries.first().map_or(0.0, |(_, (count, _))| {
            *count as f64 / self.total as f64 * 100.0
        });
        section(
            "Overrepresented sequences",
            status(
                max > options.limit("overrepresented", "error"),
                !entries.is_empty(),
            ),
            &body,
        )
    }
}

fn contaminant(query: &[u8], contaminants: &[(String, Vec<u8>)]) -> String {
    let mut best: Option<(usize, usize, &str)> = None;
    for (name, sequence) in contaminants {
        let forward = sequence.as_slice();
        let reverse: Vec<u8> = forward
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => *base,
            })
            .collect();
        let mut candidate = None;
        if (8..20).contains(&query.len())
            && (forward.windows(query.len()).any(|w| w == query)
                || reverse.windows(query.len()).any(|w| w == query))
        {
            candidate = Some((query.len(), 100));
        }
        if candidate.is_none() {
            for reference in [forward, reverse.as_slice()] {
                for offset in (20isize - reference.len() as isize)..(query.len() as isize - 20) {
                    if let Some(hit) = align(reference, query, offset)
                        && candidate.is_none_or(|(length, _)| hit.0 > length)
                    {
                        candidate = Some(hit);
                    }
                }
            }
        }
        if let Some((length, identity)) = candidate
            && best.is_none_or(|(best_length, best_identity, _)| {
                length > best_length || (length == best_length && identity > best_identity)
            })
        {
            best = Some((length, identity, name.as_str()));
        }
    }
    best.map_or_else(
        || "No Hit".to_owned(),
        |(length, identity, name)| format!("{name} ({identity}% over {length}bp)"),
    )
}

fn align(reference: &[u8], query: &[u8], offset: isize) -> Option<(usize, usize)> {
    let mut best = None;
    let (mut start, mut end, mut mismatches) = (0usize, 0usize, 0usize);
    for (i, &base) in reference.iter().enumerate() {
        let q = i as isize + offset;
        if q < 0 {
            start = i + 1;
            continue;
        }
        if q >= query.len() as isize {
            break;
        }
        if base == query[q as usize] {
            end = i;
        } else {
            mismatches += 1;
            if mismatches > 1 {
                if end >= start && end - start + 1 > 20 {
                    let length = end - start + 1;
                    let hit = (length, (length - (mismatches - 1)) * 100 / length);
                    if best.is_none_or(|b: (usize, usize)| hit > b) {
                        best = Some(hit);
                    }
                }
                start = i + 1;
                end = i + 1;
                mismatches = 0;
            }
        }
    }
    if end >= start && end - start + 1 > 20 {
        let length = end - start + 1;
        let hit = (length, (length - mismatches) * 100 / length);
        if best.is_none_or(|b| hit > b) {
            best = Some(hit);
        }
    }
    best
}
