use crate::Grouping;
use std::collections::HashMap;
use std::io;

#[derive(Clone)]
pub struct AnalysisOptions {
    pub grouping: Grouping,
    pub duplication_length: usize,
    pub min_length: usize,
    limits: HashMap<String, f64>,
    pub(crate) adapters: Vec<(String, Vec<u8>)>,
    pub(crate) contaminants: Vec<(String, Vec<u8>)>,
}

fn default_limits() -> HashMap<String, f64> {
    let mut limits = HashMap::new();
    for (name, warn, error) in [
        ("duplication", 70.0, 50.0),
        ("kmer", 2.0, 5.0),
        ("n_content", 5.0, 20.0),
        ("overrepresented", 0.1, 1.0),
        ("quality_base_lower", 10.0, 5.0),
        ("quality_base_median", 25.0, 20.0),
        ("sequence", 10.0, 20.0),
        ("gc_sequence", 15.0, 30.0),
        ("quality_sequence", 20.0, 27.0),
        ("tile", 5.0, 10.0),
        ("sequence_length", 1.0, 1.0),
        ("adapter", 5.0, 10.0),
    ] {
        limits.insert(format!("{name}:warn"), warn);
        limits.insert(format!("{name}:error"), error);
        limits.insert(format!("{name}:ignore"), 0.0);
    }
    limits.insert("quality_base:ignore".into(), 0.0);
    limits
}

fn parse_limits(data: &str, limits: &mut HashMap<String, f64>) -> io::Result<()> {
    for (index, line) in data.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<_> = line.split_whitespace().collect();
        if fields.len() != 3 || !["warn", "error", "ignore"].contains(&fields[1]) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid limits line {}", index + 1),
            ));
        }
        let value: f64 = fields[2].parse().map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid limits value on line {}", index + 1),
            )
        })?;
        limits.insert(format!("{}:{}", fields[0], fields[1]), value);
    }
    Ok(())
}

fn parse_sequences(data: &str) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut results = Vec::new();
    for (index, line) in data.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<_> = line.split('\t').filter(|part| !part.is_empty()).collect();
        if fields.len() != 2 || !fields[1].is_ascii() || fields[1].is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid sequence list line {}", index + 1),
            ));
        }
        results.push((fields[0].to_owned(), fields[1].as_bytes().to_vec()));
    }
    if results.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "empty sequence list",
        ));
    }
    Ok(results)
}

impl Default for AnalysisOptions {
    fn default() -> Self {
        let mut limits = default_limits();
        parse_limits(include_str!("../data/limits.txt"), &mut limits)
            .expect("valid bundled FastQC limits");
        Self {
            grouping: Grouping::Linear,
            duplication_length: 0,
            min_length: 0,
            limits,
            adapters: parse_sequences(include_str!("../data/adapter_list.txt"))
                .expect("valid bundled adapters"),
            contaminants: parse_sequences(include_str!("../data/contaminant_list.txt"))
                .expect("valid bundled contaminants"),
        }
    }
}

impl AnalysisOptions {
    pub fn set_limits(&mut self, data: &str) -> io::Result<()> {
        let mut limits = default_limits();
        limits.remove("gc_sequence:ignore");
        parse_limits(data, &mut limits)?;
        if !limits.contains_key("gc_sequence:ignore") {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "limits file must define gc_sequence ignore",
            ));
        }
        self.limits = limits;
        Ok(())
    }

    pub fn set_adapters(&mut self, data: &str) -> io::Result<()> {
        self.adapters = parse_sequences(data)?;
        Ok(())
    }

    pub fn set_contaminants(&mut self, data: &str) -> io::Result<()> {
        let mut contaminants = parse_sequences(data)?;
        for (_, sequence) in &mut contaminants {
            sequence.make_ascii_uppercase();
            if !sequence.iter().all(|base| b"ACGT".contains(base)) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid contaminant base",
                ));
            }
        }
        self.contaminants = contaminants;
        Ok(())
    }

    pub(crate) fn limit(&self, module: &str, level: &str) -> f64 {
        self.limits
            .get(&format!("{module}:{level}"))
            .copied()
            .unwrap_or(0.0)
    }

    pub(crate) fn ignored(&self, module: &str) -> bool {
        self.limit(module, "ignore") > 0.0
    }
}
