use std::io::{self, BufRead, Read};

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

struct Record {
    name: String,
    flag: u16,
    sequence: Vec<u8>,
    quality: Vec<u8>,
    cigar: Vec<(usize, u8)>,
}

impl Record {
    fn normalize(&mut self, mapped: bool) -> io::Result<bool> {
        if mapped && self.flag & 4 != 0 {
            return Ok(false);
        }
        if mapped {
            let left = self
                .cigar
                .first()
                .filter(|(_, op)| *op == b'S')
                .map_or(0, |(len, _)| *len);
            let right = self
                .cigar
                .last()
                .filter(|(_, op)| *op == b'S')
                .map_or(0, |(len, _)| *len);
            if left + right > self.sequence.len() || left + right > self.quality.len() {
                return Err(invalid("soft clipping exceeds sequence or quality length"));
            }
            self.sequence = self.sequence[left..self.sequence.len() - right].to_vec();
            self.quality = self.quality[left..self.quality.len() - right].to_vec();
        }
        if self.flag & 16 != 0 {
            self.sequence.reverse();
            for base in &mut self.sequence {
                *base = match base.to_ascii_uppercase() {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    other => other,
                };
            }
            self.quality.reverse();
        }
        Ok(true)
    }

    fn fastq(&self) -> Vec<u8> {
        let mut bytes = format!("@{}\n", self.name).into_bytes();
        bytes.extend(&self.sequence);
        bytes.extend(b"\n+\n");
        bytes.extend(&self.quality);
        bytes.push(b'\n');
        bytes
    }
}

enum Source {
    Sam(Box<dyn BufRead>),
    Bam(Box<dyn Read>),
}

pub struct AlignmentReader {
    source: Source,
    mapped: bool,
    buffer: Vec<u8>,
    position: usize,
}

fn u32_at(bytes: &[u8], offset: usize) -> io::Result<u32> {
    let slice = bytes
        .get(offset..offset + 4)
        .ok_or_else(|| invalid("truncated BAM record"))?;
    Ok(u32::from_le_bytes(slice.try_into().expect("four bytes")))
}

fn take<'a>(data: &'a [u8], offset: &mut usize, len: usize) -> io::Result<&'a [u8]> {
    let end = offset
        .checked_add(len)
        .ok_or_else(|| invalid("invalid BAM length"))?;
    let slice = data
        .get(*offset..end)
        .ok_or_else(|| invalid("truncated BAM record"))?;
    *offset = end;
    Ok(slice)
}

fn read_i32(reader: &mut impl Read) -> io::Result<i32> {
    let mut buffer = [0; 4];
    reader.read_exact(&mut buffer)?;
    Ok(i32::from_le_bytes(buffer))
}

fn nonnegative(value: i32) -> io::Result<usize> {
    usize::try_from(value).map_err(|_| invalid("negative BAM length"))
}

impl AlignmentReader {
    pub fn sam(reader: Box<dyn BufRead>, mapped: bool) -> Self {
        Self {
            source: Source::Sam(reader),
            mapped,
            buffer: Vec::new(),
            position: 0,
        }
    }

    pub fn bam(mut reader: Box<dyn Read>, mapped: bool) -> io::Result<Self> {
        let mut magic = [0; 4];
        reader.read_exact(&mut magic)?;
        if &magic != b"BAM\x01" {
            return Err(invalid("invalid BAM magic"));
        }
        let text_len = nonnegative(read_i32(&mut reader)?)?;
        if io::copy(&mut reader.by_ref().take(text_len as u64), &mut io::sink())? != text_len as u64
        {
            return Err(invalid("truncated BAM header"));
        }
        let references = nonnegative(read_i32(&mut reader)?)?;
        for _ in 0..references {
            let name_len = nonnegative(read_i32(&mut reader)?)?;
            if io::copy(&mut reader.by_ref().take(name_len as u64), &mut io::sink())?
                != name_len as u64
            {
                return Err(invalid("truncated BAM reference"));
            }
            read_i32(&mut reader)?;
        }
        Ok(Self {
            source: Source::Bam(reader),
            mapped,
            buffer: Vec::new(),
            position: 0,
        })
    }

    fn next_record(&mut self) -> io::Result<Option<Record>> {
        match &mut self.source {
            Source::Sam(reader) => {
                let mut line = String::new();
                loop {
                    line.clear();
                    if reader.read_line(&mut line)? == 0 {
                        return Ok(None);
                    }
                    if line.starts_with('@') {
                        continue;
                    }
                    let fields: Vec<&str> =
                        line.trim_end_matches(['\n', '\r']).split('\t').collect();
                    if fields.len() < 11 {
                        return Err(invalid("SAM record has fewer than 11 fields"));
                    }
                    let flag = fields[1].parse().map_err(|_| invalid("invalid SAM flag"))?;
                    let mut cigar = Vec::new();
                    if fields[5] != "*" {
                        let mut len = 0usize;
                        for byte in fields[5].bytes() {
                            if byte.is_ascii_digit() {
                                len = len
                                    .checked_mul(10)
                                    .and_then(|v| v.checked_add((byte - b'0') as usize))
                                    .ok_or_else(|| invalid("invalid SAM CIGAR"))?;
                            } else {
                                if len == 0 || !b"MIDNSHP=X".contains(&byte) {
                                    return Err(invalid("invalid SAM CIGAR"));
                                }
                                cigar.push((len, byte));
                                len = 0;
                            }
                        }
                        if len != 0 {
                            return Err(invalid("invalid SAM CIGAR"));
                        }
                    }
                    return Ok(Some(Record {
                        name: fields[0].to_owned(),
                        flag,
                        sequence: fields[9].as_bytes().to_vec(),
                        quality: fields[10].as_bytes().to_vec(),
                        cigar,
                    }));
                }
            }
            Source::Bam(reader) => {
                let mut first = [0; 4];
                let n = reader.read(&mut first[..1])?;
                if n == 0 {
                    return Ok(None);
                }
                reader.read_exact(&mut first[1..])?;
                let length = nonnegative(i32::from_le_bytes(first))?;
                let mut data = vec![0; length];
                reader.read_exact(&mut data)?;
                let read_name_len = (u32_at(&data, 8)? & 0xff) as usize;
                let flag_cigar = u32_at(&data, 12)?;
                let flag = (flag_cigar >> 16) as u16;
                let cigar_len = (flag_cigar & 0xffff) as usize;
                let sequence_len = nonnegative(u32_at(&data, 16)? as i32)?;
                let mut offset = 32;
                let name = take(&data, &mut offset, read_name_len)?;
                let name = name
                    .strip_suffix(&[0])
                    .ok_or_else(|| invalid("invalid BAM read name"))?;
                let name = std::str::from_utf8(name)
                    .map_err(|_| invalid("non-UTF8 BAM read name"))?
                    .to_owned();
                let mut cigar = Vec::with_capacity(cigar_len);
                for _ in 0..cigar_len {
                    let value = u32::from_le_bytes(
                        take(&data, &mut offset, 4)?.try_into().expect("four bytes"),
                    );
                    let op = *b"MIDNSHP=XB"
                        .get((value & 15) as usize)
                        .ok_or_else(|| invalid("invalid BAM CIGAR"))?;
                    cigar.push(((value >> 4) as usize, op));
                }
                let encoded = take(&data, &mut offset, sequence_len.div_ceil(2))?;
                let alphabet = b"=ACMGRSVTWYHKDBN";
                let sequence = if sequence_len == 0 {
                    b"*".to_vec()
                } else {
                    (0..sequence_len)
                        .map(|i| {
                            let b = encoded[i / 2];
                            alphabet[if i % 2 == 0 { b >> 4 } else { b & 15 } as usize]
                        })
                        .collect()
                };
                let qualities = take(&data, &mut offset, sequence_len)?;
                let quality = if qualities.is_empty() || qualities.first() == Some(&255) {
                    b"*".to_vec()
                } else {
                    qualities
                        .iter()
                        .map(|q| {
                            q.checked_add(33)
                                .ok_or_else(|| invalid("invalid BAM quality"))
                        })
                        .collect::<io::Result<Vec<_>>>()?
                };
                Ok(Some(Record {
                    name,
                    flag,
                    sequence,
                    quality,
                    cigar,
                }))
            }
        }
    }
}

impl Read for AlignmentReader {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() {
            return Ok(0);
        }
        while self.position == self.buffer.len() {
            let Some(mut record) = self.next_record()? else {
                return Ok(0);
            };
            if !record.normalize(self.mapped)? {
                continue;
            }
            self.buffer = record.fastq();
            self.position = 0;
        }
        let count = output.len().min(self.buffer.len() - self.position);
        output[..count].copy_from_slice(&self.buffer[self.position..self.position + count]);
        self.position += count;
        Ok(count)
    }
}
