use std::io::{self, BufRead};
use std::path::Path;
use std::fs::File;
use flate2::read::MultiGzDecoder;

use thiserror::Error;
use crate::fasta::record::{Record, RefRecord};

#[derive(Error, Debug)]
pub enum FastxError {
    #[error("IO error: {0}")]
    Io(#[from] io::Error),
    #[error("Unknown file format or empty file")]
    UnknownFormat,
    #[error("Line {line}: Malformed FASTQ: {msg}")]
    MalformedFastq { line: usize, msg: String },
    #[error("Line {line}: Truncated file")]
    Truncated { line: usize },
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum RecordType {
    Fasta,
    Fastq,
}

pub struct Reader<R> {
    reader: R,
    record_type: Option<RecordType>,
    buf: Vec<u8>,
    line_number: usize,
}

impl<R: BufRead> Reader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            record_type: None,
            buf: Vec::with_capacity(64 * 1024),
            line_number: 1,
        }
    }

    fn detect_format(&mut self) -> Result<RecordType, FastxError> {
        let buffer = self.reader.fill_buf()?;
        if buffer.is_empty() {
            return Err(FastxError::UnknownFormat);
        }
        if buffer[0] == b'>' {
            Ok(RecordType::Fasta)
        } else if buffer[0] == b'@' {
            Ok(RecordType::Fastq)
        } else {
            Err(FastxError::UnknownFormat)
        }
    }

    pub fn for_each_record<F>(&mut self, callback: F) -> Result<(), FastxError>
    where
        F: FnMut(RefRecord),
    {
        if self.record_type.is_none() {
            self.record_type = Some(self.detect_format()?);
        }
        match self.record_type.unwrap() {
            RecordType::Fastq => self.parse_fastq(callback),
            RecordType::Fasta => self.parse_fasta(callback),
        }
    }

    pub fn records(self) -> RecordIter<R> {
        RecordIter { reader: self }
    }

    fn parse_fastq<F>(&mut self, mut callback: F) -> Result<(), FastxError>
    where
        F: FnMut(RefRecord),
    {
        loop {
            self.buf.clear();
            let n1 = self.reader.read_until(b'\n', &mut self.buf)?;
            if n1 == 0 { break; }
            if self.buf[0] != b'@' {
                self.line_number += 1;
                continue;
            }
            self.line_number += 1;
            let l1_end = trim_newline(&self.buf);
            let head_range = 1..l1_end;

            let seq_start = self.buf.len();
            let n2 = self.reader.read_until(b'\n', &mut self.buf)?;
            if n2 == 0 { break; }
            self.line_number += 1;
            let l2_end = seq_start + trim_newline(&self.buf[seq_start..]);
            let seq_range = seq_start..l2_end;

            let plus_start = self.buf.len();
            let n3 = self.reader.read_until(b'\n', &mut self.buf)?;
            if n3 == 0 { break; }
            if self.buf[plus_start] != b'+' {
                self.line_number += 1;
                continue;
            }
            self.line_number += 1;

            let qual_start = self.buf.len();
            let n4 = self.reader.read_until(b'\n', &mut self.buf)?;
            if n4 == 0 { break; }
            self.line_number += 1;
            let l4_end = qual_start + trim_newline(&self.buf[qual_start..]);
            let qual_range = qual_start..l4_end;

            if (seq_range.end - seq_range.start) != (qual_range.end - qual_range.start) {
                continue;
            }

            {
                let r = RefRecord {
                    head: &self.buf[head_range],
                    seq: &self.buf[seq_range],
                    qual: Some(&self.buf[qual_range]),
                };
                callback(r);
            }
        }
        Ok(())
    }

    fn parse_fasta<F>(&mut self, mut callback: F) -> Result<(), FastxError>
    where
        F: FnMut(RefRecord),
    {
        let mut seq_buf = Vec::new();
        let mut header_buf = Vec::new();

        self.buf.clear();
        if self.reader.read_until(b'\n', &mut self.buf)? == 0 { return Ok(()); }
        self.line_number += 1;
        if self.buf[0] != b'>' { return Err(FastxError::UnknownFormat); }

        loop {
            header_buf.clear();
            header_buf.extend_from_slice(&self.buf);
            seq_buf.clear();

            loop {
                self.buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.buf)?;
                if n == 0 { break; }
                self.line_number += 1;
                if self.buf[0] == b'>' { break; }
                let l_end = trim_newline(&self.buf);
                seq_buf.extend_from_slice(&self.buf[..l_end]);
            }

            let l1_end = trim_newline(&header_buf);
            let r = RefRecord {
                head: &header_buf[1..l1_end],
                seq: &seq_buf,
                qual: None,
            };
            callback(r);

            if self.buf.is_empty() { break; }
        }
        Ok(())
    }

    pub fn read_next(&mut self) -> Result<Option<Record>, FastxError> {
        if self.record_type.is_none() {
            self.record_type = Some(self.detect_format()?);
        }
        match self.record_type.unwrap() {
            RecordType::Fastq => self.read_next_fastq(),
            RecordType::Fasta => self.read_next_fasta(),
        }
    }

    fn read_next_fastq(&mut self) -> Result<Option<Record>, FastxError> {
        loop {
            self.buf.clear();
            let n1 = self.reader.read_until(b'\n', &mut self.buf)?;
            if n1 == 0 { return Ok(None); }
            if self.buf[0] != b'@' {
                self.line_number += 1;
                continue;
            }
            self.line_number += 1;
            let h_end = trim_newline(&self.buf);
            let name_line = String::from_utf8_lossy(&self.buf[1..h_end]).to_string();
            let mut parts = name_line.splitn(2, char::is_whitespace);
            let name = parts.next().unwrap_or("").to_string();
            let desc = parts.next().map(|s| s.to_string());

            self.buf.clear();
            if self.reader.read_until(b'\n', &mut self.buf)? == 0 { return Ok(None); }
            self.line_number += 1;
            let s_end = trim_newline(&self.buf);
            let seq = self.buf[..s_end].to_vec();

            self.buf.clear();
            if self.reader.read_until(b'\n', &mut self.buf)? == 0 { return Ok(None); }
            self.line_number += 1;

            self.buf.clear();
            if self.reader.read_until(b'\n', &mut self.buf)? == 0 { return Ok(None); }
            self.line_number += 1;
            let q_end = trim_newline(&self.buf);
            let qual = self.buf[..q_end].to_vec();

            return Ok(Some(Record::new(name, desc, seq, Some(qual))));
        }
    }

    fn read_next_fasta(&mut self) -> Result<Option<Record>, FastxError> {
        if self.buf.is_empty() {
            if self.reader.read_until(b'\n', &mut self.buf)? == 0 { return Ok(None); }
            self.line_number += 1;
        }

        if self.buf[0] != b'>' {
            return Ok(None);
        }

        let h_end = trim_newline(&self.buf);
        let name_line = String::from_utf8_lossy(&self.buf[1..h_end]).to_string();
        let mut parts = name_line.splitn(2, char::is_whitespace);
        let name = parts.next().unwrap_or("").to_string();
        let desc = parts.next().map(|s| s.to_string());

        let mut seq = Vec::new();
        loop {
            self.buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.buf)?;
            if n == 0 {
                self.buf.clear();
                break;
            }
            self.line_number += 1;
            if self.buf[0] == b'>' { break; }
            let l_end = trim_newline(&self.buf);
            seq.extend_from_slice(&self.buf[..l_end]);
        }

        Ok(Some(Record::new(name, desc, seq, None)))
    }
}

fn trim_newline(buf: &[u8]) -> usize {
    if buf.ends_with(b"\r\n") {
        buf.len().saturating_sub(2)
    } else if buf.ends_with(b"\n") {
        buf.len().saturating_sub(1)
    } else {
        buf.len()
    }
}

pub struct RecordIter<R> {
    reader: Reader<R>,
}

impl<R: BufRead> Iterator for RecordIter<R> {
    type Item = Result<Record, FastxError>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.reader.read_next() {
            Ok(Some(record)) => Some(Ok(record)),
            Ok(None) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Reader<Box<dyn BufRead + Send>>> {
    if path.as_ref().as_os_str() == "-" {
        let stdin = io::stdin();
        return Ok(Reader::new(Box::new(io::BufReader::new(stdin))));
    }

    let file = File::open(path.as_ref()).map_err(|e| {
        io::Error::new(e.kind(), format!("Failed to open '{}': {}", path.as_ref().display(), e))
    })?;
    let is_gz = path.as_ref().to_string_lossy().ends_with(".gz");

    let reader: Box<dyn BufRead + Send> = if is_gz {
        Box::new(io::BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(io::BufReader::new(file))
    };
    Ok(Reader::new(reader))
}
