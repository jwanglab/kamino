//! PAF (Pairwise mApping Format) file parsing.
//!
//! PAF is a tab-separated format with 12 mandatory fields:
//!   0: query name, 1: query length, 2: query start, 3: query end, 4: strand (+/-),
//!   5: target name, 6: target length, 7: target start, 8: target end,
//!   9: matches, 10: alignment block length, 11: mapping quality
//! Optional tags include `cg:Z:CIGAR` and `cs:Z:CS_STRING`.

use std::fs::File;
use std::io::{self, BufRead, BufReader};

use flate2::read::MultiGzDecoder;

/// A single PAF alignment record.
#[derive(Debug, Clone)]
pub struct PafRecord {
    /// Query sequence name.
    pub qn: String,
    /// Query sequence length.
    pub ql: u32,
    /// Query start (0-based).
    pub qs: u32,
    /// Query end (0-based).
    pub qe: u32,
    /// True if alignment is on the reverse strand.
    pub rev: bool,
    /// Target sequence name.
    pub tn: String,
    /// Target sequence length.
    pub tl: u32,
    /// Target start (0-based).
    pub ts: u32,
    /// Target end (0-based).
    pub te: u32,
    /// Number of matching bases.
    pub ml: u32,
    /// Alignment block length.
    pub bl: u32,
    /// Mapping quality (0-255).
    pub mq: u8,
    /// CIGAR string from `cg:Z:` tag, if present.
    pub cigar: Option<String>,
    /// CS string from `cs:Z:` tag, if present.
    pub cs: Option<String>,
}

/// Streaming reader for PAF files (plain text or gzip-compressed).
pub struct PafReader {
    reader: Box<dyn BufRead>,
    buf: String,
}

impl PafReader {
    /// Open a PAF file for reading. Supports both plain `.paf` and `.paf.gz`
    /// (or any `.gz` suffix). Pass `"-"` to read from stdin.
    pub fn open(path: &str) -> io::Result<Self> {
        let reader: Box<dyn BufRead> = if path == "-" {
            Box::new(BufReader::new(io::stdin()))
        } else if path.ends_with(".gz") {
            let file = File::open(path).map_err(|e| {
                io::Error::new(e.kind(), format!("Failed to open '{}': {}", path, e))
            })?;
            Box::new(BufReader::new(MultiGzDecoder::new(file)))
        } else {
            let file = File::open(path).map_err(|e| {
                io::Error::new(e.kind(), format!("Failed to open '{}': {}", path, e))
            })?;
            Box::new(BufReader::new(file))
        };

        Ok(Self {
            reader,
            buf: String::with_capacity(4096),
        })
    }

    /// Read the next PAF record. Returns `None` at end-of-file or if a line cannot be parsed
    pub fn read(&mut self) -> Option<PafRecord> {
        loop {
            self.buf.clear();
            match self.reader.read_line(&mut self.buf) {
                Ok(0) => return None, // EOF
                Ok(_) => {}
                Err(_) => return None,
            }
            // skip empty lines
            let trimmed = self.buf.trim_end_matches(|c| c == '\n' || c == '\r');
            if trimmed.is_empty() {
                continue;
            }
            if let Some(rec) = paf_parse(trimmed) {
                return Some(rec);
            }
            // if parse failed, skip line and try next
        }
    }
}

impl Iterator for PafReader {
    type Item = PafRecord;

    fn next(&mut self) -> Option<PafRecord> {
        self.read()
    }
}

/// Parse a single PAF line into a [`PafRecord`].
///
/// Returns `None` if the line has fewer than the 10 mandatory fields required
/// (fields 0..=9). If field 11 (mapping quality) is absent, it defaults to 255.
pub fn paf_parse(line: &str) -> Option<PafRecord> {
    let fields: Vec<&str> = line.split('\t').collect();

    if fields.len() < 11 {
        return None;
    }

    let qn = fields[0].to_string();
    let ql = fields[1].parse::<u32>().ok()?;
    let qs = fields[2].parse::<u32>().ok()?;
    let qe = fields[3].parse::<u32>().ok()?;
    let rev = fields[4] == "-";
    let tn = fields[5].to_string();
    let tl = fields[6].parse::<u32>().ok()?;
    let ts = fields[7].parse::<u32>().ok()?;
    let te = fields[8].parse::<u32>().ok()?;
    let ml = fields[9].parse::<u32>().ok()?;
    let bl = fields[10].parse::<u32>().ok()?;

    let mq = if fields.len() > 11 {
        fields[11].parse::<u8>().unwrap_or(255)
    } else {
        255
    };

    // scan optional tags (fields 12+) for cg:Z: and cs:Z:
    let mut cigar = None;
    let mut cs = None;

    if fields.len() > 12 {
        for &field in &fields[12..] {
            if field.starts_with("cg:Z:") {
                cigar = Some(field[5..].to_string());
            } else if field.starts_with("cs:Z:") {
                cs = Some(field[5..].to_string());
            }
        }
    }

    Some(PafRecord{qn, ql, qs, qe, rev, tn, tl, ts, te, ml, bl, mq, cigar, cs})
}

#[cfg(test)]
mod tests {
    use super::*;

    const EXAMPLE_LINE: &str = "cluster_0_11\t1504\t0\t1504\t-\tNZ_CP058220.1\t1542\t31\t1535\t1504\t1504\t0\tNM:i:0\tms:i:3008\tAS:i:3008\tnn:i:0\ttp:A:P\tcm:i:178\ts1:i:1081\ts2:i:1081\tde:f:0\trl:i:672\tcg:Z:1504M\tcs:Z::1504";

    #[test]
    fn test_paf_parse_full() {
        let rec = paf_parse(EXAMPLE_LINE).expect("should parse");
        assert_eq!(rec.qn, "cluster_0_11");
        assert_eq!(rec.ql, 1504);
        assert_eq!(rec.qs, 0);
        assert_eq!(rec.qe, 1504);
        assert!(rec.rev);
        assert_eq!(rec.tn, "NZ_CP058220.1");
        assert_eq!(rec.tl, 1542);
        assert_eq!(rec.ts, 31);
        assert_eq!(rec.te, 1535);
        assert_eq!(rec.ml, 1504);
        assert_eq!(rec.bl, 1504);
        assert_eq!(rec.mq, 0);
        assert_eq!(rec.cigar.as_deref(), Some("1504M"));
        assert_eq!(rec.cs.as_deref(), Some(":1504"));
    }

    #[test]
    fn test_paf_parse_minimal() {
        let line = "q\t100\t0\t100\t+\tt\t200\t10\t110\t90\t100";
        let rec = paf_parse(line).expect("should parse minimal");
        assert_eq!(rec.qn, "q");
        assert!(!rec.rev);
        assert_eq!(rec.mq, 255); // default when field 11 absent
        assert!(rec.cigar.is_none());
        assert!(rec.cs.is_none());
    }

    #[test]
    fn test_paf_parse_too_few_fields() {
        let line = "q\t100\t0\t100\t+\tt\t200\t10\t110";
        assert!(paf_parse(line).is_none());
    }
}
