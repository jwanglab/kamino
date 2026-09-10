//! Sequence utilities: reverse complement, base encoding, and batch
//! FASTA/FASTQ loading.

/// Complement table indexed by ASCII byte value.
/// Entries for A/a, C/c, G/g, T/t map to their complement; everything
/// else maps to `N`.
const COMP_TABLE: [u8; 256] = {
    let mut table = [b'N'; 256];
    table[b'A' as usize] = b'T';
    table[b'T' as usize] = b'A';
    table[b'C' as usize] = b'G';
    table[b'G' as usize] = b'C';
    table[b'a' as usize] = b't';
    table[b't' as usize] = b'a';
    table[b'c' as usize] = b'g';
    table[b'g' as usize] = b'c';
    table
};

/// Reverse-complement a DNA sequence (ASCII bytes).
///
/// Handles upper and lower case A, C, G, T. All other characters are
/// mapped to `N`.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    let n = seq.len();
    let mut rc = Vec::with_capacity(n);
    for i in (0..n).rev() {
        rc.push(COMP_TABLE[seq[i] as usize]);
    }
    rc
}

/// Encode a single nucleotide base to a 0-4 integer.
///
/// A/a -> 0, C/c -> 1, G/g -> 2, T/t -> 3, anything else -> 4.
#[inline]
pub fn encode_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// A collection of sequences loaded from a FASTA or FASTQ file.
#[derive(Debug, Clone)]
pub struct Sequences {
    /// Forward-strand sequences (ASCII bytes).
    pub seqs: Vec<Vec<u8>>,
    /// Reverse-complement sequences. Empty `Vec` entries if `compute_rc`
    /// was false when loading.
    pub rc_seqs: Vec<Vec<u8>>,
    /// Sequence names (the identifier before the first whitespace).
    pub names: Vec<String>,
    /// Lengths of the forward sequences.
    pub lengths: Vec<usize>,
}

impl Sequences {
    /// Load all sequences from a FASTA or FASTQ file.
    ///
    /// Uses [`crate::fasta::open`] internally, so gzip-compressed files and
    /// reading from stdin (`"-"`) are supported.
    ///
    /// When `compute_rc` is `true`, the reverse complement of every sequence
    /// is pre-computed and stored in [`Sequences::rc_seqs`].
    pub fn from_fasta(path: &str, compute_rc: bool) -> Self {
        let mut reader = crate::fasta::open(path)
            .unwrap_or_else(|e| panic!("Failed to open '{}': {}", path, e));

        let mut seqs: Vec<Vec<u8>> = Vec::new();
        let mut rc_seqs: Vec<Vec<u8>> = Vec::new();
        let mut names: Vec<String> = Vec::new();
        let mut lengths: Vec<usize> = Vec::new();

        reader
            .for_each_record(|rec| {
                let owned = rec.to_owned();
                let seq = owned.sequence().to_vec();
                lengths.push(seq.len());
                if compute_rc {
                    rc_seqs.push(reverse_complement(&seq));
                } else {
                    rc_seqs.push(Vec::new());
                }
                names.push(owned.name().to_string());
                seqs.push(seq);
            })
            .unwrap_or_else(|e| panic!("Error reading '{}': {}", path, e));

        Self {
            seqs,
            rc_seqs,
            names,
            lengths,
        }
    }

    /// The number of sequences in this collection.
    #[inline]
    pub fn len(&self) -> usize {
        self.seqs.len()
    }

    /// Returns `true` if the collection contains no sequences.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.seqs.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_reverse_complement_upper() {
        let seq = b"ACGTACGT";
        let rc = reverse_complement(seq);
        assert_eq!(rc, b"ACGTACGT");
    }

    #[test]
    fn test_reverse_complement_lower() {
        let seq = b"acgt";
        let rc = reverse_complement(seq);
        assert_eq!(rc, b"acgt");
    }

    #[test]
    fn test_reverse_complement_mixed() {
        let seq = b"ATCGatcg";
        let rc = reverse_complement(seq);
        assert_eq!(rc, b"cgatCGAT");
    }

    #[test]
    fn test_reverse_complement_unknown_bases() {
        let seq = b"ANXT";
        let rc = reverse_complement(seq);
        // T -> A, X -> N, N -> N, A -> T
        assert_eq!(rc, b"ANNT");
    }

    #[test]
    fn test_reverse_complement_empty() {
        let rc = reverse_complement(b"");
        assert!(rc.is_empty());
    }

    #[test]
    fn test_encode_base() {
        assert_eq!(encode_base(b'A'), 0);
        assert_eq!(encode_base(b'a'), 0);
        assert_eq!(encode_base(b'C'), 1);
        assert_eq!(encode_base(b'c'), 1);
        assert_eq!(encode_base(b'G'), 2);
        assert_eq!(encode_base(b'g'), 2);
        assert_eq!(encode_base(b'T'), 3);
        assert_eq!(encode_base(b't'), 3);
        assert_eq!(encode_base(b'N'), 4);
        assert_eq!(encode_base(b'X'), 4);
    }
}
