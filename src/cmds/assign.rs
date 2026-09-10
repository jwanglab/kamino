//! `assign`: type existing clone or read sequences against the IGH reference.

use crate::fasta;
use crate::seq::Sequences;
use crate::vdj::assign_vdj;

pub fn cmd_assign(read_fasta: &str, ref_fasta: &str) -> i32 {
    let igh = Sequences::from_fasta(ref_fasta, false);
    eprintln!("{} refs found in '{}'", igh.len(), ref_fasta);

    let mut reader = fasta::open(read_fasta).expect("Cannot open reads file");
    while let Ok(Some(rec)) = reader.read_next() {
        eprintln!("----------{} ----------", rec.name());
        assign_vdj(rec.sequence(), rec.sequence().len(), &igh);
    }
    0
}
