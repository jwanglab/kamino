//! `find`: search for known clones in surveillance specimens.

use std::collections::HashMap;
use std::io::Write;

use crate::align::AlnResult;
use crate::fasta;
use crate::mapper;
use crate::paf;
use crate::seq::Sequences;
use crate::vdj::do_align;

pub struct CloneRegions {
    pub vd_breakpoint: u32,
    pub dj_breakpoint: u32,
}

/// Resolve a preset name for internal read alignment.
pub fn resolve_map_preset(name: &str) -> Option<rammap::Preset> {
    match name {
        "map-ont" => Some(rammap::Preset::MapOnt),
        "map-hifi" => Some(rammap::Preset::MapHifi),
        "sr" => Some(rammap::Preset::Sr),
        "lr-hq" => Some(rammap::Preset::LrHq),
        _ => None,
    }
}

pub fn cmd_find(clones_fasta: &str, ref_fasta: &str, paf_file: Option<&str>, reads: Option<&str>, preset_name: &str) -> i32 {
    let stderr = std::io::stderr();

    let igh = Sequences::from_fasta(ref_fasta, false);
    eprintln!("{} refs found in '{}'", igh.len(), ref_fasta);

    let mut reader = fasta::open(clones_fasta).expect("Cannot open clones FASTA");
    let mut refmap: HashMap<String, usize> = HashMap::new();
    let mut clones: Vec<CloneRegions> = Vec::new();

    while let Ok(Some(rec)) = reader.read_next() {
        let name = rec.name().to_string();
        if refmap.contains_key(&name) {
            eprintln!("ERROR: reference sequence '{}' exists more than once", name);
            return 1;
        }
        let idx = clones.len();
        refmap.insert(name, idx);

        let seq = rec.sequence();
        let sl = seq.len();

        // Find best V, D, J
        let mut best_v = -1i32;
        let mut best_v_aln = AlnResult::default();
        let mut best_d = -1i32;
        let mut best_d_aln = AlnResult::default();
        let mut best_j = -1i32;
        let mut best_j_aln = AlnResult::default();

        for j in 0..igh.len() {
            let aln = do_align(seq, sl, &igh.seqs[j], igh.lengths[j], 2, -4, 4, 1);
            if igh.names[j].len() > 3 {
                match igh.names[j].as_bytes()[3] {
                    b'V' => if best_v == -1 || aln.score > best_v_aln.score { best_v = j as i32; best_v_aln = aln; }
                    b'D' => if best_d == -1 || aln.score > best_d_aln.score { best_d = j as i32; best_d_aln = aln; }
                    b'J' => if best_j == -1 || aln.score > best_j_aln.score { best_j = j as i32; best_j_aln = aln; }
                    _ => {}
                }
            }
        }

        clones.push(CloneRegions {
            vd_breakpoint: (best_v_aln.qe + 1) as u32,
            dj_breakpoint: best_j_aln.qb as u32,
        });
    }
    eprintln!("{} clones", clones.len());

    // matches[clone_idx][accuracy_bin(0-10)][region(0=all,1=D,2=J)]
    let n_clones = clones.len();
    let mut matches: Vec<Vec<[u32; 3]>> = vec![vec![[0u32; 3]; 11]; n_clones];

    let mut last_qn = String::new();
    let mut last_ml: u32 = 0;

    // Alignment evidence comes from either an external PAF or an internal
    // alignment of the reads against the clone sequences. Both funnel into the
    // same `process_paf_record` identity binning.
    match (paf_file, reads) {
        (Some(path), None) => {
            let mut paf_reader = paf::PafReader::open(path).expect("Cannot open PAF file");
            let mut lines: u32 = 0;
            // Check first record for CS tag
            if let Some(first) = paf_reader.read() {
                if first.cs.is_none() {
                    eprintln!("ERROR: no CS flag found, please run minimap2 with '--cs' and try again");
                    return 1;
                }
                process_paf_record(&first, &refmap, &clones, &mut matches, &mut last_qn, &mut last_ml);
                lines += 1;
            }
            for rec in paf_reader {
                lines += 1;
                if lines % 10000 == 0 { eprint!("."); }
                process_paf_record(&rec, &refmap, &clones, &mut matches, &mut last_qn, &mut last_ml);
            }
            eprintln!();
        }
        (None, Some(reads_path)) => {
            let preset = match resolve_map_preset(preset_name) {
                Some(p) => p,
                None => {
                    eprintln!("ERROR: unknown preset '{}' (map-ont, map-hifi, sr, lr-hq)", preset_name);
                    return 1;
                }
            };
            // Index the clone sequences and align reads against them in-process.
            let mut clone_seqs: Vec<(String, Vec<u8>)> = Vec::new();
            let mut cr = match fasta::open(clones_fasta) {
                Ok(r) => r,
                Err(e) => { eprintln!("ERROR: cannot reopen '{}': {}", clones_fasta, e); return 1; }
            };
            while let Ok(Some(rec)) = cr.read_next() {
                clone_seqs.push((rec.name().to_string(), rec.sequence().to_vec()));
            }
            eprintln!("indexing {} clone sequences (preset {})", clone_seqs.len(), preset_name);
            let aligner = rammap::Aligner::from_seqs(clone_seqs, preset);
            let opts = mapper::map_opts_with_cs();

            let mut reader = match fasta::open(reads_path) {
                Ok(r) => r,
                Err(e) => { eprintln!("ERROR: cannot open '{}': {}", reads_path, e); return 1; }
            };
            let mut n: u32 = 0;
            while let Ok(Some(rec)) = reader.read_next() {
                n += 1;
                if n % 10000 == 0 { eprint!("."); }
                let name = rec.name().to_string();
                let seq = rec.sequence();
                let result = aligner.map_seq_with(&name, seq, opts);
                // process_paf_record keeps the first record per query and drops any
                // later one with fewer matches, so feeding best-first yields the
                // single best alignment per read — the same selection an
                // alignment-ordered PAF gives.
                let mut ms: Vec<&rammap::Mapping> = result.mappings.iter().collect();
                ms.sort_by(|a, b| b.matches.cmp(&a.matches));
                for m in ms {
                    let pr = mapper::mapping_to_paf(m, &name, seq.len());
                    process_paf_record(&pr, &refmap, &clones, &mut matches, &mut last_qn, &mut last_ml);
                }
            }
            eprintln!("\n{} reads aligned against {} clones", n, clones.len());
        }
        (Some(_), Some(_)) => {
            eprintln!("ERROR: pass either -a <paf> or --reads <reads>, not both");
            return 1;
        }
        (None, None) => {
            eprintln!("ERROR: find requires -a <paf> or --reads <reads>");
            return 1;
        }
    }

    // Output results
    for (name, &ref_idx) in &refmap {
        let sum: u32 = matches[ref_idx].iter().map(|m| m[0]).sum();
        if sum > 0 {
            println!("{}", name);
            println!("   %  reads  cumulative");
            for i in 0..11 {
                let cumulative: u32 = matches[ref_idx][i..].iter().map(|m| m[0]).sum();
                println!("  {}: {} {}", i + 90, matches[ref_idx][i][0], cumulative);
            }
        }
    }
    {
        let mut err = stderr.lock();
        let _ = writeln!(err);
    }
    0
}

pub fn process_paf_record(
    r: &paf::PafRecord,
    refmap: &HashMap<String, usize>,
    clones: &[CloneRegions],
    matches: &mut [Vec<[u32; 3]>],
    last_qn: &mut String,
    last_ml: &mut u32,
) {
    if *last_qn != r.qn {
        *last_ml = 0;
    }

    if r.ml < *last_ml {
        return;
    }

    *last_qn = r.qn.clone();
    *last_ml = r.ml;

    let ref_idx = match refmap.get(&r.tn) {
        Some(&idx) => idx,
        None => return,
    };
    let cr = &clones[ref_idx];

    if ((r.te - r.ts) as f32 / r.tl as f32) < 0.9 {
        return;
    }

    let cs = match &r.cs {
        Some(s) => s.as_bytes(),
        None => return,
    };

    let mut v_matches: u32 = 0;
    let mut v_errors: u32 = 0;
    let mut d_matches: u32 = 0;
    let mut d_errors: u32 = 0;
    let mut j_matches: u32 = 0;
    let mut j_errors: u32 = 0;

    let mut t = r.ts;
    let mut c_idx: usize = 0;
    let al_st = r.ts;
    let al_en = r.te;
    let mut curr_op: u8 = 0;
    let mut ins_start: usize = 0;

    while c_idx < cs.len() {
        // Handle insertion end
        if curr_op == b'+' && (cs[c_idx] == b'*' || cs[c_idx] == b':' || cs[c_idx] == b'+' || cs[c_idx] == b'-') {
            if t >= al_st && t < al_en {
                let ins_len = (c_idx - ins_start) as u32;
                if t < cr.vd_breakpoint { v_errors += ins_len; }
                else if t < cr.dj_breakpoint { d_errors += ins_len; }
                else { j_errors += ins_len; }
            }
            curr_op = 0;
        }

        if cs[c_idx] == b'*' {
            c_idx += 2; // skip the two bases
            if t >= al_st && t < al_en {
                if t < cr.vd_breakpoint { v_errors += 1; }
                else if t < cr.dj_breakpoint { d_errors += 1; }
                else { j_errors += 1; }
            }
            curr_op = b'*';
            t += 1;
        } else if cs[c_idx] == b':' {
            c_idx += 1;
            // Parse number
            let num_start = c_idx;
            while c_idx < cs.len() && cs[c_idx].is_ascii_digit() {
                c_idx += 1;
            }
            let val: u32 = std::str::from_utf8(&cs[num_start..c_idx]).unwrap_or("0").parse().unwrap_or(0);
            if t >= al_st && t < al_en {
                for pos in t..t + val {
                    if pos < cr.vd_breakpoint { v_matches += 1; }
                    else if pos < cr.dj_breakpoint { d_matches += 1; }
                    else { j_matches += 1; }
                }
            }
            curr_op = b':';
            t += val;
            continue; // already advanced c_idx
        } else if cs[c_idx] == b'-' {
            curr_op = b'-';
        } else if cs[c_idx] == b'+' {
            curr_op = b'+';
            ins_start = c_idx + 1;
        } else if curr_op == b'-' {
            if t >= al_st && t < al_en {
                if t < cr.vd_breakpoint { v_errors += 1; }
                else if t < cr.dj_breakpoint { d_errors += 1; }
                else { j_errors += 1; }
            }
            t += 1;
        }
        c_idx += 1;
    }

    // Check quality thresholds and bin
    if v_matches > 0 && d_matches > 0 && j_matches > 0 {
        let v_acc = v_matches * 100 / (v_matches + v_errors);
        let d_acc = d_matches * 100 / (d_matches + d_errors);
        let j_acc = j_matches * 100 / (j_matches + j_errors);
        if v_acc >= 90 && d_acc >= 90 && j_acc >= 90 {
            let min_acc = v_acc.min(d_acc).min(j_acc);
            if min_acc >= 90 && (min_acc - 90) < 11 {
                matches[ref_idx][(min_acc - 90) as usize][0] += 1;
            }
        }
    }
    if d_matches > 0 {
        let d_acc = d_matches * 100 / (d_matches + d_errors);
        if d_acc >= 90 && (d_acc - 90) < 11 {
            matches[ref_idx][(d_acc - 90) as usize][1] += 1;
        }
    }
    if j_matches > 0 {
        let j_acc = j_matches * 100 / (j_matches + j_errors);
        if j_acc >= 90 && (j_acc - 90) < 11 {
            matches[ref_idx][(j_acc - 90) as usize][2] += 1;
        }
    }
}
