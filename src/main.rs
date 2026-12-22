//! The algebraic Novikov spectral sequence at the prime 2, with all differentials: see README.md.
mod chains;
mod lift;
mod matrix;
mod modi;
mod mono;
mod novikov;
mod table;

use std::{fs::File, io::BufWriter, process::ExitCode};

const USAGE: &str = "usage: algnov STEM MAX_S R [OUT.csv]

E_2 and all differentials d_r with r <= R of the algebraic Novikov spectral sequence at 2 in the
stems up to STEM and the Adams-Novikov filtrations s <= MAX_S. R is at most 15, or 31 or 63 when
built with the feature bits32 or bits64. STEM + MAX_S is at most 508.";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let numbers: Vec<usize> = args.iter().take(3).filter_map(|a| a.parse().ok()).collect();
    let (&[stem, max_s, r], 3..=4) = (&numbers[..], args.len()) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    if r == 0 || r >= matrix::Int::BITS as usize || stem + max_s > 508 {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    }
    // Open the output first, so that a wrong path does not cost the computation.
    let out: std::io::Result<Box<dyn std::io::Write>> = match args.get(3) {
        Some(path) => File::create(path).map(|f| Box::new(BufWriter::new(f)) as _),
        None => Ok(Box::new(std::io::stdout())),
    };
    let done = out.and_then(|mut out| table::write(&table::compute(stem, max_s, r as u32, true), &mut *out));
    match done {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("algnov: {error}");
            ExitCode::FAILURE
        }
    }
}
