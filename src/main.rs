//! The algebraic Novikov spectral sequence at the prime 2, with all differentials: see README.md.
mod chain_map;
mod chains;
mod cofibre;
mod coordinates;
mod groups;
mod lift;
mod matrix;
mod modi;
mod mono;
mod names;
mod novikov;
mod state;
mod table;

use std::{fs::File, io::BufWriter, path::Path, process::ExitCode};

const USAGE: &str = "usage: algnov STEM MAX_S R [OUT.csv [STATE [FOLDER [cofibres]]]]
       algnov groups STEM MAX_S R OUT.csv
       algnov chain-map RESOLUTION MAX OUT.csv [DEGREES]

E_2 and all differentials d_r with r <= R of the algebraic Novikov spectral sequence at 2 in the
stems up to STEM and the Adams-Novikov filtrations s <= MAX_S. R is at most 15, or 31 or 63 when
built with the feature bits32 or bits64. STEM + MAX_S is at most 508.
With STATE the run is saved in this file now and then, and continued from it if it exists.
With FOLDER the names of the classes, their products with h_0, h_1, h_2, ... and the differentials
between named classes go to files in this folder; then STATE must be -.
With the word cofibres the same is done for the cofibres of 2, eta and nu, in the folders C2, Ceta and Cnu there.
groups writes the groups Ext over BP_*BP themselves, with 2, eta, nu and sigma, in the stems 1 to STEM. It needs a
large R: 63 and the feature bits64.
chain-map compares the classes with a resolution over the C-motivic Steenrod algebra, stored by cmot,
up to stem + filtration MAX; see README.md. DEGREES is a file with lines STEM,FILTRATION,WEIGHT: only these
degrees are compared then, and only what they need is computed.";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if let [command, file, max, out, some @ ..] = &args[..]
        && some.len() < 2
        && command == "chain-map"
        && let Ok(max) = max.parse::<usize>()
    {
        let wanted = match some.first().map(|f| chain_map::degrees(Path::new(f))).transpose() {
            Ok(wanted) => wanted,
            Err(error) => {
                eprintln!("algnov: {error}");
                return ExitCode::FAILURE;
            }
        };
        let monos = mono::Monomials::new(max / 2);
        let modi = modi::ModI::new(&monos, max / 2 + 1);
        let names = names::Names::new(&monos, &modi);
        return match chain_map::compare(
            &monos,
            &modi,
            &names,
            Path::new(file),
            max,
            Path::new(out),
            wanted.as_ref(),
        ) {
            Ok(()) => ExitCode::SUCCESS,
            Err(error) => {
                eprintln!("algnov: {error}");
                ExitCode::FAILURE
            }
        };
    }
    if let [command, stem, max_s, r, out] = &args[..]
        && command == "groups"
        && let (Ok(stem), Ok(max_s), Ok(r)) = (stem.parse(), max_s.parse(), r.parse())
        && (1..matrix::Int::BITS).contains(&r)
    {
        let write = || -> std::io::Result<()> {
            let mut file = BufWriter::new(File::create(out)?);
            use std::io::Write;
            writeln!(file, "{}", groups::Group::header())?;
            for group in table::groups(stem, max_s, r) {
                writeln!(file, "{}", group.line())?;
            }
            file.flush()
        };
        return match write() {
            Ok(()) => ExitCode::SUCCESS,
            Err(error) => {
                eprintln!("algnov: {error}");
                ExitCode::FAILURE
            }
        };
    }
    let numbers: Vec<usize> = args.iter().take(3).filter_map(|a| a.parse().ok()).collect();
    let (&[stem, max_s, r], 3..=7) = (&numbers[..], args.len()) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    if r == 0 || r >= matrix::Int::BITS as usize || stem + max_s > 508 {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    }
    let cofibres = args.get(6).is_some();
    if args.get(6).is_some_and(|word| word != "cofibres") {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    }
    // Open the output first, so that a wrong path does not cost the computation.
    let out: std::io::Result<Box<dyn std::io::Write>> = match args.get(3) {
        Some(path) => File::create(path).map(|f| Box::new(BufWriter::new(f)) as _),
        None => Ok(Box::new(std::io::stdout())),
    };
    let state = args.get(4).filter(|a| *a != "-").map(Path::new);
    let folder = args.get(5).map(Path::new);
    if state.is_some() && folder.is_some() {
        // A saved state has no names.
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    }
    let done = out.and_then(|mut out| {
        table::write(&table::compute(stem, max_s, r as u32, true, state, folder, cofibres)?, &mut *out)?;
        // The state is of no more use.
        state.filter(|path| path.exists()).map_or(Ok(()), std::fs::remove_file)
    });
    match done {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("algnov: {error}");
            ExitCode::FAILURE
        }
    }
}
