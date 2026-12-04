//! simreads: a byte-exact Rust reimplementation of Rsubread's simReads() and scanFasta().
//! Original work by Wei Shi, Yang Liao and Gordon K. Smyth (Rsubread, GPL >= 3). See CREDITS.md.

use simreads::{fasta, sim};

use anyhow::Result;
use clap::{Parser, Subcommand};
use std::io::Write;
use std::path::PathBuf;

const CITATION: &str = "simreads reimplements Rsubread's simReads()/scanFasta(). Please cite the original:\n  \
Liao Y, Smyth GK and Shi W (2019). The R package Rsubread is easier, faster, cheaper and better for\n  \
alignment and quantification of RNA sequencing reads. Nucleic Acids Research 47(8), e47. doi:10.1093/nar/gkz114\n\
Validated against Rsubread 2.28.0 / R 4.6.2 (x86_64 Linux). See CREDITS.md and docs/VALIDATION.md.";

#[derive(Parser)]
#[command(name = "simreads", version, about = "Byte-exact Rust reimplementation of Rsubread::simReads() and scanFasta()", after_help = CITATION)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Summarise a (gzipped) transcript FASTA, like Rsubread::scanFasta().
    /// Writes the summary table (TranscriptID, Length, MD5, Unique, Occurrence, Duplicated) as TSV.
    Scan {
        /// Transcript FASTA file (plain or gzipped).
        #[arg(value_parser = any_path())]
        transcript_file: PathBuf,
        /// Truncate transcript names at the first '|' or space (simplify.transcript.names).
        #[arg(long)]
        simplify_transcript_names: bool,
        /// Suppress the warning about duplicate sequences.
        #[arg(long)]
        quiet: bool,
        /// Output file (default: standard output).
        #[arg(short, long)]
        output: Option<PathBuf>,
    },
    /// Simulate RNA-seq reads, like `set.seed(SEED); Rsubread::simReads(...)`.
    /// Output: <PREFIX>_R1.fastq.gz (and <PREFIX>_R2.fastq.gz); the per-transcript
    /// table (TranscriptID, Length, NReads) is written to standard output.
    Sim(SimArgs),
    /// Print how to cite the original work.
    Cite,
}

#[derive(clap::Args)]
struct SimArgs {
    /// Transcript FASTA file (plain or gzipped) [transcript.file]
    #[arg(long, value_parser = any_path())]
    transcript_file: PathBuf,
    /// TSV of `TranscriptID<TAB>level` covering every transcript (NA = 0) [expression.levels]
    #[arg(long, value_parser = any_path())]
    expression_levels: PathBuf,
    /// Output prefix [output.prefix]
    #[arg(long, value_parser = any_path())]
    output_prefix: PathBuf,
    /// R's `set.seed()` value; reads equal `set.seed(SEED); simReads(...)` in R. Read as
    /// `as.integer()` reads text (so 1.9 is 1); NA (e.g. -2147483648) is refused, as by `set.seed()`
    #[arg(long, allow_hyphen_values = true, value_parser = r_seed)]
    seed: i32,
    /// Number of reads/fragments [library.size]
    #[arg(long, default_value_t = 1e5, allow_hyphen_values = true, value_parser = r_number)]
    library_size: f64,
    /// Read length [read.length]
    #[arg(long, default_value_t = 75.0, allow_hyphen_values = true, value_parser = r_number)]
    read_length: f64,
    /// Put transcript name and position(s) in read names [truth.in.read.names]
    #[arg(long)]
    truth_in_read_names: bool,
    /// Do not simulate sequencing errors [simulate.sequencing.error = FALSE]
    #[arg(long)]
    no_sequencing_error: bool,
    /// Reference quality strings, one per line, of length read.length [quality.reference]
    #[arg(long, value_parser = any_path())]
    quality_reference: Option<PathBuf>,
    /// Generate paired-end reads [paired.end]
    #[arg(long)]
    paired_end: bool,
    /// [fragment.length.min]
    #[arg(long, default_value = "75", allow_hyphen_values = true, value_parser = r_number)]
    fragment_length_min: f64,
    /// [fragment.length.max]
    #[arg(long, default_value = "500", allow_hyphen_values = true, value_parser = r_number)]
    fragment_length_max: f64,
    /// [fragment.length.mean]
    #[arg(long, default_value_t = 180.0, allow_hyphen_values = true, value_parser = r_number)]
    fragment_length_mean: f64,
    /// [fragment.length.sd]
    #[arg(long, default_value_t = 40.0, allow_hyphen_values = true, value_parser = r_number)]
    fragment_length_sd: f64,
    /// Truncate transcript names at the first '|' or space [simplify.transcript.names]
    #[arg(long)]
    simplify_transcript_names: bool,
    /// 0 = unstranded, 1 = R1 from 5' end (forward), 2 = R1 from 3' end (reverse) [strandSpecific]
    #[arg(long, default_value = "0", allow_hyphen_values = true, value_parser = r_number)]
    strand_specific: f64,
    /// Not supported: Rsubread's legacy fragment model. Fails with an error.
    #[arg(long, hide = true)]
    legacy: bool,
    /// Worker threads that format and compress the reads (the random-number generator runs on its own thread)
    #[arg(long, default_value_t = 6)]
    threads: usize,
    /// Write uncompressed <PREFIX>_R1.fastq instead of .fastq.gz
    #[arg(long)]
    no_compress: bool,
    /// gzip compression level (1 = fastest .. 9 = smallest). The default, libdeflate level 5,
    /// gives files about the size of Rsubread's (zlib level 6). The decompressed FASTQ is
    /// identical at every level.
    #[arg(long, default_value_t = 5, value_parser = clap::value_parser!(u32).range(1..=9))]
    compression_level: u32,
}

/// Parses a numeric argument the way R reads the same text as a number (`as.numeric()`, or
/// a literal in R code): R 4.6.2's `R_strtod`, which is not correctly rounded. Rust's own
/// parser gives a different double for about 1 in 8,000 decimals with many digits (e.g.
/// 589.62660889), and so could give other fragment lengths than the same call in R.
fn r_number(s: &str) -> std::result::Result<f64, String> {
    let (v, end) = simreads::rmath::strtod::r_strtod(s.as_bytes(), false);
    // String2Real(): what follows must be blank (isBlankString(): in a UTF-8 locale, also
    // Unicode white space such as U+3000)
    let rest = &s.as_bytes()[end..];
    if end == 0 || simreads::rmath::mbcs::is_blank_string(rest) != Ok(true) {
        return Err(format!("'{s}' is not a number (R's as.numeric() gives NA)"));
    }
    Ok(v)
}

/// A path as given, even empty (R passes "" on: `normalizePath("")` then stops R, and an
/// empty `output.prefix` writes `_R1.fastq.gz`); clap's own path parser refuses "".
fn any_path() -> impl clap::builder::TypedValueParser<Value = PathBuf> {
    use clap::builder::TypedValueParser;
    clap::builder::OsStringValueParser::new().map(PathBuf::from)
}

/// The seed as the reference reads it, `set.seed(as.integer(text))`: R's `String2Integer()`
/// (`R_strtod`, blank after it, NA outside the int range, then truncation), and
/// `set.seed()` stops on NA.
fn r_seed(s: &str) -> std::result::Result<i32, String> {
    let (x, end) = simreads::rmath::strtod::r_strtod(s.as_bytes(), false);
    let blank = simreads::rmath::mbcs::is_blank_string(&s.as_bytes()[end..]) == Ok(true);
    if end == 0 || !blank || !(x > -2147483648.0 && x < 2147483648.0) {
        return Err(format!(
            "supplied seed is not a valid integer ('{s}' is NA after as.integer())"
        ));
    }
    Ok(x.trunc() as i32)
}

fn main() {
    if let Err(e) = run() {
        // R's messages can hold bytes that are not UTF-8: write them as they are
        let raw = if let Some(m) = e.downcast_ref::<sim::NameNotDecodable>() {
            Some(m.message())
        } else {
            e.downcast_ref::<sim::RawMessage>().map(|m| m.0.clone())
        };
        match raw {
            Some(m) => {
                let mut err = std::io::stderr().lock();
                let _ = err.write_all(&m).and_then(|_| err.write_all(b"\n"));
            }
            None => eprintln!("{e:#}"),
        }
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Scan {
            transcript_file,
            simplify_transcript_names,
            quiet,
            output,
        } => {
            // scanFasta() normalizes the path first (.check_and_NormPath(mustWork = TRUE))
            let transcript_file = sim::check_and_norm_path(&transcript_file, true, "transcript.file")?;
            let rows = match fasta::scan_fasta(&transcript_file, simplify_transcript_names) {
                Ok(rows) => rows,
                Err(e) => {
                    // upstream prints the duplicate warning after the line-width error
                    if let Some(lw) = e.downcast_ref::<fasta::LineWidthError>()
                        && lw.duplicates > 0
                        && !quiet
                    {
                        eprintln!("{e:#}");
                        eprintln!(
                            "Warning: {} duplicate sequences were found in the input. Please check the summary table.",
                            lw.duplicates
                        );
                        std::process::exit(1);
                    }
                    return Err(e);
                }
            };
            let mut buf = Vec::new();
            let total_rep = fasta::write_summary(&rows, &mut buf)?;
            match output {
                Some(p) => std::fs::write(&p, &buf)?,
                None => std::io::stdout().lock().write_all(&buf)?,
            }
            if total_rep > 0 && !quiet {
                eprintln!(
                    "Warning: {total_rep} duplicate sequences were found in the input. Please check the summary table."
                );
            }
            // The process ends here: let the OS reclaim the rows instead of freeing each one.
            std::mem::forget((rows, buf));
        }
        Cmd::Sim(a) => run_sim(a)?,
        Cmd::Cite => println!("{CITATION}"),
    }
    Ok(())
}

fn run_sim(a: SimArgs) -> Result<()> {
    if a.legacy {
        anyhow::bail!(
            "legacy = TRUE (the pre-2026 fragment model) is not implemented by simreads. Use Rsubread::simReads(legacy = TRUE)."
        );
    }
    let cfg = sim::SimConfig {
        transcript_file: a.transcript_file,
        expression_file: a.expression_levels,
        output_prefix: a.output_prefix,
        library_size: a.library_size,
        read_length: a.read_length,
        truth_in_read_names: a.truth_in_read_names,
        simulate_sequencing_error: !a.no_sequencing_error,
        quality_reference: a.quality_reference,
        paired_end: a.paired_end,
        fragment_length_min: a.fragment_length_min,
        fragment_length_max: a.fragment_length_max,
        fragment_length_mean: a.fragment_length_mean,
        fragment_length_sd: a.fragment_length_sd,
        simplify_transcript_names: a.simplify_transcript_names,
        strand_specific: a.strand_specific,
        seed: a.seed,
        threads: a.threads.max(1),
        compress: !a.no_compress,
    };
    let prepared = sim::prepare(&cfg)?;
    let prefix = prepared.output_prefix.clone();
    let res = prepared.write(&simreads::output::OutputConfig {
        prefix: &prefix,
        paired: cfg.paired_end,
        compress: cfg.compress,
        threads: cfg.threads,
        level: a.compression_level,
    })?;
    let stdout = std::io::stdout();
    let mut w = std::io::BufWriter::new(stdout.lock());
    w.write_all(b"TranscriptID\tLength\tNReads\n")?;
    let mut ib = itoa::Buffer::new();
    for ((n, l), c) in res.names.iter().zip(&res.lengths).zip(&res.n_reads) {
        w.write_all(n)?;
        w.write_all(b"\t")?;
        w.write_all(ib.format(*l).as_bytes())?;
        w.write_all(b"\t")?;
        w.write_all(ib.format(*c).as_bytes())?;
        w.write_all(b"\n")?;
    }
    w.flush()?;
    // The process ends here: let the OS reclaim the names instead of freeing each one.
    std::mem::forget(res);
    Ok(())
}
