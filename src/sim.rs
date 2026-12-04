//! `simreads sim`: the equivalent of `set.seed(seed); Rsubread::simReads(...)`.
//! Argument checks and their messages follow R/simReads.R:133-180.

use crate::fasta::{Md5Job, Transcripts, classes_all, load_fasta};
use crate::fragments::Fragments;
use crate::fragments::{FragParams, sim_fragments};
use crate::output::{OutputConfig, write_fastq};
use crate::reads::{
    Batch, MAX_SIMULATION_READ_LEN, MyRand, QualitySource, ReadParams, count_replicate_expressed, format_batch,
    load_quality_strings, produce_batches,
};
use crate::rmath::rng::RRng;
use crate::rmath::strtod::r_numeric_field;
use crate::rmath::typecvt::{RType, type_convert};
use anyhow::{Context, Result, bail};
use std::path::{Path, PathBuf};

pub static QUAL_75: &[u8] = include_bytes!("../assets/qualf/ref-quality-strings-20k-75bp-ERR1_59-SRR3649332.txt");
pub static QUAL_100: &[u8] = include_bytes!("../assets/qualf/ref-quality-strings-20k-100bp-ERR2_70-SRR3045231.txt");

pub struct SimConfig {
    pub transcript_file: PathBuf,
    pub expression_file: PathBuf,
    pub output_prefix: PathBuf,
    pub library_size: f64,
    pub read_length: f64,
    pub truth_in_read_names: bool,
    pub simulate_sequencing_error: bool,
    pub quality_reference: Option<PathBuf>,
    pub paired_end: bool,
    pub fragment_length_min: f64,
    pub fragment_length_max: f64,
    pub fragment_length_mean: f64,
    pub fragment_length_sd: f64,
    pub simplify_transcript_names: bool,
    pub strand_specific: f64,
    pub seed: i32,
    pub threads: usize,
    pub compress: bool,
}

pub struct SimResult {
    pub names: Vec<Vec<u8>>,
    pub lengths: Vec<usize>,
    pub n_reads: Vec<i32>,
}

/// `as.integer(x + 0.5)` as simReads applies it to non-integer `library.size`/`read.length`.
/// It equals `x` for integral `x`, so it is applied unconditionally.
fn r_round_int(x: f64, what: &str) -> Result<i32> {
    if !x.is_finite() {
        bail!("invalid {what}: {x}");
    }
    let v = x + 0.5;
    if v >= 2147483648.0 || v <= -2147483649.0 {
        bail!("invalid {what}: {x} (NA in R)");
    }
    Ok(v.trunc() as i32)
}

/// Reads the expression TSV: `TranscriptID<TAB>level`.
///
/// The values are what `read.delim(file, header = FALSE, colClasses =
/// c("character", "numeric"), quote = "", na.strings = c("NA", "NaN", ""),
/// comment.char = "")` gives in R (see [`r_numeric_field`]), with NA and NaN
/// then set to 0 as `simReads()` does. A UTF-8 byte-order mark is removed, as R does
/// in a UTF-8 locale, and CRLF line ends are accepted. One extension: the first
/// line is taken as a header if its value field is neither a number nor NA.
pub fn read_expression(path: &Path, tx: &Transcripts) -> Result<Vec<f64>> {
    match_expression(parse_expression(path)?, tx)
}

/// The expression file, parsed but not yet matched to the transcripts: see [`read_expression`].
pub struct ParsedExpression {
    text: Vec<u8>,
    lines: Vec<ParsedLine>,
}

enum ParsedLine {
    /// A data line: its 0-based number, the byte range of its ID in `text`, and its level.
    Entry {
        lineno: usize,
        id: std::ops::Range<usize>,
        value: f64,
    },
    /// The first line that cannot be parsed. Reported only if matching the lines before
    /// it finds no error, so errors come in the same order as from a single pass.
    Error(anyhow::Error),
}

/// The part of [`read_expression`] that needs no FASTA: reading the file and converting
/// the values. It can run while the FASTA loads.
pub fn parse_expression(path: &Path) -> Result<ParsedExpression> {
    let text = std::fs::read(path).with_context(|| format!("cannot read expression file '{}'", path.display()))?;
    let bom = if text.starts_with(b"\xef\xbb\xbf") { 3 } else { 0 };
    let mut lines = Vec::new();
    let mut at = bom;
    for (lineno, raw) in text[bom..].split(|&b| b == b'\n').enumerate() {
        let raw_start = at;
        at += raw.len() + 1;
        let line = raw.strip_suffix(b"\r").unwrap_or(raw);
        if line.is_empty() {
            continue;
        }
        let fail = |e: anyhow::Error| ParsedLine::Error(e);
        if line.contains(&b'\r') {
            lines.push(fail(anyhow::anyhow!(
                "expression file line {}: carriage return inside a line; not supported",
                lineno + 1
            )));
            break;
        }
        let mut parts = line.splitn(3, |&b| b == b'\t');
        let id = parts.next().unwrap();
        let Some(val) = parts.next() else {
            lines.push(fail(anyhow::anyhow!(
                "expression file line {}: expected 'TranscriptID<TAB>level'",
                lineno + 1
            )));
            break;
        };
        if parts.next().is_some() {
            lines.push(fail(anyhow::anyhow!(
                "expression file line {}: more than two columns",
                lineno + 1
            )));
            break;
        }
        let Some(v) = r_numeric_field(val) else {
            if lineno == 0 {
                continue; // header
            }
            lines.push(fail(anyhow::anyhow!(
                "expression file line {}: '{}' is not a number (scan() expected 'a real')",
                lineno + 1,
                String::from_utf8_lossy(val)
            )));
            break;
        };
        let value = match v {
            Some(x) if !x.is_nan() => x,
            _ => 0.0, // expression.levels[is.na(expression.levels)] <- 0
        };
        lines.push(ParsedLine::Entry {
            lineno,
            id: raw_start..raw_start + id.len(),
            value,
        });
    }
    Ok(ParsedExpression { text, lines })
}

/// The part of [`read_expression`] that matches the parsed lines to the transcripts.
pub fn match_expression(parsed: ParsedExpression, tx: &Transcripts) -> Result<Vec<f64>> {
    let index = &tx.index;
    let mut expr: Vec<Option<f64>> = vec![None; tx.names.len()];
    for line in parsed.lines {
        let (lineno, id, v) = match line {
            ParsedLine::Entry { lineno, id, value } => (lineno, &parsed.text[id], value),
            ParsedLine::Error(e) => return Err(e),
        };
        let Some(&i) = index.get(id) else {
            bail!(
                "expression file line {}: transcript '{}' is not in the FASTA file",
                lineno + 1,
                String::from_utf8_lossy(id)
            );
        };
        if expr[i].is_some() {
            bail!(
                "expression file: transcript '{}' is listed more than once",
                String::from_utf8_lossy(id)
            );
        }
        expr[i] = Some(v);
    }
    let missing: Vec<String> = tx
        .names
        .iter()
        .zip(&expr)
        .filter(|(_, e)| e.is_none())
        .take(5)
        .map(|(n, _)| String::from_utf8_lossy(n).into_owned())
        .collect();
    if !missing.is_empty() {
        let n_missing = expr.iter().filter(|e| e.is_none()).count();
        bail!(
            "Number of expression levels does not match the number of transcripts in the input fasta file: \
             {n_missing} transcript(s) have no expression level (e.g. {}). Give every transcript a level (0 or NA for none).",
            missing.join(", ")
        );
    }
    Ok(expr.into_iter().map(|e| e.unwrap()).collect())
}

/// R's `read.delim()` of the `.faSummary` table (inside `scanFasta`) would
/// mangle or coerce some transcript names before they reach the C code, which
/// then behaves undefinedly. Such inputs are rejected. Where R stops instead (bytes that
/// are not UTF-8 in a name `type.convert()` decodes), this fails with R's message.
/// Names R reads as NA (`NA`) or that are not UTF-8 but never decoded reach the C code
/// as the same bytes, so they are accepted.
pub fn check_names_survive_read_delim(names: &[Vec<u8>]) -> Result<()> {
    for n in names {
        if n.iter().any(|&c| matches!(c, b'"' | b'\t' | b'\r' | b'\n')) {
            bail!(
                "transcript name {:?} contains a quote, tab, carriage return or line break. Rsubread's scanFasta() \
                 mangles such names (read.delim), after which simReads() behaves undefinedly; not supported. \
                 (CRLF line endings, or a header line '>' followed by another header, cause this.)",
                String::from_utf8_lossy(n)
            );
        }
    }
    let refs: Vec<&[u8]> = names.iter().map(|n| n.as_slice()).collect();
    let ty = type_convert(&refs)
        .map_err(|e| anyhow::anyhow!("{e} (R's type.convert() of the transcript names, in scanFasta())"))?;
    if ty != RType::Character {
        bail!(
            "R's read.delim() would read these transcript names as {ty:?}, not as text (type.convert), \
             and Rsubread's simReads() would then pass them to C as strings, which is undefined behaviour; \
             not supported. Rename the transcripts (for example with a letter prefix)."
        );
    }
    Ok(())
}

/// Everything computed before any output is written.
pub struct Prepared {
    pub tx: Transcripts,
    pub frags: crate::fragments::Fragments,
    pub quals: Vec<Vec<u8>>,
    pub mr: MyRand,
    pub rp: ReadParams,
    md5: Md5Job,
}

impl Prepared {
    /// Generates the reads (in upstream order) into the FASTQ files, then returns the
    /// summary table. The serial generator runs on this thread; formatting and
    /// compression run on `out.threads` workers.
    pub fn write(mut self, out: &OutputConfig) -> Result<SimResult> {
        // About 4 MiB of R1 text per batch (one gzip member each).
        let per_read = 2 * self.rp.read_length + 16 + if self.rp.truth_in_read_names { 64 } else { 0 };
        let batch_frags = ((4usize << 20) / per_read).clamp(64, 1 << 20);
        let (tx, frags, quals, rp) = (&self.tx, &self.frags, &self.quals, &self.rp);
        let mr = &mut self.mr;
        write_fastq(
            out,
            |emit| produce_batches(mr, tx, frags, quals, rp, batch_frags, emit),
            |b: &Batch, o1, o2| format_batch(b, tx, quals, rp, o1, o2),
        )?;
        // Upstream prints the replicate warning before it writes any read. Nothing else is
        // printed meanwhile, so the MD5s it needs are computed in the background (see
        // [`Md5Job`]) and the warning is printed once the reads are written: the same bytes.
        let md5 = self.md5.finish()?;
        let total_dup = count_replicate_expressed(&md5, &self.frags.n_fragments);
        if total_dup > 0 {
            eprintln!(
                "Warning: there are {total_dup} transcripts that have replicate sequences and the wanted expression levels are non-zero. You may use scanFasta() to find their names."
            );
        }
        let Prepared { tx, frags, quals, .. } = self;
        let Transcripts {
            names,
            lengths,
            index,
            seq,
            offsets,
            classes,
        } = tx;
        // The process ends after the table is written: leave the large buffers (the
        // sequences, the fragment table, about a million small name allocations) to the
        // operating system instead of freeing them one by one.
        std::mem::forget((
            index,
            seq,
            offsets,
            classes,
            quals,
            frags.transcript,
            frags.frag_len,
            frags.start,
        ));
        Ok(SimResult {
            names,
            lengths,
            n_reads: frags.n_fragments,
        })
    }
}

pub fn prepare(cfg: &SimConfig) -> Result<Prepared> {
    // Rsubread validates expression levels first, but needs them in FASTA order; we
    // load the FASTA (with scanFasta's checks) to match by ID.
    let library_size = r_round_int(cfg.library_size, "library.size")?;
    if library_size < 1 {
        bail!("At least one read should be generated.");
    }
    if library_size > 100 * 1000 * 1000 {
        bail!("The current version cannot generate more than 100 million reads/fragments in a single run");
    }
    let read_length = r_round_int(cfg.read_length, "read.length")?;
    if !(1..=MAX_SIMULATION_READ_LEN as i32).contains(&read_length) {
        bail!("The read length must be between 1 and 250.");
    }
    // R compares the values as given, then .simFragments() truncates them with as.integer().
    let (fmin, fmax) = (cfg.fragment_length_min, cfg.fragment_length_max);
    if fmin.is_nan() || fmax.is_nan() {
        bail!("missing value where TRUE/FALSE needed (fragment.length.min/max)");
    }
    if fmin < read_length as f64 {
        bail!("The minimum fragment length cannot be lower than the output read length.");
    }
    if fmin > fmax {
        bail!("Maximum fragment length must be greater than or equal to the minimum fragment length.");
    }
    // as.integer() gives NA outside the int range, and .simFragments()'s
    // seq.int(fragment.length.min, fragment.length.max) then stops R.
    let r_as_integer = |x: f64, arg: &str, what: &str| -> Result<i32> {
        if !(x > -2147483649.0 && x < 2147483648.0) {
            bail!("'{arg}' must be a finite number ({what} = {x} is NA after as.integer() in R's .simFragments())");
        }
        Ok(x.trunc() as i32)
    };
    let fragment_length_min = r_as_integer(fmin, "from", "fragment.length.min")?;
    let fragment_length_max = r_as_integer(fmax, "to", "fragment.length.max")?;
    if !(cfg.fragment_length_mean >= 1.) {
        bail!("Mean fragment length must be >= 1");
    }
    // strandSpecific %in% c(0, 1, 2)
    let strand_specific = match cfg.strand_specific {
        0.0 => 0,
        1.0 => 1,
        2.0 => 2,
        _ => bail!("The value of strandSpecific must be 0, 1 or 2."),
    };

    // A regular expression file is parsed while the FASTA loads; its errors are reported at
    // the point a sequential run would reach them. The thread is detached, so an earlier
    // error is reported at once instead of waiting for the parse. Anything else (a FIFO, a
    // terminal, a device) is read only after the FASTA checks, as before: reading it may
    // never end, or wait for a writer.
    let background = std::fs::metadata(&cfg.expression_file).is_ok_and(|m| m.is_file());
    let parsed = background.then(|| {
        let path = cfg.expression_file.clone();
        std::thread::Builder::new()
            .name("expression".into())
            .spawn(move || parse_expression(&path))
            .expect("spawn expression thread")
    });
    let expression = || match parsed {
        Some(h) => h.join().map_err(|_| anyhow::anyhow!("expression parser panicked"))?,
        None => parse_expression(&cfg.expression_file),
    };
    let mut tx = load_fasta(&cfg.transcript_file, cfg.simplify_transcript_names)?;
    if tx.names.is_empty() {
        bail!("the FASTA file contains no transcripts");
    }
    // The MD5s are needed only for the replicate warning, printed after the reads are
    // written (see [`Prepared::write`]): start them now. The base classes are needed by the
    // read generator: compute them while the fragments are drawn.
    let md5 = Md5Job::start(&tx, cfg.threads);
    let (quals, frags, mr, classes) = std::thread::scope(|sc| -> Result<_> {
        let tx = &tx;
        let classes = std::thread::Builder::new()
            .name("classes-all".into())
            .spawn_scoped(sc, move || classes_all(tx, cfg.threads))
            .expect("spawn classes thread");
        let r = prepare_with_fasta(
            cfg,
            tx,
            expression,
            library_size,
            read_length,
            fragment_length_min,
            fragment_length_max,
        )?;
        let classes = classes
            .join()
            .map_err(|_| anyhow::anyhow!("base-class worker panicked"))?;
        Ok((r.0, r.1, r.2, classes))
    })?;
    tx.classes = classes;
    md5.set_expressed(frags.n_fragments.iter().map(|&n| n > 0).collect());
    let rp = ReadParams {
        read_length: read_length as usize,
        paired_end: cfg.paired_end,
        strand_specific,
        truth_in_read_names: cfg.truth_in_read_names,
    };
    Ok(Prepared {
        tx,
        frags,
        quals,
        mr,
        rp,
        md5,
    })
}

/// The part of [`prepare`] that runs while the MD5s are computed: everything from the
/// name checks to seeding `myrand`.
fn prepare_with_fasta(
    cfg: &SimConfig,
    tx: &Transcripts,
    expression: impl FnOnce() -> Result<ParsedExpression>,
    library_size: i32,
    read_length: i32,
    fragment_length_min: i32,
    fragment_length_max: i32,
) -> Result<(Vec<Vec<u8>>, Fragments, MyRand)> {
    check_names_survive_read_delim(&tx.names)?;
    // Rsubread's reverse complement indexes its table with a (signed) char, which is
    // undefined for bytes >= 0x80; single-end reads with strandSpecific = 1 are never
    // reverse-complemented.
    if !(!cfg.paired_end && cfg.strand_specific == 1.0) && !tx.seq.is_ascii() {
        bail!(
            "the FASTA sequences contain non-ASCII bytes; Rsubread's reverse complement is undefined for them; \
             not supported (except single-end with strand-specific 1, which never reverses a read)"
        );
    }
    let expr = match_expression(expression()?, tx)?;
    let min_e = expr.iter().cloned().fold(f64::INFINITY, f64::min);
    let max_e = expr.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    if min_e < 0. {
        bail!("Negative expression values are not allowed.");
    }
    if max_e == 0. {
        bail!("The specified transcript expression levels are all zero.");
    }

    // R checks the quality reference's path (`.check_and_NormPath(mustWork = TRUE)`) before
    // `.simFragments()`; the C code reads the file after `.C()` has checked its arguments.
    let qsrc = if cfg.simulate_sequencing_error {
        match &cfg.quality_reference {
            Some(p) => {
                std::fs::metadata(p)
                    .map_err(|_| anyhow::anyhow!("Error: cannot open reference quality file '{}'", p.display()))?;
                QualitySource::File(p)
            }
            None => match read_length {
                75 => QualitySource::Embedded(QUAL_75),
                100 => QualitySource::Embedded(QUAL_100),
                _ => bail!(
                    "To simulate sequencing errors in reads that are neither 100-bp nor 75-bp long, you need to provide a file containing reference quality strings of the same length as the output reads."
                ),
            },
        }
    } else {
        QualitySource::None
    };

    // --- the random stream, exactly as in R ---
    let mut rng = RRng::set_seed(cfg.seed);
    // scanFasta() -> gen_rnaseq_reads_main -> myrand_srand(0): 4 unif_rand() draws
    for _ in 0..4 {
        rng.unif_rand();
    }
    let lengths: Vec<i32> = tx
        .lengths
        .iter()
        .map(|&l| i32::try_from(l).map_err(|_| anyhow::anyhow!("transcript too long")))
        .collect::<Result<_>>()?;
    let fp = FragParams {
        library_size,
        min: fragment_length_min,
        max: fragment_length_max,
        mean: cfg.fragment_length_mean,
        sd: cfg.fragment_length_sd,
    };
    let frags = sim_fragments(&mut rng, &lengths, &expr, &fp)?;
    let mr = MyRand::srand_from_r(&mut rng);
    let quals = load_quality_strings(qsrc, read_length as usize)?;
    Ok((quals, frags, mr))
}
