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
use crate::rmath::mbcs::InvalidMultibyte;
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
    let v = x + 0.5;
    // as.integer() gives NA for NaN, ±Inf and values outside the int range; R's next
    // `if()` then stops
    // (R_IntegerFromReal: NA for NaN, x >= 2^31 or x <= -2^31, which is NA_integer_)
    if !(v > -2147483648.0 && v < 2147483648.0) {
        bail!("missing value where TRUE/FALSE needed ({what} = {x} is NA after as.integer({what} + 0.5))");
    }
    Ok(v.trunc() as i32)
}

/// R's `path.expand()` on Unix (R 4.6.2 `R_ExpandFileName_unix`): `~` or `~/...` takes
/// `$HOME` (even an empty one; `getpwuid()`'s directory if HOME is unset), `~user` or
/// `~user/...` that user's directory (`getpwnam()`); anything else, or an unknown user,
/// is kept as given. The home directory and the rest are concatenated as strings.
pub fn r_path_expand(path: &[u8]) -> Vec<u8> {
    if path.first() != Some(&b'~') {
        return path.to_vec();
    }
    let slash = path[1..].iter().position(|&c| c == b'/').map(|k| k + 1);
    let (user, rest) = match slash {
        Some(k) => (&path[1..k], &path[k..]),
        None => (&path[1..], &b""[..]),
    };
    // getpwuid()/getpwnam(): the user's home directory from the system's user database
    let pw_dir = |pw: *mut libc::passwd| -> Option<Vec<u8>> {
        // Safety: a non-null result points to a valid passwd record with a C string
        // pw_dir, which is copied before any other call that could overwrite it.
        (!pw.is_null()).then(|| unsafe { std::ffi::CStr::from_ptr((*pw).pw_dir) }.to_bytes().to_vec())
    };
    let home = if user.is_empty() {
        match std::env::var_os("HOME") {
            Some(h) => Some(std::os::unix::ffi::OsStringExt::into_vec(h)),
            None => pw_dir(unsafe { libc::getpwuid(libc::getuid()) }),
        }
    } else {
        std::ffi::CString::new(user)
            .ok()
            .and_then(|u| pw_dir(unsafe { libc::getpwnam(u.as_ptr()) }))
    };
    match home {
        Some(mut h) => {
            h.extend_from_slice(rest);
            h
        }
        None => path.to_vec(),
    }
}

pub use crate::cio::RawMessage;

/// Rsubread's `.check_and_NormPath(path, mustWork)` (R/featureCounts.R): R's
/// `normalizePath()` (`path.expand()`, then `realpath()`), then checks on the result. With
/// `must_work`, a path `realpath()` fails on stops R with `normalizePath()`'s message;
/// without, the expanded path is kept.
pub fn check_and_norm_path(path: &Path, must_work: bool, opt: &str) -> Result<PathBuf> {
    use std::os::unix::ffi::{OsStrExt, OsStringExt};
    let expanded = PathBuf::from(std::ffi::OsString::from_vec(r_path_expand(path.as_os_str().as_bytes())));
    let rv = match std::fs::canonicalize(&expanded) {
        Ok(p) => p,
        Err(e) if must_work => {
            // io::Error's text is strerror() plus " (os error N)"
            let msg = e.to_string();
            let msg = msg.rsplit_once(" (os error").map_or(msg.as_str(), |m| m.0);
            let mut m = b"path[1]=\"".to_vec();
            m.extend_from_slice(expanded.as_os_str().as_bytes());
            m.extend_from_slice(format!("\": {msg}").as_bytes());
            return Err(RawMessage(m).into());
        }
        Err(_) => expanded,
    };
    let b = rv.as_os_str().as_bytes();
    // In the UTF-8 locale, grepl() on a string that is not valid there only warns (no match),
    // and nchar() then stops R. Validity and the character count are glibc's (mbstowcs:
    // 5- and 6-byte forms and code points above U+10FFFF are characters).
    let mut nchar = 0usize;
    let mut k = 0;
    while k < b.len() {
        match crate::rmath::mbcs::mbrtowc(&b[k..]) {
            Some((_, n)) => {
                nchar += 1;
                k += n;
            }
            None => bail!("invalid multibyte string, element 1 (R's nchar() of the normalized {opt} path)"),
        }
    }
    if b.contains(&0x17) {
        bail!(
            "Error: the file path to '{opt}' contains the internal splitor of featureCounts (\\027). The \\027 character is unallowd in the file names or in the paths."
        );
    }
    if b.contains(&b'\t') {
        bail!(
            "Error: the file path to '{opt}' contains <TAB> character(s). The TAB character is unallowd in the file names or in the paths."
        );
    }
    if b.contains(&0x16) {
        bail!(
            "Error: the file path to '{opt}' contains the internal splitor of featureCounts (\\026). The \\026 character is unallowd in the file names or in the paths."
        );
    }
    if nchar >= 990 {
        bail!(
            "Error: the file name and path of {opt} is longer than 990 bytes. Beaware that all the file names are normalized to include the full path to the original file. The value is '{}'",
            rv.display()
        );
    }
    Ok(rv)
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
/// as the same bytes, so they are accepted. Returns the column type `type.convert()`
/// gives: a type other than character is refused only where R reaches the `.C()` call
/// (see [`names_at_dot_c`]); R's checks before it still come first.
pub fn check_names_survive_read_delim(names: &[Vec<u8>]) -> Result<RType> {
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
    // read.delim() reads the header line, then scan()s the rows; that scan() drops a UTF-8
    // byte-order mark at its first byte, the start of the first transcript name.
    let bom = names.first().and_then(|n| n.strip_prefix(b"\xef\xbb\xbf"));
    let mut refs: Vec<&[u8]> = names.iter().map(|n| n.as_slice()).collect();
    if let Some(stripped) = bom {
        refs[0] = stripped;
    }
    let ty = type_convert(&refs).map_err(NameNotDecodable)?;
    if bom.is_some() {
        bail!(
            "the first transcript name starts with a UTF-8 byte-order mark (EF BB BF), which R's read.delim() \
             removes in scanFasta(): Rsubread's simReads() then cannot find that transcript in the FASTA file \
             (it crashes); not supported. Remove the byte-order mark."
        );
    }
    Ok(ty)
}

/// `.C("R_genSimReads_at_poses", ..., fasta.meta$TranscriptID, ...)` with names that
/// `type.convert()` made logical, integer, double or complex: `.C()` checks its 4th
/// argument (before the read positions, its 6th) and stops R on NA (or NaN/Inf for
/// double and complex, with "complex " in front for complex). See [`names_at_dot_c`].
fn names_arg4(names: &[Vec<u8>], ty: RType) -> Result<()> {
    if ty == RType::Character
        || !names.iter().any(|n| crate::rmath::typecvt::converted_not_finite(n, ty))
    {
        return Ok(());
    }
    match ty {
        RType::Logical | RType::Integer => bail!(
            "NAs in foreign function call (arg 4) (R's read.delim() reads the transcript names as {ty:?}, with NA)"
        ),
        RType::Complex => bail!(
            "complex NA/NaN/Inf in foreign function call (arg 4) (R's read.delim() reads the transcript names as Complex)"
        ),
        _ => bail!(
            "NA/NaN/Inf in foreign function call (arg 4) (R's read.delim() reads the transcript names as {ty:?})"
        ),
    }
}

/// [`names_arg4`]; when `.C()` passes all its arguments, the C code reads numeric names
/// as strings, which is undefined behaviour (R crashes): refused.
fn names_at_dot_c(names: &[Vec<u8>], ty: RType) -> Result<()> {
    names_arg4(names, ty)?;
    if ty == RType::Character {
        return Ok(());
    }
    bail!(
        "R's read.delim() would read these transcript names as {ty:?}, not as text (type.convert), \
         and Rsubread's simReads() would then pass them to C as strings, which is undefined behaviour; \
         not supported. Rename the transcripts (for example with a letter prefix)."
    );
}

/// R stopped in `type.convert()` of the transcript names (see [`crate::rmath::mbcs`]).
/// Its message can hold bytes that are not UTF-8: print [`NameNotDecodable::message`].
#[derive(Debug)]
pub struct NameNotDecodable(pub InvalidMultibyte);

impl NameNotDecodable {
    const CONTEXT: &'static [u8] = b" (R's type.convert() of the transcript names, in scanFasta())";

    /// R's message, byte for byte, then where it comes from.
    pub fn message(&self) -> Vec<u8> {
        let mut m = self.0.r_message();
        m.extend_from_slice(Self::CONTEXT);
        m
    }
}

impl std::fmt::Display for NameNotDecodable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&String::from_utf8_lossy(&self.message()))
    }
}

impl std::error::Error for NameNotDecodable {}

/// Everything computed before any output is written.
pub struct Prepared {
    /// output.prefix after `.check_and_NormPath(mustWork = FALSE)`: the prefix the C
    /// code writes to.
    pub output_prefix: PathBuf,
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
        let written = write_fastq(
            out,
            |emit| produce_batches(mr, tx, frags, quals, rp, batch_frags, emit),
            |b: &Batch, o1, o2| format_batch(b, tx, quals, rp, o1, o2),
        );
        // Upstream prints the replicate warning before it opens the output files or writes
        // any read. Nothing else is printed meanwhile (an error is printed only when this
        // returns), so the MD5s it needs are computed in the background (see [`Md5Job`])
        // and the warning is printed now: the same bytes, in the same order.
        let Prepared {
            tx, frags, quals, md5, ..
        } = self;
        replicate_warning(md5, &frags.n_fragments)?;
        written?;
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
    // Errors are reported in the order R reaches them (Rsubread::simReads()):
    //  1. the expression levels (here: reading the table, as the harness's read.delim()
    //     does before simReads() runs; then negative or all-zero levels);
    //  2. library.size, read.length, the fragment-length arguments;
    //  2a. the paths of transcript.file and output.prefix (.check_and_NormPath());
    //  3. scanFasta() (the FASTA checks, then type.convert() of the names);
    //  4. the levels' match to the transcripts (simReads()'s length check);
    //  5. strandSpecific; 6. the quality reference's path;
    //  7. .simFragments() (as.integer() NA, NaN probabilities), .C()'s NA check;
    //  8. the C code: the replicate warning, then the quality file's contents, then the
    //     output files.
    // The expression table is parsed while the FASTA loads; it is consulted early only
    // when something fails before step 1 would have been reached.
    let mut expr = ExpressionFile::start(&cfg.expression_file);
    let (library_size, read_length) = check_arguments(cfg).map_err(|e| expr.r_first(e))?;
    let (fasta_path, output_prefix) = check_and_norm_path(&cfg.transcript_file, true, "transcript.file")
        .and_then(|f| Ok((f, check_and_norm_path(&cfg.output_prefix, false, "output.prefix")?)))
        .map_err(|e| expr.r_first(e))?;
    let (mut tx, name_type) = load_fasta(&fasta_path, cfg.simplify_transcript_names)
        .and_then(|tx| {
            if tx.names.is_empty() {
                bail!("the FASTA file contains no transcripts");
            }
            let ty = check_names_survive_read_delim(&tx.names)?;
            Ok((tx, ty))
        })
        .map_err(|e| expr.r_first(e))?;
    if let Some(e) = expr.level_error() {
        return Err(e);
    }
    // The MD5s are needed only for the replicate warning (see [`replicate_warning`]):
    // start them now. The base classes are needed by the read generator: compute them
    // while the fragments are drawn.
    let md5 = Md5Job::start(&tx, cfg.threads);
    let (qsrc, frags, mr, classes) = std::thread::scope(|sc| -> Result<_> {
        let tx = &tx;
        let classes = std::thread::Builder::new()
            .name("classes-all".into())
            .spawn_scoped(sc, move || classes_all(tx, cfg.threads))
            .expect("spawn classes thread");
        let r = prepare_with_fasta(cfg, tx, name_type, expr, library_size, read_length)?;
        let classes = classes
            .join()
            .map_err(|_| anyhow::anyhow!("base-class worker panicked"))?;
        Ok((r.0, r.1, r.2, classes))
    })?;
    tx.classes = classes;
    md5.set_expressed(frags.n_fragments.iter().map(|&n| n > 0).collect());
    // Rsubread's C code prints the replicate warning while it loads the FASTA, before it
    // reads the quality file; on success the warning is printed after the reads are
    // written (nothing else is printed meanwhile), so the MD5s run in the background.
    let quals = match load_quality_strings(qsrc, read_length as usize) {
        Ok(q) => q,
        Err(e) => {
            replicate_warning(md5, &frags.n_fragments)?;
            return Err(e);
        }
    };
    let rp = ReadParams {
        read_length: read_length as usize,
        paired_end: cfg.paired_end,
        strand_specific: strand_specific_of(cfg.strand_specific).expect("checked in prepare_with_fasta"),
        truth_in_read_names: cfg.truth_in_read_names,
    };
    Ok(Prepared {
        output_prefix,
        tx,
        frags,
        quals,
        mr,
        rp,
        md5,
    })
}

/// Prints Rsubread's warning about transcripts with replicate sequences that get reads.
fn replicate_warning(md5: Md5Job, n_fragments: &[i32]) -> Result<()> {
    let md5 = md5.finish()?;
    let total_dup = count_replicate_expressed(&md5, n_fragments);
    if total_dup > 0 {
        eprintln!(
            "Warning: there are {total_dup} transcripts that have replicate sequences and the wanted expression levels are non-zero. You may use scanFasta() to find their names."
        );
    }
    Ok(())
}

/// `strandSpecific %in% c(0, 1, 2)`.
fn strand_specific_of(x: f64) -> Option<i32> {
    match x {
        0.0 => Some(0),
        1.0 => Some(1),
        2.0 => Some(2),
        _ => None,
    }
}

/// simReads()'s checks of library.size, read.length and the fragment-length arguments,
/// in its order. Returns the library size and read length as R rounds them.
fn check_arguments(cfg: &SimConfig) -> Result<(i32, i32)> {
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
    // R compares the values as given; .simFragments() truncates them with as.integer().
    // (each `if()` on a NaN stops R with "missing value where TRUE/FALSE needed")
    let (fmin, fmax) = (cfg.fragment_length_min, cfg.fragment_length_max);
    if fmin.is_nan() {
        bail!("missing value where TRUE/FALSE needed (fragment.length.min < read.length)");
    }
    if fmin < read_length as f64 {
        bail!("The minimum fragment length cannot be lower than the output read length.");
    }
    if fmax.is_nan() {
        bail!("missing value where TRUE/FALSE needed (fragment.length.min > fragment.length.max)");
    }
    if fmin > fmax {
        bail!("Maximum fragment length must be greater than or equal to the minimum fragment length.");
    }
    if cfg.fragment_length_mean.is_nan() {
        bail!("missing value where TRUE/FALSE needed (fragment.length.mean < 1)");
    }
    if cfg.fragment_length_mean < 1. {
        bail!("Mean fragment length must be >= 1");
    }
    Ok((library_size, read_length))
}

/// The expression table, parsed in the background while the FASTA loads. Its errors come
/// first, as the harness's `read.delim()` reads it before `simReads()` runs (a FIFO that
/// never ends blocks here as it would block R).
struct ExpressionFile<'a> {
    path: &'a Path,
    handle: Option<std::thread::JoinHandle<Result<ParsedExpression>>>,
    parsed: Option<Result<ParsedExpression>>,
}

impl<'a> ExpressionFile<'a> {
    fn start(path: &'a Path) -> Self {
        let p = path.to_path_buf();
        let handle = Some(
            std::thread::Builder::new()
                .name("expression".into())
                .spawn(move || parse_expression(&p))
                .expect("spawn expression thread"),
        );
        ExpressionFile {
            path,
            handle,
            parsed: None,
        }
    }

    fn join(&mut self) {
        if self.parsed.is_none() {
            self.parsed = Some(match self.handle.take() {
                Some(h) => h
                    .join()
                    .unwrap_or_else(|_| Err(anyhow::anyhow!("expression parser panicked"))),
                None => parse_expression(self.path),
            });
        }
    }

    /// The error R reports before any other: the table cannot be read, a value is not a
    /// number, or the levels are negative or all zero. None if the table is fine.
    fn level_error(&mut self) -> Option<anyhow::Error> {
        if self.handle.is_none() && self.parsed.is_none() {
            return None;
        }
        self.join();
        let parsed = match self.parsed.take()? {
            Ok(p) => p,
            Err(e) => return Some(e),
        };
        let mut parsed = parsed;
        // the parser stops at its first error, which it stores as a line
        if let Some(i) = parsed.lines.iter().position(|l| matches!(l, ParsedLine::Error(_))) {
            let ParsedLine::Error(e) = parsed.lines.swap_remove(i) else {
                unreachable!()
            };
            return Some(e);
        }
        let values = || {
            parsed.lines.iter().filter_map(|l| match l {
                ParsedLine::Entry { value, .. } => Some(*value),
                ParsedLine::Error(_) => None,
            })
        };
        // min(x) < 0, then max(x) == 0 (an empty vector passes both in R)
        let e = if values().any(|v| v < 0.) {
            Some(anyhow::anyhow!("Negative expression values are not allowed."))
        } else if values().next().is_some() && values().all(|v| v == 0.) {
            Some(anyhow::anyhow!(
                "The specified transcript expression levels are all zero."
            ))
        } else {
            None
        };
        self.parsed = Some(Ok(parsed));
        e
    }

    /// `e`, unless an expression-table error comes first in R.
    fn r_first(&mut self, e: anyhow::Error) -> anyhow::Error {
        self.level_error().unwrap_or(e)
    }

    fn take(mut self) -> Result<ParsedExpression> {
        self.join();
        self.parsed.take().expect("joined")
    }
}

/// The part of [`prepare`] that runs while the MD5s and base classes are computed:
/// matching the levels, the remaining argument checks, `.simFragments()` and seeding
/// `myrand`. Returns the quality reference to read, the fragments and `myrand`.
fn prepare_with_fasta(
    cfg: &SimConfig,
    tx: &Transcripts,
    name_type: RType,
    expression: ExpressionFile,
    library_size: i32,
    read_length: i32,
) -> Result<(QualitySource, Fragments, MyRand)> {
    let expr = match_expression(expression.take()?, tx)?;
    // For a table that was not read in the background, R's first checks come here.
    let min_e = expr.iter().cloned().fold(f64::INFINITY, f64::min);
    let max_e = expr.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    if min_e < 0. {
        bail!("Negative expression values are not allowed.");
    }
    if max_e == 0. {
        bail!("The specified transcript expression levels are all zero.");
    }
    if strand_specific_of(cfg.strand_specific).is_none() {
        bail!("The value of strandSpecific must be 0, 1 or 2.");
    }

    // R checks the quality reference's path (`.check_and_NormPath(mustWork = TRUE)`) before
    // `.simFragments()`; the C code reads the file after `.C()` has checked its arguments.
    let qsrc = if cfg.simulate_sequencing_error {
        match &cfg.quality_reference {
            Some(p) => QualitySource::File(check_and_norm_path(p, true, "quality.reference")?),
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

    // .simFragments(): as.integer() gives NA outside the int range, and
    // seq.int(fragment.length.min, fragment.length.max) then stops R.
    let r_as_integer = |x: f64, arg: &str, what: &str| -> Result<i32> {
        if !(x > -2147483648.0 && x < 2147483648.0) {
            bail!("'{arg}' must be a finite number ({what} = {x} is NA after as.integer() in R's .simFragments())");
        }
        Ok(x.trunc() as i32)
    };
    let fragment_length_min = r_as_integer(cfg.fragment_length_min, "from", "fragment.length.min")?;
    let fragment_length_max = r_as_integer(cfg.fragment_length_max, "to", "fragment.length.max")?;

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
    // .C() checks its arguments in order: the names (4th) before the read positions (6th)
    let frags = sim_fragments(&mut rng, &lengths, &expr, &fp).map_err(|e| {
        if e.to_string().starts_with("NAs in foreign function call (arg 6)") {
            names_arg4(&tx.names, name_type).err().unwrap_or(e)
        } else {
            e
        }
    })?;
    names_at_dot_c(&tx.names, name_type)?;
    let mr = MyRand::srand_from_r(&mut rng);
    // Rsubread's reverse complement indexes its table with a (signed) char, which is
    // undefined for bytes >= 0x80; single-end reads with strandSpecific = 1 are never
    // reverse-complemented.
    if !(!cfg.paired_end && cfg.strand_specific == 1.0) && !tx.seq.is_ascii() {
        bail!(
            "the FASTA sequences contain non-ASCII bytes; Rsubread's reverse complement is undefined for them; \
             not supported (except single-end with strand-specific 1, which never reverses a read)"
        );
    }
    Ok((qsrc, frags, mr))
}
