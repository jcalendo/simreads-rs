//! Exact emulation of Rsubread's `autozip_gets()` line reader
//! (Rsubread src/seek-zlib.c:555-630 at ee4f9a7).
//!
//! Rsubread reads both FASTA and quality files through `autozip_gets(fp, buf, n)`.
//! Its chunking semantics determine which inputs are accepted, so they are
//! reproduced exactly:
//!
//! * gzip is detected from the first two bytes (`1f 8b`).
//! * **plain files**: the two sniffed bytes are kept and prepended to the first
//!   call's result. Each call then behaves like `fgets(buf + base0, n, fp)`: it
//!   reads at most `n - 1` bytes, stops after `\n`, and returns `strlen(buf)`.
//!   If the file has fewer than two bytes, the sniffed bytes are lost (as in
//!   upstream).
//! * **gzip files** (`seekgz_gets`, src/seek-zlib.c:431-498): see [`SeekGz`]. A
//!   call normally consumes one whole line, including its `\n`, and returns at
//!   most `n` bytes of it. Because of an upstream bug, an empty line can make a
//!   call consume several lines at once. That depends on where the deflate
//!   blocks fall, so the decompression itself is emulated block by block.
//!
//! A return value of 0 means end of input.

use anyhow::{Context, Result, bail};
use libz_rs_sys as z;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

enum Kind {
    Plain {
        rd: Box<dyn BufRead + Send>,
        first_chars: Option<[u8; 2]>,
        eof: bool,
    },
    Gz(Box<SeekGz>),
}

pub struct AutozipReader {
    kind: Kind,
}

impl AutozipReader {
    pub fn open(path: &Path) -> Result<Self> {
        let mut f = File::open(path).with_context(|| format!("cannot open '{}'", path.display()))?;
        if f.metadata().is_ok_and(|m| m.is_dir()) {
            // fopen() opens a directory on Linux; every read then fails (EISDIR), which
            // Rsubread's fgetc()/fgets() see as end of file: an empty plain input.
            return Ok(Self {
                kind: Kind::Plain {
                    rd: Box::new(std::io::empty()),
                    first_chars: None,
                    eof: false,
                },
            });
        }
        let mut head = [0u8; 2];
        let mut got = 0;
        while got < 2 {
            let n = f.read(&mut head[got..])?;
            if n == 0 {
                break;
            }
            got += n;
        }
        if got == 2 && head == [0x1f, 0x8b] {
            // Re-open so the reader sees the whole stream.
            let f = File::open(path)?;
            let gz = SeekGz::open(Box::new(f)).with_context(|| format!("reading gzip file '{}'", path.display()))?;
            return Ok(Self {
                kind: Kind::Gz(Box::new(gz)),
            });
        }
        let first_chars = if got == 2 { Some(head) } else { None };
        Ok(Self {
            kind: Kind::Plain {
                rd: Box::new(BufReader::with_capacity(1 << 20, f)),
                first_chars,
                eof: false,
            },
        })
    }

    /// Whether the input was detected as gzip (Rsubread's `autozip_open` returns 1 then).
    pub fn is_gzip(&self) -> bool {
        matches!(self.kind, Kind::Gz(_))
    }

    /// Reads an in-memory plain-text file (used for the embedded quality references)
    /// with the same semantics as a plain file on disk.
    pub fn from_static(bytes: &'static [u8]) -> Self {
        assert!(
            !(bytes.len() >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b),
            "embedded data must be plain text"
        );
        let (first_chars, rest) = if bytes.len() >= 2 {
            (Some([bytes[0], bytes[1]]), &bytes[2..])
        } else {
            (None, &bytes[bytes.len()..])
        };
        Self {
            kind: Kind::Plain {
                rd: Box::new(rest),
                first_chars,
                eof: false,
            },
        }
    }

    /// Emulates `autozip_gets(fp, buf, buf_size)`. Clears `out`, fills it with the
    /// bytes the C buffer would hold, and returns the C return value. That value
    /// equals `out.len()` except in the NUL case, which callers reject.
    pub fn gets(&mut self, buf_size: usize, out: &mut Vec<u8>) -> Result<usize> {
        out.clear();
        match &mut self.kind {
            Kind::Plain { rd, first_chars, eof } => {
                let mut base0 = 0usize;
                if let Some(fc) = first_chars.take() {
                    out.extend_from_slice(&fc);
                    base0 = 2;
                }
                // fgets(buf + base0, buf_size, fp): read at most buf_size-1 bytes.
                let limit = buf_size.saturating_sub(1);
                let mut read_any = false;
                if !*eof {
                    read_any = fgets_into(rd, limit, out, eof)?;
                }
                if !read_any && base0 == 0 {
                    return Ok(0);
                }
                Ok(c_strlen(out))
            }
            Kind::Gz(gz) => gz.gets(buf_size, out),
        }
    }

    /// [`AutozipReader::gets`], but the line is handed to `f` together with the return
    /// value and whether it may contain a NUL byte. When a gzip line lies inside one
    /// decompressed segment it is passed without copying (and, if the segment has no NUL
    /// byte, marked NUL-free); otherwise it is read into `scratch` first. `f` sees exactly
    /// the bytes `gets` would have written.
    pub fn gets_with<R>(
        &mut self,
        buf_size: usize,
        scratch: &mut Vec<u8>,
        f: impl FnOnce(&[u8], usize, bool) -> Result<R>,
    ) -> Result<R> {
        if let Kind::Gz(gz) = &mut self.kind
            && let Some((s, e, nul)) = gz.fast_line(buf_size)
        {
            return f(&gz.seg[s..e], e - s, nul);
        }
        let r = self.gets(buf_size, scratch)?;
        f(scratch, r, true)
    }
}

/// `SEEKGZ_BINBUFF_SIZE`: compressed input is read in up to 1 MiB at a time.
const BINBUFF_SIZE: usize = 1 << 20;
/// `MINIMUM_GZIP_BLOCK_SIZE`: deflate blocks are merged until a segment has at least this many bytes.
const MIN_SEGMENT: usize = 10000;

/// Emulation of Rsubread's `seekable_zfile_t` reader (src/seek-zlib.c, Rsubread 2.28.0).
///
/// Rsubread decompresses with `inflate(Z_BLOCK)` and keeps the text in segments.
/// A segment ends at the first deflate block end, or gzip member end, after
/// which it holds at least 10,000 bytes (`seekgz_load_1_block`). For each
/// segment it records the positions of its `\n` bytes. `seekgz_gets` then finds
/// the end of the current line by a binary search over those positions.
///
/// The search has a bug. When the read position is itself a `\n` (the current
/// line is empty) and the search probes exactly that position, it jumps to the
/// upper bound of the search, and the call consumes every line up to there as
/// one chunk. The result depends only on the bytes of the compressed file,
/// because deflate block boundaries are a property of the stream. The bug is
/// reproduced here exactly.
pub struct SeekGz {
    segs: std::sync::mpsc::Receiver<Result<Segment>>,
    /// Used segment buffers go back to the inflater thread, which refills them.
    recycle: std::sync::mpsc::Sender<(Vec<u8>, Vec<u32>)>,
    seg: Vec<u8>,
    seg_lbs: Vec<u32>,
    seg_has_nul: bool,
    seg_ptr: usize,
    /// Index of the first entry of `seg_lbs` that is >= `seg_ptr` (a forward-only cursor).
    lb_cur: usize,
    has_seg: bool,
    done: bool,
    /// Segments `seekgz_open()` loads before the first read (see [`SeekGz::open`]).
    preloaded: std::collections::VecDeque<Result<Segment>>,
}

/// An error whose message may hold bytes that are not UTF-8 (Rsubread and R print names
/// and file names as they are): `main` writes it to standard error unchanged.
#[derive(Debug)]
pub struct RawMessage(pub Vec<u8>);

impl std::fmt::Display for RawMessage {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&String::from_utf8_lossy(&self.0))
    }
}

impl std::error::Error for RawMessage {}

/// `head` + `name` (raw bytes) + `tail`, as a [`RawMessage`].
pub fn raw_message(head: &str, name: &[u8], tail: &str) -> anyhow::Error {
    let mut m = head.as_bytes().to_vec();
    m.extend_from_slice(name);
    m.extend_from_slice(tail.as_bytes());
    RawMessage(m).into()
}

/// `inflate()` failed in `seekgz_load_1_block()`. Rsubread prints two "ERR  INFLATINHG"
/// lines (with these numbers) and stops loading.
#[derive(Debug)]
pub struct InflateError {
    ret: i32,
    used: usize,
    avail_before: usize,
    avail_after: usize,
    have: usize,
    bend: bool,
}

impl std::fmt::Display for InflateError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "ERR  INFLATINHG: RET={} BY IN {} ({} - {}) zipped bytes  ==>  {} PLAIN TXT\nERR  INFLATINHG: BEND={}\n\
             gzip data error (inflate returned {})",
            self.ret, self.used, self.avail_before, self.avail_after, self.have, self.bend as i32, self.ret
        )
    }
}

impl std::error::Error for InflateError {}

/// A gzip header cut short where Rsubread's header loop never ends (refused).
#[derive(Debug)]
pub struct GzHangs;

impl std::fmt::Display for GzHangs {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("truncated gzip header (not supported: Rsubread never finishes reading it)")
    }
}

impl std::error::Error for GzHangs {}

/// The error to report when `AutozipReader::open()` fails: a refusal ([`GzHangs`]) as it
/// is, otherwise Rsubread's `message`, after its "ERR  INFLATINHG" lines for a data error.
pub fn open_error(e: anyhow::Error, message: String) -> anyhow::Error {
    if e.downcast_ref::<GzHangs>().is_some() {
        return GzHangs.into();
    }
    anyhow::anyhow!("{}{message}", inflate_lines(&e))
}

/// The "ERR  INFLATINHG" lines Rsubread prints before its message when `autozip_open()`
/// failed on a data error (with their line ends), or "".
pub fn inflate_lines(e: &anyhow::Error) -> String {
    e.downcast_ref::<InflateError>().map_or_else(String::new, |i| {
        format!(
            "ERR  INFLATINHG: RET={} BY IN {} ({} - {}) zipped bytes  ==>  {} PLAIN TXT\nERR  INFLATINHG: BEND={}\n",
            i.ret, i.used, i.avail_before, i.avail_after, i.have, i.bend as i32
        )
    })
}

/// One decompressed segment, the positions of its `\n` bytes, and whether it contains a
/// NUL byte (so that callers can skip their per-line NUL check).
struct Segment {
    data: Vec<u8>,
    lbs: Vec<u32>,
    has_nul: bool,
}

/// The decompressing side of [`SeekGz`]. It runs in its own thread, so
/// decompression overlaps with parsing; the segments it produces do not depend
/// on timing.
struct Inflater {
    src: Box<dyn Read + Send>,
    inbuf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
    /// `feof(gz_fp)`
    feof: bool,
    strm: Box<z::z_stream>,
}

// The z_stream holds raw pointers into buffers it is only used with from `&mut self`
// methods, and the whole Inflater moves to its thread once.
unsafe impl Send for Inflater {}

impl Drop for Inflater {
    fn drop(&mut self) {
        unsafe {
            z::inflateEnd(&mut *self.strm);
        }
    }
}

impl SeekGz {
    fn open(src: Box<dyn Read + Send>) -> Result<Self> {
        let mut inf = Inflater::open(src)?;
        let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Segment>>(8);
        let (recycle, recycled) = std::sync::mpsc::channel::<(Vec<u8>, Vec<u32>)>();
        std::thread::Builder::new().name("inflate".into()).spawn(move || {
            loop {
                let r = inf.load_segment(recycled.try_recv().ok());
                let end = !matches!(r, Ok(Some(_)));
                let msg = match r {
                    Ok(Some(seg)) => Ok(seg),
                    Ok(None) => break,
                    Err(e) => Err(e),
                };
                if tx.send(msg).is_err() || end {
                    break;
                }
            }
        })?;
        // seekgz_open() ends with seekgz_load_more_blocks(fp, 300000): it loads segments
        // until 300,000 bytes or all SEEKGZ_CHAIN_BLOCKS_NO (15) slots are filled, and a
        // data error there makes the open fail (Rsubread: "cannot open the fasta file as
        // input"); later errors surface while reading.
        let mut preloaded = std::collections::VecDeque::new();
        let (mut loaded, mut blocks) = (0usize, 0usize);
        while loaded < 300000 && blocks < 15 {
            match rx.recv() {
                Ok(Ok(seg)) => {
                    if !seg.data.is_empty() {
                        loaded += seg.data.len();
                        blocks += 1;
                    }
                    preloaded.push_back(Ok(seg));
                }
                // a data error fails the open; a header Rsubread hangs on hangs it there
                Ok(Err(e)) if e.is::<InflateError>() || e.is::<GzHangs>() => return Err(e),
                // other errors (data after a member, a truncated member) are reported where
                // the reader reaches them
                Ok(Err(e)) => {
                    preloaded.push_back(Err(e));
                    break;
                }
                Err(_) => break,
            }
        }
        Ok(SeekGz {
            segs: rx,
            recycle,
            seg: Vec::new(),
            seg_lbs: Vec::new(),
            seg_has_nul: true,
            seg_ptr: 0,
            lb_cur: 0,
            has_seg: false,
            done: false,
            preloaded,
        })
    }

    /// Takes the next segment from the inflater thread. Returns false at end of data.
    fn load_segment(&mut self) -> Result<bool> {
        self.has_seg = false;
        let next = match self.preloaded.pop_front() {
            Some(seg) => Ok(seg),
            None if self.done => return Ok(false),
            None => self.segs.recv(),
        };
        match next {
            Ok(Ok(seg)) => {
                let old = (
                    std::mem::replace(&mut self.seg, seg.data),
                    std::mem::replace(&mut self.seg_lbs, seg.lbs),
                );
                if old.0.capacity() > 0 {
                    let _ = self.recycle.send(old); // the inflater may have finished
                }
                self.seg_has_nul = seg.has_nul;
                self.seg_ptr = 0;
                self.lb_cur = 0;
                self.has_seg = true;
                Ok(true)
            }
            Ok(Err(e)) => {
                self.done = true;
                Err(e)
            }
            Err(_) => {
                self.done = true;
                Ok(false)
            }
        }
    }
}

/// What raw-inflating the data after a member gives (see [`Inflater::inflate_garbage`]).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Garbage {
    Nothing,
    StreamEnd,
    Data,
}

impl Inflater {
    fn open(src: Box<dyn Read + Send>) -> Result<Self> {
        let mut g = Inflater {
            src,
            inbuf: vec![0u8; BINBUFF_SIZE],
            in_pos: 0,
            in_len: 0,
            feof: false,
            strm: Box::new(z::z_stream::default()),
        };
        if !g.skip_gzfile_header(0)? {
            bail!("not a gzip file");
        }
        let ver = z::zlibVersion();
        let ret = unsafe { z::inflateInit2_(&mut *g.strm, -15, ver, std::mem::size_of::<z::z_stream>() as i32) };
        if ret != z::Z_OK {
            bail!("inflateInit2 failed ({ret})");
        }
        Ok(g)
    }

    /// `seekgz_try_read_some_zipped_data`: refill when less than half the buffer is unread.
    /// Returns whether end of file had already been reached (`*is_eof = 1`).
    fn try_read_some(&mut self) -> Result<bool> {
        if self.feof {
            return Ok(true);
        }
        if self.in_len < BINBUFF_SIZE / 2 {
            self.inbuf.copy_within(self.in_pos..self.in_pos + self.in_len, 0);
            self.in_pos = 0;
            // fread(): read until the buffer is full or end of file.
            while self.in_len < BINBUFF_SIZE {
                let n = self.src.read(&mut self.inbuf[self.in_len..])?;
                if n == 0 {
                    self.feof = true;
                    break;
                }
                self.in_len += n;
            }
        }
        Ok(false)
    }

    /// `seekgz_get_next_zipped_char`: the next compressed byte, or None at end of input.
    fn next_zipped_char(&mut self) -> Result<Option<u8>> {
        self.try_read_some()?;
        if self.in_len > 0 {
            let c = self.inbuf[self.in_pos];
            self.in_pos += 1;
            self.in_len -= 1;
            Ok(Some(c))
        } else {
            Ok(None)
        }
    }

    /// `seekgz_get_next_zipped_char`: the next byte, or -1 when the input is used up.
    fn zipped_char(&mut self) -> Result<i32> {
        Ok(self.next_zipped_char()?.map_or(-1, i32::from))
    }

    /// Rsubread raw-inflates the data after a member that is not a gzip header (after
    /// `inflateReset()`). Reads the rest of the input and tells what that gives: nothing up
    /// to the end of the input, nothing up to the end of a deflate stream (the input is then
    /// put back just after it: Rsubread reads a trailer and a header there, as after a
    /// member), or something else (output or an error).
    fn inflate_garbage(&mut self) -> Result<Garbage> {
        let mut rest = Vec::new();
        loop {
            self.try_read_some()?;
            if self.in_len == 0 {
                break;
            }
            rest.extend_from_slice(&self.inbuf[self.in_pos..self.in_pos + self.in_len]);
            self.in_pos += self.in_len;
            self.in_len = 0;
        }
        if rest.is_empty() {
            return Ok(Garbage::Nothing);
        }
        let mut strm = z::z_stream::default();
        let ver = z::zlibVersion();
        // Safety: a fresh stream, input and output buffers that outlive the calls.
        let (result, used) = unsafe {
            if z::inflateInit2_(&mut strm, -15, ver, std::mem::size_of::<z::z_stream>() as i32) != z::Z_OK {
                bail!("inflateInit2 failed");
            }
            let mut out = [0u8; 4096];
            strm.next_in = rest.as_ptr();
            strm.avail_in = rest.len() as u32;
            strm.next_out = out.as_mut_ptr();
            strm.avail_out = out.len() as u32;
            // block by block while input remains
            let result = loop {
                let before = strm.avail_in;
                let ret = z::inflate(&mut strm, z::Z_BLOCK);
                if strm.avail_out as usize != out.len() {
                    break Garbage::Data;
                }
                if ret == z::Z_STREAM_END {
                    break Garbage::StreamEnd;
                }
                if ret != z::Z_OK && ret != z::Z_BUF_ERROR {
                    break Garbage::Data;
                }
                if strm.avail_in == 0 || strm.avail_in == before {
                    break Garbage::Nothing;
                }
            };
            let used = rest.len() - strm.avail_in as usize;
            z::inflateEnd(&mut strm);
            (result, used)
        };
        if result == Garbage::StreamEnd {
            rest.drain(..used);
            self.src = Box::new(std::io::Cursor::new(rest));
            self.feof = false;
        }
        Ok(result)
    }

    /// `seekgz_skip_gzfile_header(fp, tail_size)`, which reads missing bytes as -1 and
    /// carries on. Returns false where no member follows: the input is used up (a trailer
    /// cut short, or one or two stray bytes, are read past without harm). Refused, where
    /// Rsubread goes wrong: other data after a member (it inflates it as deflate data and
    /// loses data or reads freed memory), and a header cut short before its FLG byte or
    /// inside FNAME/FCOMMENT (FLG -1 or a name without its NUL: the loop never ends).
    fn skip_gzfile_header(&mut self, mut tail_size: usize) -> Result<bool> {
        loop {
            for _ in 0..tail_size {
                self.zipped_char()?; // CRC32, ISIZE: never checked
            }
            let id1 = self.zipped_char()?;
            let id2 = self.zipped_char()?;
            if id1 == 31 && id2 == 139 {
                break;
            }
            // Rsubread ignores the mismatch: after inflateReset() it inflates whatever
            // follows as raw deflate data. Emulated where that yields nothing: up to the
            // end of the input (no data, or the start of a block that never completes), or
            // up to the end of a deflate stream, after which it carries on as after a member.
            match self.inflate_garbage()? {
                Garbage::Nothing => return Ok(false),
                Garbage::StreamEnd => tail_size = 8,
                Garbage::Data => bail!(
                    "data after the end of a gzip member is not a gzip header \
                     (not supported: Rsubread silently loses data or reads freed memory for such files)"
                ),
            }
        }

        self.zipped_char()?; // CM
        let flg = self.zipped_char()?;
        if flg < 0 {
            return Err(GzHangs.into());
        }
        for _ in 0..6 {
            self.zipped_char()?; // MTIME, XFL, OS
        }
        if flg & (1 << 2) != 0 {
            // unsigned short XLEN = c1 + c2 * 256, with -1 for a missing byte
            let a = self.zipped_char()?;
            let b = self.zipped_char()?;
            let xlen = (a + b * 256) as u16;
            for _ in 0..xlen {
                self.zipped_char()?;
            }
        }
        for bit in 3..=4 {
            if flg & (1 << bit) != 0 {
                loop {
                    match self.zipped_char()? {
                        0 => break,
                        -1 => return Err(GzHangs.into()),
                        _ => {}
                    }
                }
            }
        }
        if flg & (1 << 1) != 0 {
            self.zipped_char()?;
            self.zipped_char()?;
        }
        Ok(true)
    }

    /// `seekgz_load_1_block`: decompresses the next segment. Returns None at end of data.
    fn load_segment(&mut self, reuse: Option<(Vec<u8>, Vec<u32>)>) -> Result<Option<Segment>> {
        let (mut seg, mut lbs) = reuse.unwrap_or_else(|| (Vec::with_capacity(1 << 18), Vec::new()));
        seg.clear();
        lbs.clear();
        if self.in_len < 1 && self.feof {
            return Ok(None);
        }
        let mut is_eof = false;
        loop {
            loop {
                if self.try_read_some()? {
                    is_eof = true;
                }
                if self.in_len < 1 && is_eof {
                    break;
                }
                if self.in_len < 1 {
                    continue;
                }
                if seg.capacity() - seg.len() < (1 << 16) {
                    seg.reserve(1 << 18);
                }
                let out_used = seg.len();
                let spare = seg.capacity() - out_used;
                let s = &mut *self.strm;
                s.next_in = self.inbuf[self.in_pos..].as_ptr();
                s.avail_in = self.in_len as u32;
                s.next_out = unsafe { seg.as_mut_ptr().add(out_used) };
                s.avail_out = spare as u32;
                let ret = unsafe { z::inflate(s, z::Z_BLOCK) };
                if ret != z::Z_OK && ret != z::Z_STREAM_END {
                    let have = spare - s.avail_out as usize;
                    return Err(InflateError {
                        ret,
                        used: self.in_len - s.avail_in as usize,
                        avail_before: self.in_len,
                        avail_after: s.avail_in as usize,
                        have,
                        bend: (s.data_type & 128) != 0 && (s.data_type & 64) == 0,
                    }
                    .into());
                }
                let used_in = self.in_len - s.avail_in as usize;
                let have = spare - s.avail_out as usize;
                let data_type = s.data_type;
                // Safety: inflate wrote `have` initialised bytes after `out_used`.
                unsafe { seg.set_len(out_used + have) };
                self.in_pos += used_in;
                self.in_len -= used_in;
                let is_block_end = (data_type & 128) != 0 && (data_type & 64) == 0;
                let is_unit_end = ret == z::Z_STREAM_END;
                if is_unit_end {
                    self.skip_gzfile_header(8)?;
                    unsafe { z::inflateReset(&mut *self.strm) };
                }
                if is_block_end || is_unit_end {
                    break;
                }
            }
            if seg.len() >= MIN_SEGMENT {
                break;
            }
            if self.in_len < 1 && is_eof {
                break;
            }
        }
        if seg.is_empty() {
            return Ok(None);
        }
        // seekgz_find_linebreaks
        lbs.extend(memchr::memchr_iter(b'\n', &seg).map(|i| i as u32));
        let has_nul = memchr::memchr(0, &seg).is_some();
        Ok(Some(Segment {
            data: seg,
            lbs,
            has_nul,
        }))
    }
}

impl SeekGz {
    /// The fast case of [`SeekGz::gets`]: the current line is not empty, ends inside the
    /// current segment and fits in `buf_len` bytes. Then `gets` would copy exactly these
    /// bytes and return their number; this consumes them the same way and returns their
    /// range in `self.seg` (and whether the segment has a NUL byte) instead. Otherwise it
    /// consumes nothing and returns None.
    fn fast_line(&mut self, buf_len: usize) -> Option<(usize, usize, bool)> {
        if !self.has_seg {
            return None;
        }
        let ptr = self.seg_ptr;
        if self.seg[ptr] == b'\n' {
            return None;
        }
        let lbs = &self.seg_lbs;
        while self.lb_cur < lbs.len() && (lbs[self.lb_cur] as usize) < ptr {
            self.lb_cur += 1;
        }
        if self.lb_cur == lbs.len() {
            return None;
        }
        let consumed = lbs[self.lb_cur] as usize - ptr + 1;
        if consumed > buf_len {
            return None;
        }
        self.seg_ptr += consumed;
        if self.seg_ptr >= self.seg.len() {
            self.has_seg = false;
        }
        Some((ptr, ptr + consumed, self.seg_has_nul))
    }

    /// `seekgz_gets(fp, buf, buf_len)`, bug included.
    fn gets(&mut self, buf_len: usize, out: &mut Vec<u8>) -> Result<usize> {
        let mut written = 0usize;
        if !self.has_seg && !self.load_segment()? {
            return Ok(0);
        }
        loop {
            if !self.has_seg && !self.load_segment()? {
                // A final line without '\n': upstream reads a freed block here (undefined).
                // Return what was read; every caller then rejects the unterminated line.
                return Ok(written);
            }
            let lbs = &self.seg_lbs;
            let ptr = self.seg_ptr;
            while self.lb_cur < lbs.len() && (lbs[self.lb_cur] as usize) < ptr {
                self.lb_cur += 1;
            }
            let (consumed, is_end_line) = if self.lb_cur == lbs.len() {
                // No line end at or after ptr in this segment.
                (self.seg.len() - ptr, false)
            } else if self.seg[ptr] != b'\n' {
                // No line end equals ptr, so upstream's search finds the first line end
                // after ptr (see `upstream_line_end`): the cursor entry.
                (lbs[self.lb_cur] as usize - ptr + 1, true)
            } else {
                // ptr is an empty line: the case where upstream's search can overshoot.
                upstream_line_end(lbs, ptr, self.seg.len())
            };
            let cp = consumed.min(buf_len - written);
            out.extend_from_slice(&self.seg[self.seg_ptr..self.seg_ptr + cp]);
            written += cp;
            self.seg_ptr += consumed;
            if self.seg_ptr >= self.seg.len() {
                self.has_seg = false;
            }
            if is_end_line {
                return Ok(written);
            }
        }
    }
}

/// The core of upstream `seekgz_gets` for one segment, bug included: given the line
/// ends `lbs` of a segment of `seg_len` bytes and the read position `ptr`, returns the
/// number of bytes consumed and whether a line end was reached.
///
/// Without an exact hit (`lbs[mid] == ptr`) the search keeps `lbs[low] < ptr <= lbs[high]`
/// and ends on the first line end at or after `ptr`. An exact hit happens only when the
/// byte at `ptr` is `\n` (an empty line); then upstream sets `idx = high`, not `mid`, and
/// can skip line ends. [`SeekGz::gets`] calls this only in that case.
fn upstream_line_end(lbs: &[u32], ptr: usize, seg_len: usize) -> (usize, bool) {
    let ptr = ptr as i64;
    let nl = lbs.len();
    if nl > 0 && ptr <= lbs[nl - 1] as i64 {
        if ptr <= lbs[0] as i64 {
            return ((lbs[0] as i64 - ptr + 1) as usize, true);
        }
        let (mut high, mut low) = (nl as i64 - 1, 0i64);
        let mut idx;
        loop {
            if high <= low + 1 {
                idx = low.min(high);
                break;
            }
            let mid = (high + low) / 2;
            let v = lbs[mid as usize] as i64;
            if v > ptr {
                high = mid;
            } else if v < ptr {
                low = mid;
            } else {
                idx = high; // the upstream bug: should be `mid`
                break;
            }
        }
        if idx > 0 {
            idx -= 1;
        }
        while (lbs[(idx + 1) as usize] as i64) < ptr {
            idx += 1;
        }
        ((lbs[(idx + 1) as usize] as i64 - ptr + 1) as usize, true)
    } else {
        (seg_len - ptr as usize, false)
    }
}

/// fgets semantics: append up to `limit` bytes, stopping after a `\n`.
/// Returns whether at least one byte was read.
fn fgets_into<R: BufRead + ?Sized>(rd: &mut R, limit: usize, out: &mut Vec<u8>, eof: &mut bool) -> Result<bool> {
    let mut remaining = limit;
    let mut any = false;
    while remaining > 0 {
        let buf = rd.fill_buf()?;
        if buf.is_empty() {
            *eof = true;
            break;
        }
        let window = &buf[..buf.len().min(remaining)];
        if let Some(pos) = memchr_nl(window) {
            out.extend_from_slice(&window[..=pos]);
            rd.consume(pos + 1);
            return Ok(true);
        }
        let k = window.len();
        out.extend_from_slice(window);
        rd.consume(k);
        remaining -= k;
        any = true;
    }
    Ok(any)
}

#[inline]
fn memchr_nl(s: &[u8]) -> Option<usize> {
    memchr::memchr(b'\n', s)
}

#[inline]
fn c_strlen(s: &[u8]) -> usize {
    memchr::memchr(0, s).unwrap_or(s.len())
}

/// Reject inputs with NUL bytes. Upstream behaviour with them is undefined,
/// so we fail loudly.
pub fn check_no_nul(line: &[u8], what: &str) -> Result<()> {
    if memchr::memchr(0, line).is_some() {
        bail!("{what} contains a NUL byte; this is not supported (Rsubread's behaviour is undefined for such input)");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn tmp(name: &str, bytes: &[u8]) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("simreads-cio-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join(name);
        std::fs::File::create(&p).unwrap().write_all(bytes).unwrap();
        p
    }

    fn all_chunks(p: &Path, n: usize) -> Vec<Vec<u8>> {
        let mut r = AutozipReader::open(p).unwrap();
        let mut v = Vec::new();
        let mut b = Vec::new();
        loop {
            let k = r.gets(n, &mut b).unwrap();
            if k == 0 {
                break;
            }
            v.push(b.clone());
        }
        v
    }

    /// The cursor fast path of `SeekGz::gets` against the literal upstream search, on random
    /// segments rich in empty lines, walking every position the reader can reach.
    #[test]
    fn line_end_fast_path_matches_upstream() {
        let mut x: u64 = 0x9e3779b97f4a7c15;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for _ in 0..3000 {
            let len = 1 + (next() % 400) as usize;
            let p_nl = 1 + next() % 6; // 1/p_nl of bytes are '\n'
            let seg: Vec<u8> = (0..len)
                .map(|_| if next() % p_nl == 0 { b'\n' } else { b'A' })
                .collect();
            let lbs: Vec<u32> = memchr::memchr_iter(b'\n', &seg).map(|i| i as u32).collect();
            let (mut ptr, mut cur) = (0usize, 0usize);
            while ptr < len {
                while cur < lbs.len() && (lbs[cur] as usize) < ptr {
                    cur += 1;
                }
                let fast = if cur == lbs.len() {
                    (len - ptr, false)
                } else if seg[ptr] != b'\n' {
                    (lbs[cur] as usize - ptr + 1, true)
                } else {
                    upstream_line_end(&lbs, ptr, len)
                };
                assert_eq!(fast, upstream_line_end(&lbs, ptr, len), "seg {seg:?} ptr {ptr}");
                ptr += fast.0;
            }
        }
    }

    #[test]
    fn plain_first_chars_quirk() {
        // With buf_size 5 a call reads at most 4 bytes, but the first call also
        // gets the 2 sniffed bytes.
        let p = tmp("a.txt", b"abcdefgh\nxy\n");
        let c = all_chunks(&p, 5);
        assert_eq!(c, vec![b"abcdef".to_vec(), b"gh\n".to_vec(), b"xy\n".to_vec()]);
    }

    #[test]
    fn plain_two_byte_file() {
        let p = tmp("b.txt", b"ab");
        assert_eq!(all_chunks(&p, 10), vec![b"ab".to_vec()]);
    }

    #[test]
    fn plain_one_byte_file_loses_byte() {
        let p = tmp("c.txt", b"\n");
        assert!(all_chunks(&p, 10).is_empty());
    }
}
