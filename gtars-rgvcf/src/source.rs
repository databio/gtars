//! Where the reader gets its bytes.

use std::borrow::Cow;
use std::io;

/// Random access to the bytes of one rgvcf file: a memory map, a buffer, or a
/// remote file read with range requests.
///
/// The reader makes as few `read` calls as it can, because each one may be a
/// network round trip.
#[allow(clippy::len_without_is_empty)]
pub trait ByteSource: Send + Sync {
    /// Length of the file in bytes.
    fn len(&self) -> u64;

    /// Exactly `len` bytes from `offset`, or an error. The reader only asks
    /// for ranges inside [`len`](Self::len), and treats a short answer as an
    /// error.
    fn read(&self, offset: u64, len: usize) -> io::Result<Cow<'_, [u8]>>;
}

fn slice(buf: &[u8], offset: u64, len: usize) -> io::Result<Cow<'_, [u8]>> {
    usize::try_from(offset)
        .ok()
        .and_then(|start| buf.get(start..start.checked_add(len)?))
        .map(Cow::Borrowed)
        .ok_or_else(|| io::ErrorKind::UnexpectedEof.into())
}

impl ByteSource for Vec<u8> {
    fn len(&self) -> u64 {
        self.as_slice().len() as u64
    }
    fn read(&self, offset: u64, len: usize) -> io::Result<Cow<'_, [u8]>> {
        slice(self, offset, len)
    }
}

#[cfg(feature = "mmap")]
impl ByteSource for memmap2::Mmap {
    fn len(&self) -> u64 {
        self[..].len() as u64
    }
    fn read(&self, offset: u64, len: usize) -> io::Result<Cow<'_, [u8]>> {
        slice(self, offset, len)
    }
}

/// A source whose last bytes are already in memory. Everything the reader
/// needs to open a file, and often the indexes too, is at the end of it, so
/// one read of the tail saves several small ones.
pub(crate) struct Tailed<S> {
    src: S,
    len: u64,
    tail: Vec<u8>,
}

impl<S: ByteSource> Tailed<S> {
    /// Bytes read from the end of the file at open.
    const TAIL: u64 = 64 * 1024;

    pub(crate) fn open(src: S) -> io::Result<Self> {
        let len = src.len();
        let n = len.min(Self::TAIL) as usize;
        let tail = src.read(len - n as u64, n)?.into_owned();
        if tail.len() != n {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        Ok(Self { src, len, tail })
    }

    pub(crate) fn len(&self) -> u64 {
        self.len
    }

    /// Whether everything from `offset` on is already in memory.
    pub(crate) fn in_tail(&self, offset: u64) -> bool {
        offset >= self.len - self.tail.len() as u64
    }

    /// The bytes `offset..offset + len`. A range that is not inside the file
    /// is an error, whatever the source would do with it.
    pub(crate) fn read(&self, offset: u64, len: u64) -> io::Result<Cow<'_, [u8]>> {
        let end = offset.checked_add(len).filter(|&end| end <= self.len);
        let (Some(end), Ok(n)) = (end, usize::try_from(len)) else {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!(
                    "bytes {offset}+{len} are outside the {}-byte file",
                    self.len
                ),
            ));
        };
        if n == 0 {
            return Ok(Cow::Borrowed(&[]));
        }
        if self.in_tail(offset) {
            let tail_start = self.len - self.tail.len() as u64;
            let range = (offset - tail_start) as usize..(end - tail_start) as usize;
            return Ok(Cow::Borrowed(&self.tail[range]));
        }
        let bytes = self.src.read(offset, n)?;
        if bytes.len() != n {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("asked for {n} bytes at {offset}, got {}", bytes.len()),
            ));
        }
        Ok(bytes)
    }
}
