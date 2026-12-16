//! Bounds-checked reads of the numbers in a file. Nothing here trusts a
//! length: running off the end is an error, never a panic.

use anyhow::{Result, bail};

pub(crate) struct Cursor<'a>(pub &'a [u8]);

impl<'a> Cursor<'a> {
    #[inline]
    pub(crate) fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        match self.0.split_at_checked(n) {
            Some((head, rest)) => {
                self.0 = rest;
                Ok(head)
            }
            None => bail!("unexpected end of data"),
        }
    }

    fn array<const N: usize>(&mut self) -> Result<[u8; N]> {
        Ok(self.take(N)?.try_into().expect("took N bytes"))
    }
    #[inline]
    pub(crate) fn u8(&mut self) -> Result<u8> {
        match self.0.split_first() {
            Some((&b, rest)) => {
                self.0 = rest;
                Ok(b)
            }
            None => bail!("unexpected end of data"),
        }
    }
    pub(crate) fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.array()?))
    }
    pub(crate) fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.array()?))
    }

    pub(crate) fn string(&mut self, n: usize) -> Result<String> {
        Ok(std::str::from_utf8(self.take(n)?)?.to_owned())
    }

    /// Unsigned LEB128.
    #[inline]
    pub(crate) fn varint(&mut self) -> Result<u64> {
        let b = self.u8()?;
        if b < 0x80 {
            return Ok(b as u64);
        }
        let mut value = (b & 0x7f) as u64;
        let mut shift = 7;
        loop {
            let b = self.u8()?;
            let bits = (b & 0x7f) as u64;
            if shift > 63 || (bits << shift) >> shift != bits {
                bail!("a number does not fit 64 bits");
            }
            value |= bits << shift;
            if b < 0x80 {
                return Ok(value);
            }
            shift += 7;
        }
    }

    pub(crate) fn done(&self, what: &str) -> Result<()> {
        if !self.0.is_empty() {
            bail!("{} bytes left over after {what}", self.0.len());
        }
        Ok(())
    }
}

#[cfg(feature = "encode")]
pub(crate) fn put_varint(out: &mut Vec<u8>, mut n: u64) {
    while n >= 0x80 {
        out.push(n as u8 | 0x80);
        n >>= 7;
    }
    out.push(n as u8);
}
