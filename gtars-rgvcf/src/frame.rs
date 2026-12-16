//! zstd frames as rgvcf uses them: exactly one frame per unit, with the
//! content size and a content checksum, no dictionary, no trailing bytes.

use anyhow::{Context, Result, anyhow, bail};
use zstd::zstd_safe::{self, DCtx};

/// Check every framing rule, and put the content of `frame` in `out`.
pub(crate) fn unframe(dctx: &mut DCtx<'_>, frame: &[u8], out: &mut Vec<u8>) -> Result<()> {
    // Frame header descriptor, the byte after the 4-byte magic: bit 2 says
    // there is a checksum, bits 0-1 that there is a dictionary ID.
    match (frame.starts_with(&[0x28, 0xb5, 0x2f, 0xfd]), frame.get(4)) {
        (true, Some(d)) if d & 0b100 == 0 => bail!("the zstd frame has no checksum"),
        (true, Some(d)) if d & 0b011 != 0 => bail!("the zstd frame names a dictionary"),
        (true, Some(_)) => {}
        _ => bail!("not a zstd frame"),
    }
    if zstd_safe::find_frame_compressed_size(frame).map_err(zstd_error)? != frame.len() {
        bail!("the zstd frame does not fill its {} bytes", frame.len());
    }
    let size = zstd_safe::get_frame_content_size(frame)
        .ok()
        .flatten()
        .context("the zstd frame has no content size")?;
    // A block takes at least 4 bytes and holds at most 128 KiB, so a damaged
    // size cannot ask for more memory than the frame could ever fill.
    if size > (frame.len() as u64 / 4 + 1) << 17 {
        bail!("the zstd frame claims {size} bytes of content");
    }
    out.clear();
    out.resize(size as usize, 0);
    let n = dctx.decompress(&mut out[..], frame).map_err(zstd_error)?;
    if n as u64 != size {
        bail!("the zstd frame holds {n} bytes, not {size}");
    }
    Ok(())
}

fn zstd_error(code: usize) -> anyhow::Error {
    anyhow!("zstd: {}", zstd_safe::get_error_name(code))
}

#[cfg(feature = "encode")]
pub(crate) use compress::Compressor;

#[cfg(feature = "encode")]
mod compress {
    use super::*;
    use zstd::zstd_safe::zstd_sys::ZSTD_EndDirective::{self, ZSTD_e_end, ZSTD_e_flush};
    use zstd::zstd_safe::{CCtx, CParameter, InBuffer, OutBuffer};

    pub(crate) struct Compressor(CCtx<'static>);

    impl Compressor {
        pub(crate) fn new(level: i32) -> Result<Self> {
            let mut cctx = CCtx::create();
            for p in [
                CParameter::CompressionLevel(level),
                CParameter::ChecksumFlag(true),
                CParameter::ContentSizeFlag(true),
                CParameter::DictIdFlag(false),
            ] {
                cctx.set_parameter(p).map_err(zstd_error)?;
            }
            Ok(Self(cctx))
        }

        /// Append one frame holding `columns` back to back. Each column ends
        /// its zstd block, so each gets entropy tables of its own; a decoder
        /// sees one ordinary frame. Returns the bytes each column took.
        pub(crate) fn frame<const N: usize>(
            &mut self,
            columns: [&[u8]; N],
            out: &mut Vec<u8>,
        ) -> Result<[u64; N]> {
            let total: usize = columns.iter().map(|c| c.len()).sum();
            self.0
                .set_pledged_src_size(Some(total as u64))
                .map_err(zstd_error)?;
            let mut sizes = [0; N];
            for (i, column) in columns.iter().enumerate() {
                let before = out.len();
                let end = i + 1 == N;
                if end || !column.is_empty() {
                    self.run(column, if end { ZSTD_e_end } else { ZSTD_e_flush }, out)?;
                }
                sizes[i] = (out.len() - before) as u64;
            }
            Ok(sizes)
        }

        fn run(&mut self, column: &[u8], op: ZSTD_EndDirective, out: &mut Vec<u8>) -> Result<()> {
            let mut input = InBuffer::around(column);
            loop {
                out.reserve(zstd_safe::compress_bound(column.len()).max(64));
                let pos = out.len();
                let mut output = OutBuffer::around_pos(out, pos);
                let left = self
                    .0
                    .compress_stream2(&mut output, &mut input, op)
                    .map_err(zstd_error)?;
                if left == 0 && input.pos() == column.len() {
                    return Ok(());
                }
            }
        }
    }
}
