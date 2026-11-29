use memchr::memchr;

/// Returns the length of the first line in `buf` without its line ending,
/// and the number of bytes to consume including the line ending.
///
/// If `buf` has no newline, the line runs to the end of `buf`. A `\r` at the
/// very end is left out, since it starts a Windows line ending.
#[inline(always)]
pub(crate) fn line_end(buf: &[u8]) -> (usize, usize) {
    match memchr(b'\n', buf) {
        Some(newline_pos) => {
            let len = if newline_pos > 0 && buf[newline_pos - 1] == b'\r' {
                newline_pos - 1
            } else {
                newline_pos
            };
            (len, newline_pos + 1)
        }
        None if buf.last() == Some(&b'\r') => (buf.len() - 1, buf.len()),
        None => (buf.len(), buf.len()),
    }
}
