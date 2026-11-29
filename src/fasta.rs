use std::io::{BufRead, BufReader, Read};

use memchr::memchr;

use crate::error::ReaderError;
use crate::event::Event;
use crate::line::line_end;

const DEFAULT_BUFFER_SIZE: usize = 128 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum State {
    Start,
    Id,
    Sequence,
}

/// Zero-copy streaming FASTA parser.
pub struct FastaReader<R> {
    reader: BufReader<R>,
    pending_consume: usize,
    state: State,
}

impl<R: Read> FastaReader<R> {
    /// Creates a reader with default 128 KiB buffer.
    pub fn new(reader: R) -> Self {
        Self::with_capacity(DEFAULT_BUFFER_SIZE, reader)
    }

    /// Creates a reader with specified buffer capacity.
    pub fn with_capacity(capacity: usize, reader: R) -> Self {
        Self {
            reader: BufReader::with_capacity(capacity, reader),
            pending_consume: 0,
            state: State::Start,
        }
    }

    /// Returns the next event, or `None` at EOF.
    pub fn next_event(&mut self) -> Option<Result<Event<'_>, ReaderError>> {
        loop {
            if self.pending_consume > 0 {
                self.reader.consume(self.pending_consume);
                self.pending_consume = 0;
            }

            let buf = match self.reader.fill_buf() {
                Ok(b) if b.is_empty() => return None,
                Ok(b) => b,
                Err(e) => return Some(Err(e.into())),
            };

            let buf_ptr = buf.as_ptr();
            let buf_len = buf.len();

            match self.state {
                State::Start => {
                    let first_non_ws = buf.iter().position(|&b| b != b'\n' && b != b'\r');

                    match first_non_ws {
                        Some(0) => {
                            if buf[0] == b'>' {
                                self.state = State::Id;
                                self.pending_consume = 1;
                                continue; // First record - no event
                            } else {
                                return Some(Err(ReaderError::InvalidFormat {
                                    message: format!(
                                        "Expected '>' at start of FASTA record, found '{}'",
                                        buf[0] as char
                                    ),
                                }));
                            }
                        }
                        Some(pos) => {
                            self.pending_consume = pos;
                            continue;
                        }
                        None => {
                            self.pending_consume = buf_len;
                            continue;
                        }
                    }
                }

                State::Id => {
                    if let Some(newline_pos) = memchr(b'\n', buf) {
                        let end = if newline_pos > 0 && buf[newline_pos - 1] == b'\r' {
                            newline_pos - 1
                        } else {
                            newline_pos
                        };

                        self.state = State::Sequence;
                        self.pending_consume = newline_pos + 1;

                        if end > 0 {
                            let slice = unsafe { std::slice::from_raw_parts(buf_ptr, end) };
                            return Some(Ok(Event::IdChunk(slice)));
                        } else {
                            continue;
                        }
                    } else if buf[buf_len - 1] == b'\r' {
                        // Windows line ending split across buffers. End the header here;
                        // the rest of the line ending is skipped as an empty line.
                        self.state = State::Sequence;
                        self.pending_consume = buf_len;
                        if buf_len == 1 {
                            continue;
                        }
                        let slice = unsafe { std::slice::from_raw_parts(buf_ptr, buf_len - 1) };
                        return Some(Ok(Event::IdChunk(slice)));
                    } else {
                        self.pending_consume = buf_len;
                        let slice = unsafe { std::slice::from_raw_parts(buf_ptr, buf_len) };
                        return Some(Ok(Event::IdChunk(slice)));
                    }
                }

                State::Sequence => {
                    if buf[0] == b'>' {
                        self.state = State::Id;
                        self.pending_consume = 1;
                        return Some(Ok(Event::NextRecord));
                    }

                    // Emit the line and consume its line ending in the same step
                    let (len, consume) = line_end(buf);
                    self.pending_consume = consume;
                    if len == 0 {
                        continue; // empty line
                    }

                    let slice = unsafe { std::slice::from_raw_parts(buf_ptr, len) };
                    return Some(Ok(Event::SeqChunk(slice)));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_single_record() {
        let data = b">seq1 description\nACGT\nTGCA\n";
        let mut reader = FastaReader::new(Cursor::new(&data[..]));

        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::IdChunk(id) if id == b"seq1 description"));
        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::SeqChunk(s) if s == b"ACGT"));
        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::SeqChunk(s) if s == b"TGCA"));
        assert!(reader.next_event().is_none());
    }

    #[test]
    fn test_multiple_records() {
        let data = b">seq1\nACGT\n>seq2\nTGCA\n";
        let mut reader = FastaReader::new(Cursor::new(&data[..]));

        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::IdChunk(id) if id == b"seq1"));
        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::SeqChunk(s) if s == b"ACGT"));
        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::NextRecord));
        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::IdChunk(id) if id == b"seq2"));
        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::SeqChunk(s) if s == b"TGCA"));
        assert!(reader.next_event().is_none());
    }

    #[test]
    fn test_crlf_line_endings() {
        let data = b">seq1\r\nACGT\r\nTGCA\r\n";
        let mut reader = FastaReader::new(Cursor::new(&data[..]));

        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::IdChunk(id) if id == b"seq1"));
        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::SeqChunk(s) if s == b"ACGT"));
        assert!(matches!(reader.next_event().unwrap().unwrap(), Event::SeqChunk(s) if s == b"TGCA"));
        assert!(reader.next_event().is_none());
    }

    #[test]
    fn test_small_buffer() {
        let data = b">seq1\nACGTACGTACGT\n";
        let mut reader = FastaReader::with_capacity(4, Cursor::new(&data[..]));

        let mut id = Vec::new();
        let mut seq = Vec::new();

        loop {
            match reader.next_event() {
                Some(Ok(Event::IdChunk(chunk))) => id.extend_from_slice(chunk),
                Some(Ok(Event::SeqChunk(chunk))) => seq.extend_from_slice(chunk),
                Some(Ok(_)) => panic!("Unexpected event"),
                Some(Err(e)) => panic!("Error: {}", e),
                None => break,
            }
        }

        assert_eq!(&id, b"seq1");
        assert_eq!(&seq, b"ACGTACGTACGT");
    }

    #[test]
    fn test_crlf_header_split_across_buffers() {
        // Windows line endings
        let data = b">seq1\r\nACGT\r\nTGCA\r\n";

        // Every buffer size, so the line ending after the header is split at every position
        for capacity in 1..=data.len() {
            let mut reader = FastaReader::with_capacity(capacity, Cursor::new(&data[..]));

            let mut id = Vec::new();
            let mut seq = Vec::new();

            loop {
                match reader.next_event() {
                    Some(Ok(Event::IdChunk(chunk))) => id.extend_from_slice(chunk),
                    Some(Ok(Event::SeqChunk(chunk))) => seq.extend_from_slice(chunk),
                    Some(Ok(_)) => panic!("Unexpected event at capacity {capacity}"),
                    Some(Err(e)) => panic!("Error at capacity {capacity}: {e}"),
                    None => break,
                }
            }

            assert_eq!(&id, b"seq1", "capacity {capacity}");
            assert_eq!(&seq, b"ACGTTGCA", "capacity {capacity}");
        }
    }

    #[test]
    fn test_multiple_records_any_buffer_size() {
        // Windows line endings, with an empty line between the records
        let data = b">seq1\r\nACGT\r\nTG\r\n\r\n>seq2\r\nCCA\r\n";

        // Every buffer size, so lines and line endings are split at every position
        for capacity in 1..=data.len() {
            let mut reader = FastaReader::with_capacity(capacity, Cursor::new(&data[..]));

            // Record boundaries are marked with |
            let mut ids = Vec::new();
            let mut seqs = Vec::new();

            loop {
                match reader.next_event() {
                    Some(Ok(Event::NextRecord)) => {
                        ids.push(b'|');
                        seqs.push(b'|');
                    }
                    Some(Ok(Event::IdChunk(chunk))) => ids.extend_from_slice(chunk),
                    Some(Ok(Event::SeqChunk(chunk))) => seqs.extend_from_slice(chunk),
                    Some(Ok(_)) => panic!("Unexpected event at capacity {capacity}"),
                    Some(Err(e)) => panic!("Error at capacity {capacity}: {e}"),
                    None => break,
                }
            }

            assert_eq!(&ids, b"seq1|seq2", "capacity {capacity}");
            assert_eq!(&seqs, b"ACGTTG|CCA", "capacity {capacity}");
        }
    }
}
